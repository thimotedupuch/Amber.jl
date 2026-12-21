# A linear circuit has the same system matrix in every experiment. Compile
# the sparse topology once on the host. On device, a single dense LU solves
# the entire matrix of right-hand sides, including the transposed adjoint.
function _device_plan(m, ps, x)
    cc, a = m.circuit, m.analysis
    ndims(x) in (2,3) && size(x,1) == length(m.inputs) && !isempty(x) ||
        throw(DimensionMismatch("expected source voltages or currents × batch"))
    T = eltype(x)
    T in (Float32, Float64) && all(p -> eltype(p) == T, ps) ||
        throw(ArgumentError("inputs and parameters must share Float32 or Float64 precision"))
    keys(ps) == keys(m.trainable) && all(p -> size(p) == (1,), ps) ||
        throw(ArgumentError("unexpected device parameters"))
    isempty(m.linear) || throw(ArgumentError("device linear solves use positive log-scaled parameters"))
    transient = a isa Amber.Transient
    steps, scale = 1, 0.0
    if transient
        a.method === :bdf1 && !a.adaptive && a.initial === :discharged &&
            (a.saveat === nothing || a.saveat == a.max_step) ||
            throw(ArgumentError("device transients need fixed BDF1, discharged state and every step saved"))
        count = (last(a.interval) - first(a.interval)) / a.max_step
        steps = round(Int, count)
        steps > 0 && isapprox(steps, count; rtol=32eps()) ||
            throw(ArgumentError("interval must contain a whole number of steps"))
        scale = inv(a.max_step)
    elseif !(a isa Amber.OperatingPoint)
        throw(ArgumentError("device solves support DC and fixed BDF1"))
    end
    if ndims(x) == 3
        transient && size(x,3) == steps || throw(DimensionMismatch("expected one source sample per BDF1 step end"))
    end
    for batch in cc.parameters.batches
        if transient
            all(p -> get(p, :waveform, nothing) === nothing && !hasproperty(p, :initial_voltage),
                batch.parameters) || throw(ArgumentError("device transients need constant drives and zero initial conditions"))
        end
    end
    inputs = map(values(m.inputs)) do path
        endswith(String(path), ".dc") || throw(ArgumentError("expected independent source .dc inputs"))
        Amber._unit_source_excitation(cc, chop(String(path); tail=3))
    end
    outputs = map(m.outputs) do obs
        obs isa Amber.Observable && obs.kind in (:voltage, :state) ||
            throw(ArgumentError("device readouts must be voltage or state probes"))
        Amber._linear_output_selector(cc, obs)
    end
    base = Amber.with_parameters(cc, (path => 0.0 for path in m.inputs)...)
    z = zeros(cc.n)
    temp = a.temperature
    bias = -Amber.residual(base, z, z, 0.0; mode=:dc, temperature=temp)
    g, c = Amber._static_dynamic_jacobians(base, z; mode=:dc, temperature=temp)
    devices = Any[]
    for b in base.parameters.batches
        Amber._linear_batch(b) && continue
        f, dg, _ = Amber._sensitivity_batch_stamps(b,z,length(g.nzval),temp,true)
        bias .+= f
        g.nzval .-= dg
        # Supported devices have voltage-independent storage. Keep it in C.
    end
    static_matrix = Matrix{T}(g)
    for b in base.parameters.batches
        Amber._linear_batch(b) && continue
        for i in eachindex(b.parameters)
            push!(devices,_device(base,b,i,temp,T,static_matrix,transient))
        end
    end
    # For R, G, L and C the stamp is exactly proportional to the physical
    # value or its reciprocal. Extract each contribution before summation.
    stamps = map(keys(m.trainable)) do k
        path = m.trainable[k]
        rates = Amber._sensitivity_parameter_direction(base, path)
        kinds = unique([Amber._batch_kind(base.parameters.batches[l.batch]) for l in keys(rates)])
        length(kinds) == 1 && only(kinds) in (:resistor, :conductance, :capacitor, :inductor) &&
            all(l -> l.field === :value, keys(rates)) && length(rates) == 1 ||
            throw(ArgumentError("device training requires independent R, G, C or L values"))
        sign = only(kinds) === :resistor ? -1.0 : 1.0
        _, dg, dc = Amber._sensitivity_parameter_stamps(base, rates, z, length(g.nzval), temp, true)
        static, storage = copy(g), copy(c)
        static.nzval .= sign * m.nominal[k] .* dg
        storage.nzval .= sign * m.nominal[k] * scale .* dc
        (; sign=T(sign), g=Matrix{T}(static), h=Matrix{T}(storage))
    end
    return (; steps, transient, stamps=NamedTuple{keys(ps)}(stamps), g=static_matrix,
            devices=Tuple(devices), start=T(transient ? first(a.interval) : 0),
            dt=T(transient ? a.max_step : 0),
            h=Matrix{T}(scale .* c), bias=T.(bias), drive=T.(hcat(inputs...)),
            sense=T.(permutedims(hcat(outputs...))))
end

function _matrices(plan, ps)
    g, h = plan.g, plan.h
    for k in keys(ps)
        s = plan.stamps[k]
        delta = exp.(s.sign .* ps[k]) .- 1
        g = g .+ s.g .* delta
        h = h .+ s.h .* delta
    end
    return g .+ h, h
end

function _states(plan, ps, x)
    system, h = _matrices(plan, ps)
    factor = isempty(plan.devices) ? lu(system) : nothing
    rhs = plan.drive * reshape(x, size(x,1), :) .+ plan.bias
    drives = Reactant.materialize_traced_array(reshape(rhs, size(rhs,1), size(x,2), :))
    prev = zero(drives[:,:,1])
    states = similar(rhs, size(prev)..., plan.steps+1)
    states[:,:,1] = prev
    Reactant.@trace for t in 1:plan.steps
        b = drives[:,:,ndims(x) == 3 ? t : 1] .+ h * prev
        prev = _solve(plan.devices, factor, system, prev, b, plan.start + t * plan.dt)
        states[:,:,t+1] = prev
    end
    y = reshape(plan.sense * reshape(states, size(rhs,1), :), size(plan.sense,1), size(x,2), :)
    return plan.transient ? y : y[:,:,2], states, system, h
end

function _gradient(plan, ps, x, target)
    y, states, system, h = _states(plan, ps, x)
    loss = AmberLearning.mse(y, target)
    dy = (2 .* (y .- target)) ./ length(y)
    rhs = permutedims(plan.sense) * reshape(dy, size(dy,1), :)
    seeds = Reactant.materialize_traced_array(reshape(rhs, size(states,1), size(states,2), :))
    factor = isempty(plan.devices) ? lu(permutedims(system)) : nothing
    carry = zero(states[:,:,1])
    dg, dh = zero(system), zero(system)
    offset = Int(plan.transient)
    Reactant.@trace for i in 1:plan.steps
        t = plan.steps + 1 - i
        lambda = _adjoint_solve(plan.devices, factor, system, states[:,:,t+1],
            seeds[:,:,t+offset] .+ carry, plan.start + t * plan.dt)
        carry = permutedims(h) * lambda
        z = states[:,:,t+1]
        dg = dg .- lambda * permutedims(z)
        dh = dh .+ lambda * permutedims(states[:,:,t] .- z)
    end
    gradient = map(plan.stamps, ps) do s, p
        s.sign .* exp.(s.sign .* p) .* sum(dg .* s.g .+ dh .* s.h)
    end
    return (; loss, gradient)
end

function AmberLearning.compile_inference(m::AmberLearning.AmberLayer, ps, x)
    plan = _device_plan(m, ps, x)
    predict(p, u) = first(_states(plan, p, u))
    return Reactant.@compile predict(ps, x)
end

function AmberLearning.compile_gradient(m::AmberLearning.AmberLayer, ps, x, target)
    plan = _device_plan(m, ps, x)
    differentiate(p, u, y) = _gradient(plan, p, u, y)
    return Reactant.@compile differentiate(ps, x, target)
end

function AmberLearning.compile_step(m::AmberLearning.AmberLayer, ps, opt, x, target)
    plan = _device_plan(m, ps, x)
    function update(p, state, u, y)
        result = _gradient(plan, p, u, y)
        next, requested = AmberLearning._propose(state, p, result.gradient)
        return (; ps=requested, opt=next, loss=result.loss)
    end
    return Reactant.@compile update(ps, opt, x, target)
end
