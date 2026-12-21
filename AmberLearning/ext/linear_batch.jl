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
    program = Amber.residual_program(base,values(m.trainable); temperature=a.temperature,transient)
    return (; steps, transient, program, linear=Val(all(Amber._linear_batch,base.parameters.batches)),
        nominal=map(T,m.nominal), additive=Val(m.linear), scale=T(scale),
        start=T(transient ? first(a.interval) : 0), dt=T(transient ? a.max_step : 0),
        drive=T.(hcat(inputs...)), sense=T.(permutedims(hcat(outputs...))))
end

function _physical(ps, nominal, ::Val{A}) where A
    values = map(keys(ps)) do k
        k in A ? nominal[k] .+ ps[k] : nominal[k] .* exp.(ps[k])
    end
    return Reactant.materialize_traced_array(reshape(vcat(values...),length(ps),1))
end

function _states(plan, ps, x)
    p = _physical(ps,plan.nominal,plan.additive)
    rhs = plan.drive * reshape(x,size(x,1),:)
    drives = Reactant.materialize_traced_array(reshape(rhs,size(rhs,1),size(x,2),:))
    prev = zero(drives[:,:,1])
    states = similar(rhs,size(prev)...,plan.steps+1)
    states[:,:,1] = prev
    model = (; plan.program, p, plan.scale, time=plan.start)
    system = _system(plan.linear,prev,model)
    factor = system === nothing ? nothing : lu(system)
    Reactant.@trace for t in 1:plan.steps
        step = (; plan.program, p, plan.scale, time=plan.start + t * plan.dt)
        b = drives[:,:,ndims(x) == 3 ? t : 1] .+ _history(prev,step)
        prev = _solve(factor,step,prev,b)
        states[:,:,t+1] = prev
    end
    y = reshape(plan.sense * reshape(states,size(rhs,1),:),size(plan.sense,1),size(x,2),:)
    return plan.transient ? y : y[:,:,2], states, system, p
end

function _gradient(plan, ps, x, target)
    y, states, system, p = _states(plan,ps,x)
    loss = AmberLearning.mse(y,target)
    dy = (2 .* (y .- target)) ./ length(y)
    rhs = permutedims(plan.sense) * reshape(dy,size(dy,1),:)
    seeds = Reactant.materialize_traced_array(reshape(rhs,size(states,1),size(states,2),:))
    factor = system === nothing ? nothing : lu(permutedims(system))
    carry = zero(states[:,:,1])
    dp = zero(p)
    offset = Int(plan.transient)
    Reactant.@trace for i in 1:plan.steps
        t = plan.steps + 1 - i
        z, prev = states[:,:,t+1], states[:,:,t]
        model = (; plan.program, p, plan.scale, time=plan.start + t * plan.dt)
        lambda = _adjoint_solve(factor,model,z,seeds[:,:,t+offset] .+ carry)
        j = _jacobian(_history,prev,model)
        carry = Reactant.materialize_traced_array(dropdims(sum(j .* reshape(lambda,size(z,1),1,:); dims=1);dims=1))
        dp = dp .- _parameter_product(p,z,prev,model,lambda)
    end
    gradient = _pullback(ps,p,dp,plan.additive)
    return (; loss, gradient)
end

function _pullback(ps,p,dp,::Val{A}) where A
    return NamedTuple{keys(ps)}(ntuple(length(ps)) do k
        keys(ps)[k] in A ? dp[k:k,1] : dp[k:k,1] .* p[k:k,1]
    end)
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
