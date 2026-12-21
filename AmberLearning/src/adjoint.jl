_numerical_batch(batch, device, field, value) =
    Amber._sensitivity_batch(batch, device, field, value)

# Amber has already validated and converted these fields to SI. Differentiating
# the user-facing constructor would also trace its unit dictionary lookups.
function _numerical_batch(batch::Amber.PrimitiveBatch, device, field::Val{F}, value) where F
    p = batch.parameters[device]
    if hasproperty(p, F) || !hasfield(typeof(p.model), :data) ||
       !(p.model.data isa NamedTuple) || !hasproperty(p.model.data, F)
        return Amber._sensitivity_batch(batch, device, field, value)
    end
    model = typeof(p.model)(merge(p.model.data, NamedTuple{(F,)}((value,))))
    parameters = copy(batch.parameters)
    parameters[device] = merge(p, (; model))
    return typeof(batch)(batch.terminals, parameters, batch.residual_slots, batch.jacobian_slots,
        batch.branch_unknowns, batch.control_unknowns, batch.state_unknowns, batch.locators)
end

# Contract the two parts of the DAE, f(x,t,p) + d q(x,p)/dt = 0, with
# their cotangents. Only the numerical device field is active in Enzyme.
function _stamp_product(value, batch, device, field, state, time, mode, temperature, df, dq)
    updated = _numerical_batch(batch, device, field, value)
    f, q = zero(state), zero(state)
    skip = (; nzval=nothing)
    sink = (; residual=f, storage=q, jacobian=skip, storage_jacobian=skip,
             device_range=device:device)
    Amber._assemble_batch!(sink, updated, state, zero(state), time, 0.0, mode, 1.0, temperature)
    Amber._storage_batch!(sink, updated, state, temperature)
    return sum(f .* df) + sum(q .* dq)
end

function _stamp_derivative(value, rate, args...)
    return only(Enzyme.autodiff(Enzyme.Forward, _stamp_product, Enzyme.Duplicated,
        Enzyme.Duplicated(value, convert(typeof(value), rate)), map(Enzyme.Const, args)...))
end

# A step solves f_i + alpha*q_i - beta*q_prev + gamma*q_older
# + (trapezoidal ? f_prev : 0) = 0. Midpoints are real solves but never
# become the older endpoint of the next BDF2 stencil.
struct _Crossing
    batch::Int
    device::Int
    falling::Bool
    before_injection::Vector{Float64}
end

struct _Step
    time::Float64
    state::Vector{Float64}
    prev::Int
    older::Int
    alpha::Float64
    beta::Float64
    gamma::Float64
    trap::Bool
    crossing::Union{Nothing,_Crossing}
    midpoint::Bool
end
_start(t, z) = _Step(t, z, 0, 0, 0, 0, 0, false, nothing, false)

function _run(cc, a::Amber.OperatingPoint, record)
    op = Amber._require_converged(Amber.simulate(cc, a), "AmberLayer DC")
    return op, [_start(0.0, op.values[:,1])]
end

function _run(cc, a::Amber.Transient, record)
    steps = [_start(first(a.interval), Float64[])]
    older = 0
    function accept(t, z, alpha, beta, gamma, trap, half, crossings, pre)
        prev = length(steps)
        if half !== nothing
            mid = steps[prev].time + (t - steps[prev].time) / 2
            push!(steps, _Step(mid, copy(half), prev, 0, alpha, alpha, 0, false, nothing, true))
        end
        crossing = if !isempty(crossings)
            length(crossings) == 1 || throw(ArgumentError("simultaneous switch events have no unique derivative"))
            batch, device, falling = only(crossings)
            index = findfirst(b -> b === batch, cc.parameters.batches)
            _Crossing(index, device, falling, copy(pre))
        end
        push!(steps, _Step(t, copy(z), length(steps), older, alpha, beta, gamma, trap, crossing, false))
        older = prev
    end
    result = Amber.transient(cc, a.interval; a.saveat, a.max_step, a.method,
        a.adaptive, a.temperature, a.solver, a.initial, a.event_mode, a.integration,
        step_recorder=record ? accept : nothing)
    steps[1] = _start(first(result.axis), result.values[:,1])
    return result, steps
end

function _simulate_batch(m, ps, x::AbstractMatrix, record)
    size(x, 1) == length(m.inputs) && size(x, 2) > 0 ||
        throw(DimensionMismatch("expected input fields × nonempty batch"))
    base = amber_circuit(m, ps)
    n = size(x, 2)
    runs = Vector{NamedTuple}(undef, n)
    _batch_foreach(m, n) do b
        col = view(x, :, b)
        cc = Amber.with_parameters(base, (k => v for (k,v) in zip(m.inputs, col))...)
        result, steps = _run(cc, m.analysis, record)
        metrics = map(o -> _readout(result, o), m.outputs)
        ctx = _context(result)
        traces = map(metric -> _read(result.values, ctx, metric), metrics)
        runs[b] = (; cc, result, steps, metrics, traces)
    end
    axis = first(runs).result.axis
    all(r -> r.result.axis == axis, runs) ||
        throw(DimensionMismatch("different simulation grids, specify saveat"))
    ac = m.analysis isa Amber.SmallSignal
    y = Array{ac ? ComplexF64 : Float64}(undef, length(m.outputs), n, length(axis))
    for (b, r) in enumerate(runs), i in eachindex(m.outputs)
        y[i,b,:] = r.traces[i]
    end
    ac && return cat(real.(y), imag.(y); dims=4), runs
    return m.analysis isa Amber.Transient ? y : dropdims(y; dims=3), runs
end

function _accumulate!(gradient, directions, cc, state, time, mode, temperature, df, dq)
    batches = cc.parameters.batches
    for (j, rates) in enumerate(directions), (loc, rate) in rates
        iszero(rate) && continue
        value = Amber._parameter_at(batches, loc)
        gradient[j] += _stamp_derivative(value, rate, batches[loc.batch], loc.device,
            Val(loc.field), state, time, mode, temperature, df, dq)
    end
end

function _reverse_run(run, a, paths, seed)
    (; cc, result, steps, metrics) = run
    directions = map(k -> Amber._sensitivity_parameter_direction(cc, k), paths)
    gradient = zeros(length(paths))
    rhs = [zeros(cc.n) for _ in steps]
    df, dq = map(zero, rhs), map(zero, rhs)
    times = [s.time for s in steps]
    blank = zeros(cc.n)
    moving = any(s -> s.crossing !== nothing, steps)
    dt = zeros(length(steps))
    dz = zero(result.values)
    for (i, metric) in enumerate(metrics)
        _seed_readout!(dz, gradient, metric, run, directions, seed[i,:])
        if moving && metric isa _Probe
            _seed_time!(dt, times, metric, result, seed[i,:])
        end
    end
    for (t, time) in enumerate(result.axis)
        rhs[searchsortedfirst(times, time)] .+= view(dz, :, t)
    end
    temp = a.temperature
    workspace = Amber.SimulationWorkspace(cc)
    for k in length(steps):-1:1
        a isa Amber.OperatingPoint && break
        s = steps[k]
        g, c = Amber._static_dynamic_jacobians!(workspace, cc, s.state, s.time; temperature=temp)
        rhs[k] .+= g' * df[k] + c' * dq[k]
        if k != 1
            factor = Amber._sensitivity_factor(g + s.alpha * c, a.solver, "singular transient Jacobian")
            lambda = factor' \ rhs[k]
            if moving
                _event_pullback!(dt, dq, gradient, directions, steps, k, cc, a, lambda)
            end
            df[k] .-= lambda
            dq[k] .-= s.alpha .* lambda
            dq[s.prev] .+= s.beta .* lambda
            if !iszero(s.gamma)
                dq[s.older] .-= s.gamma .* lambda
            end
            if s.trap
                df[s.prev] .-= lambda
            end
        end
        if a isa Amber.Transient
            _accumulate!(gradient, directions, cc, s.state, s.time, :time, temp, df[k], dq[k])
        end
    end
    if a isa Amber.Transient
        a.initial === nothing || a.initial === :discharged || return gradient
        # The free-node mean projection is symmetric. Differentiate the
        # imposed initial voltages separately from the equilibrium solve.
        for (j, rates) in enumerate(directions)
            dz = Amber._apply_initial_conditions!(zero(blank), cc; rates)
            gradient[j] += sum(rhs[1] .* dz)
        end
        a.initial === :discharged && return gradient
        Amber._apply_initial_conditions!(rhs[1], cc; rates=Dict())
    end
    bias = first(steps).state
    if a isa Amber.Transient && any(b -> any(p -> hasproperty(p, :initial_voltage), b.parameters),
                                     cc.parameters.batches)
        op = Amber.operating_point(cc; a.solver, a.temperature)
        bias = Amber._require_converged(op, "AmberLayer initial bias").values[:,1]
    end
    _, g = Amber.residual_jacobian(cc, bias, bias, 0.0, 0.0; mode=:dc, temperature=temp)
    factor = Amber._sensitivity_factor(g, a.solver, "singular operating point Jacobian")
    lambda = factor' \ rhs[1]
    _accumulate!(gradient, directions, cc, bias, 0.0, :dc, temp, -lambda, blank)
    return gradient
end

"""Differentiate a scalar batch loss through the converged Amber equations."""
function loss_gradient(m::AmberLayer, ps, x, target, loss=mse)
    y, runs = _simulate_batch(m, ps, x, true)
    seed = zero(y)
    _, value = Enzyme.autodiff(Enzyme.ReverseWithPrimal, Enzyme.Const(loss), Enzyme.Active,
        Enzyme.Duplicated(y, seed), Enzyme.Const(target))
    gradient = map(zero, ps)
    _pullback!(gradient, nothing, m, components(m, ps), runs, seed)
    return (; loss=value, gradient)
end

function _pullback!(dp, dx, m, physical, runs, seed)
    selectors = dp === nothing ? () : values(m.trainable)
    paths = dx === nothing ? selectors : (selectors..., values(m.inputs)...)
    # Do not let workers accumulate into shared parameter shadows. Each
    # input column has its own shadow, and each parameter gets one partial
    # derivative per experiment. The batch loss already includes its scaling.
    partials = Matrix{Float64}(undef, length(selectors), length(runs))
    _batch_foreach(m, length(runs)) do b
        grad = _reverse_run(runs[b], m.analysis, paths, selectdim(seed, 2, b))
        partials[:,b] = view(grad, 1:length(selectors))
        if dx !== nothing
            dx[:, b] .+= view(grad, length(selectors)+1:length(paths))
        end
    end
    if dp !== nothing
        for (j, k) in enumerate(keys(dp))
            dp[k][1] += sum(view(partials, j, :)) * (k in m.linear ? 1.0 : physical[k])
        end
    end
    return nothing
end

# Keep sparse solver internals opaque to Enzyme when the layer is nested
# in a larger differentiable program. Accumulate into existing shadows.
import Enzyme.EnzymeRules: augmented_primal, reverse, RevConfigWidth,
    augmented_rule_return_type, needs_primal, needs_shadow

const _Argument = Union{Enzyme.Const, Enzyme.Duplicated, Enzyme.DuplicatedNoNeed}

function augmented_primal(config::RevConfigWidth{1}, ::Enzyme.Const{typeof(_predict)},
                          RT::Type{<:Enzyme.Annotation}, m::Enzyme.Const, ps::_Argument, x::_Argument)
    y, runs = _simulate_batch(m.val, ps.val, x.val, true)
    shadow = needs_shadow(config) ? zero(y) : nothing
    tape = (components(m.val, ps.val), runs, shadow)
    result = augmented_rule_return_type(typeof(config), RT, Any)
    return result(needs_primal(config) ? y : nothing, shadow, tape)
end

function reverse(::RevConfigWidth{1}, ::Enzyme.Const{typeof(_predict)},
                 ::Type{<:Enzyme.Annotation}, tape, m::Enzyme.Const, ps::_Argument, x::_Argument)
    physical, runs, shadow = tape
    if shadow !== nothing
        dp = ps isa Enzyme.Const ? nothing : ps.dval
        dx = x isa Enzyme.Const ? nothing : x.dval
        _pullback!(dp, dx, m.val, physical, runs, shadow)
    end
    return (nothing, nothing, nothing)
end
