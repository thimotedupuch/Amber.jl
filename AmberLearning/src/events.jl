# The integration controller is held fixed, but a switch crossing is a root
# of the control voltage, not a prescribed grid point. Differentiate the
# bracketed Euler solve before injection and the accepted solve separately.
_moving(s) = s.midpoint || s.crossing !== nothing

function _axis_product(axis, values, ctx, probe, weights)
    return _measure_loss(values, (; ctx..., axis), probe, weights)
end

function _seed_time!(dt, times, probe, result, weights)
    indices = searchsortedfirst.(Ref(times), result.axis)
    d_axis = zero(result.axis)
    Enzyme.autodiff(Enzyme.set_runtime_activity(Enzyme.Reverse), _axis_product, Enzyme.Active,
        Enzyme.Duplicated(result.axis, d_axis), Enzyme.Const(result.values),
        Enzyme.Const(_context(result)), Enzyme.Const(probe), Enzyme.Const(weights))
    dt[indices] .+= d_axis
end

function _source_product(t, batch, state, temp, lambda)
    sink = (; residual=zero(state), jacobian=(; nzval=nothing))
    Amber._assemble_batch!(sink, batch, state, zero(state), t, 0.0, :time, 1.0, temp)
    return sum(sink.residual .* lambda)
end

# At an Euler solution f + (q - q_prev - injection)/h = 0, the
# derivative of the storage term with respect to the end time is f/h.
function _time_product(cc, s, state, temp, lambda)
    product = 0.0
    for batch in cc.parameters.batches
        kind = Amber._batch_kind(batch)
        if kind in (:voltage_source, :current_source)
            any(p -> get(p, :waveform, nothing) !== nothing, batch.parameters) || continue
        elseif !(kind in (:behavioral_current_source, :behavioral_voltage_source))
            continue
        end
        product += only(Enzyme.autodiff(Enzyme.Forward, _source_product, Enzyme.Duplicated,
            Enzyme.Duplicated(s.time, 1.0), Enzyme.Const(batch), Enzyme.Const(state),
            Enzyme.Const(temp), Enzyme.Const(lambda)))
    end
    return product
end

function _event_pullback!(dt, dq, gradient, directions, steps, k, cc, a, lambda)
    s = steps[k]
    prev = steps[s.prev]
    temp = a.temperature
    if !iszero(s.gamma) && _moving(steps[s.older])
        # Only the older endpoint can move in BDF2: an event forces
        # first order both at the crossing and on the subsequent step.
        older = steps[s.older]
        q = Amber._storage(cc, s.state; temperature=temp)
        qp = Amber._storage(cc, prev.state; temperature=temp)
        qo = Amber._storage(cc, older.state; temperature=temp)
        d = (q - qo) / (s.time - older.time)^2 - (qp - qo) / (prev.time - older.time)^2
        dt[s.older] -= sum(lambda .* d)
    end
    (_moving(s) || _moving(prev)) || return
    f = Amber.residual(cc, s.state, zero(s.state), s.time; temperature=temp)
    storage = s.alpha * sum(lambda .* f)
    dt[s.prev] += storage
    _moving(s) || return
    dt[k] -= storage + _time_product(cc, s, s.state, temp, lambda)
    if s.midpoint
        dt[s.prev] += dt[k] / 2
        return
    end

    event = s.crossing
    batch = cc.parameters.batches[event.batch]
    j = event.device
    n = Amber._sensitivity_projection(cc, batch.terminals[3][j], batch.terminals[4][j])
    u = event.before_injection
    g, c = Amber._static_dynamic_jacobians(cc, u, s.time; temperature=temp)
    factor = Amber._sensitivity_factor(g + s.alpha * c, a.solver, "singular event Jacobian")
    z = factor' \ n
    pre = Amber.residual(cc, u, zero(u), s.time; temperature=temp)
    slope = s.alpha * sum(z .* pre) + _time_product(cc, s, u, temp, z)
    isfinite(slope) && !iszero(slope) ||
        throw(ArgumentError("switch crossing has no finite nonzero slope"))
    multiplier = dt[k] / slope
    z .*= multiplier
    dq[s.prev] .+= s.alpha .* z
    dt[s.prev] += s.alpha * sum(z .* pre)
    _accumulate!(gradient, directions, cc, u, s.time, :time, temp, -z, -s.alpha .* z)
    threshold = Amber.ParameterLocation(event.batch, j, :threshold)
    injection = Amber.ParameterLocation(event.batch, j, :charge_injection)
    held = batch.terminals[2][j]
    for (i, rates) in enumerate(directions)
        gradient[i] -= multiplier * get(rates, threshold, 0.0)
        if event.falling && held != 0
            gradient[i] += s.alpha * lambda[held] * get(rates, injection, 0.0)
        end
    end
end
