# Resolve the path once, outside AD. Keep the exact sampled trace used by
# Amber, including the derivative stencil for displacement currents.
struct _Probe{B,K,N,E}
    index::Int
    batch::B
    device::Int
    kind::K
    name::N
    branch::E
end

function _readout(result, obs)
    if !(obs isa Amber.Observable)
        obs = something(Amber._named_observable(result, obs), Amber.voltage(obs))
    end
    cc = result.compiled
    if obs.kind in (:voltage, :state)
        return Amber._linear_output_selector(cc, obs)
    end
    name = Amber._observable_name(obs.target)
    i, batch, device = Amber._sensitivity_device(cc, name)
    return _Probe(i, batch, device, Val(obs.kind), name, obs.extra)
end

function _context(result)
    stats = (; temperature=result.analysis.temperature,
              bdf_orders=get(result.stats, :bdf_orders, nothing))
    if result.analysis isa Amber.SmallSignal
        stats = (; stats..., operating_point=result.stats[:operating_point])
    end
    return (; result.axis, result.analysis, stats)
end

_read(values, ctx, selector::AbstractVector) = vec(transpose(selector) * values)
_read(values, ctx, probe::_Probe) = _measure((; ctx..., values), probe, probe.batch)

function _measure(r, p, batch)
    if p.kind isa Val{:current}
        return Amber._device_current_si(r, batch, p.device, p.name, p.branch)
    elseif p.kind isa Val{:power}
        return Amber._device_power_si(r, batch, p.device, p.name)
    elseif p.kind isa Val{:charge}
        return Amber._device_charge_si(r, batch, p.device, p.name)
    end
    throw(ArgumentError("unsupported Amber observable"))
end

_measure_loss(values, ctx, probe, weights) = sum(weights .* _read(values, ctx, probe))

function _direct_loss(value, field, values, ctx, probe, weights)
    updated = Amber._sensitivity_batch(probe.batch, probe.device, field, value)
    return real(sum(weights .* _measure((; ctx..., values), probe, updated)))
end

function _seed_readout!(dz, gradient, metric::AbstractVector, run, directions, weights)
    dz .+= metric .* transpose(weights)
end

function _seed_readout!(dz, gradient, probe::_Probe, run, directions, weights)
    values = run.result.values
    ctx = _context(run.result)
    Enzyme.autodiff(Enzyme.set_runtime_activity(Enzyme.Reverse), _measure_loss, Enzyme.Active,
        Enzyme.Duplicated(values, dz), Enzyme.Const(ctx), Enzyme.Const(probe), Enzyme.Const(weights))
    _direct!(gradient, probe, run, directions, weights)
end

function _direct!(gradient, probe, run, directions, weights)
    values = run.result.values
    ctx = _context(run.result)
    # A measured current or charge can depend explicitly on the device
    # field even if the state trajectory is held fixed.
    for (j, rates) in enumerate(directions), (loc, rate) in rates
        loc.batch == probe.index && loc.device == probe.device || continue
        value = Amber._parameter_at(run.cc.parameters.batches, loc)
        gradient[j] += only(Enzyme.autodiff(Enzyme.set_runtime_activity(Enzyme.Forward), _direct_loss, Enzyme.Duplicated,
            Enzyme.Duplicated(value, convert(typeof(value), rate)), Enzyme.Const(Val(loc.field)),
            Enzyme.Const(values), Enzyme.Const(ctx), Enzyme.Const(probe), Enzyme.Const(weights)))
    end
end
