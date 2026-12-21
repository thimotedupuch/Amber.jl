# Four-terminal second-order forward differentiation. The Hessian is needed for
# d/dv [dQ/dv * vdot] in Amber's voltage-based DAE, including away from DC.
struct _MOSJet{G, H}
    value::Float64
    gradient::NTuple{G, Float64}
    hessian::NTuple{H, Float64}
end
_MOSJet{G, H}(x::Real) where {G, H} = _MOSJet(Float64(x), ntuple(_ -> 0.0, G), ntuple(_ -> 0.0, H))
_MOSJet(x::Real) = _MOSJet{4, 16}(x)
_mos_variable(x, i, ::Val{O} = Val(2)) where {O} =
    _MOSJet(Float64(x), ntuple(j -> Float64(i == j), O == 0 ? 0 : 4), ntuple(_ -> 0.0, O == 2 ? 16 : 0))
Base.:+(a::_MOSJet, b::_MOSJet) = _MOSJet(a.value + b.value, a.gradient .+ b.gradient, a.hessian .+ b.hessian)
Base.:-(a::_MOSJet) = _MOSJet(-a.value, .-a.gradient, .-a.hessian)
Base.:-(a::_MOSJet, b::_MOSJet) = a + (-b)
function Base.:*(a::_MOSJet, b::_MOSJet)
    return _MOSJet(
        a.value * b.value, a.gradient .* b.value .+ b.gradient .* a.value,
        ntuple(length(a.hessian)) do k
            i = (k - 1) ÷ 4 + 1; j = (k - 1) % 4 + 1
            a.hessian[k] * b.value + b.hessian[k] * a.value +
                a.gradient[i] * b.gradient[j] + b.gradient[i] * a.gradient[j]
        end
    )
end
function _mos_lift(x::_MOSJet, value, first, second)
    return _MOSJet(
        value, x.gradient .* first, ntuple(length(x.hessian)) do k
            i = (k - 1) ÷ 4 + 1; j = (k - 1) % 4 + 1
            first * x.hessian[k] + second * x.gradient[i] * x.gradient[j]
        end
    )
end
Base.sqrt(x::_MOSJet) = _mos_lift(x, sqrt(x.value), 0.5 / sqrt(x.value), -0.25 / x.value^1.5)
Base.inv(x::_MOSJet) = _mos_lift(x, inv(x.value), -inv(x.value)^2, 2inv(x.value)^3)
Base.:/(a::_MOSJet, b::_MOSJet) = a * inv(b)
for op in (:+, :-, :*, :/)
    @eval Base.$op(a::_MOSJet, b::Real) = Base.$op(a, typeof(a)(b))
    @eval Base.$op(a::Real, b::_MOSJet) = Base.$op(typeof(b)(a), b)
end
Base.:^(a::_MOSJet, n::Integer) = n == 0 ? typeof(a)(1.0) : n == 1 ? a :
    _mos_lift(a, a.value^n, n * a.value^(n - 1), n * (n - 1) * a.value^(n - 2))

# Solve 2q + log(q) = v in log space; no exponential overflow in strong inversion.
_mos_value(x::_MOSJet) = x.value
_mos_value(x::Real) = x
_mos_lift(x::Real,value,first,second) = value
_mos_variable(x,i,::Val{:primal}) = x
_mos_zero(x::_MOSJet) = typeof(x)(0.0)
_mos_zero(x::Real) = zero(x)

function _mos_inversion(v)
    x = _mos_value(v)
    y = _select_positive(x-1,log(max(x,1)/2),x)
    for _ in 1:20
        q = exp(y)
        step = (2q + y - x) / (2q + 1)
        y -= step
        _mos_converged(step) && break
    end
    q = exp(y)
    return _mos_lift(v, q, q / (1 + 2q), q / (1 + 2q)^3)
end
_select_positive(x,a,b) = ifelse(x>0,a,b)
_mos_converged(step) = abs(step) < 2.0e-15

# Ward-Dutton drain partition after cancelling (qs-qd)^2 analytically.
# This remains regular at Vds=0; swapping endpoints gives the source charge.
function _mos_partition(a, b)
    return (16a^3 + 24b^3 + 32a^2 * b + 48a * b^2 + 25a^2 + 45b^2 + 50a * b + 10a + 20b) /
        (60 * (a + b + 1)^2)
end

function _mos_junction_charge(v, capacitance, model)
    potential = model.junction_potential; grading = model.junction_grading
    transition = 0.9potential
    x = _mos_value(v)
    base = 1 - min(x,transition) / potential
    first = capacitance * base^(-grading)
    value = capacitance * potential / (1 - grading) * (1 - base^(1 - grading)) +
        first * max(x-transition,0)
    second = _select_positive(x-transition,0.0,capacitance * grading / potential * base^(-grading-1))
    return _mos_lift(v, value, first, second)
end

function _mos_junction_current(v, saturation, ut)
    x = _mos_value(v) / ut
    limited = min(x,40)
    slope = exp(limited)
    value = expm1(limited) + slope * max(x-40,0)
    curvature = _select_positive(x-40,0.0,slope)
    return _mos_lift(v, saturation * value, saturation * slope / ut, saturation * curvature / ut^2)
end

function _charge_mos_evaluate(model::ChargeBasedMOSFET, kind, voltages; temperature = 300.0, order = Val(2))
    kind in (:nmos, :pmos) || throw(ArgumentError("MOS polarity must be :nmos or :pmos"))
    isfinite(temperature)&&temperature > 0 || throw(ArgumentError("temperature must be finite and positive"))
    polarity = kind === :nmos ? 1.0 : -1.0
    vd, vg, vs, vb = ntuple(i -> polarity * _mos_variable(voltages[i], i, order), 4)
    ut = _thermal_voltage(temperature); n = model.slope_factor
    threshold = model.threshold_voltage + model.threshold_temperature_coefficient * (temperature - model.reference_temperature)
    mobility = model.mobility * (temperature / model.reference_temperature)^model.mobility_temperature_exponent
    beta = mobility * model.oxide_capacitance * model.width / model.length * model.multiplicity
    # Smooth, symmetric DIBL preserves source/drain interchange at zero bias.
    span = sqrt((vd - vs)^2 + ut^2) - ut
    pinch = (vg - vb - threshold + model.dibl * span) / n
    qs = _mos_inversion((pinch - (vs - vb)) / ut)
    qd = _mos_inversion((pinch - (vd - vb)) / ut)
    # Mean endpoint inversion sets the vertical field. Use the channel
    # potential drop from inversion charge, bounded in pinch-off.
    reduction = 1 + model.mobility_degradation * n * ut * (qs + qd)
    if model.saturation_velocity > 0
        field = 2ut * (qs - qd) / model.length
        reduction = sqrt(reduction^2 + (mobility * field / model.saturation_velocity)^2)
    end
    channel = polarity * (2n * beta * ut^2) / reduction * (qs - qd) * (qs + qd + 1) *
        (1 + model.channel_length_modulation * span)
    scale = -polarity * 2n * model.oxide_capacitance * model.width * model.length * model.multiplicity * ut
    drain_charge = scale * _mos_partition(qs, qd)
    source_charge = scale * _mos_partition(qd, qs)
    gate_charge = -drain_charge - source_charge
    bulk_charge = _mos_zero(channel)
    charges = [drain_charge, gate_charge, source_charge, bulk_charge]
    currents = [channel, _mos_zero(channel), -channel, _mos_zero(channel)]
    for (other, capacitance) in (
            (1, model.gate_drain_overlap * model.width),
            (3, model.gate_source_overlap * model.width), (4, model.gate_bulk_capacitance),
        )
        overlap = polarity * capacitance * model.multiplicity * (vg - (vd, vg, vs, vb)[other])
        charges[2] += overlap; charges[other] -= overlap
    end
    for (terminal, area, perimeter) in (
            (1, model.drain_area, model.drain_perimeter),
            (3, model.source_area, model.source_perimeter),
        )
        junction_voltage = vb - (vd, vg, vs, vb)[terminal]
        capacitance = model.multiplicity * (
            model.junction_capacitance_density * area +
                model.junction_sidewall_capacitance * perimeter
        )
        charge = polarity * _mos_junction_charge(junction_voltage, capacitance, model)
        # Junction current density is specified at the analysis temperature;
        # no undocumented bandgap/temperature law is assumed for this parameter.
        saturation = model.multiplicity * model.junction_saturation_current_density * area
        current = polarity * _mos_junction_current(junction_voltage, saturation, ut)
        charges[4] += charge; charges[terminal] -= charge
        currents[4] += current; currents[terminal] -= current
    end
    return (;
        currents = Tuple(currents), charges = Tuple(charges), channel,
        source_inversion = _mos_value(qs), drain_inversion = _mos_value(qd),
        thermal_conductance = mobility / _mos_value(reduction) * abs(_mos_value(drain_charge) + _mos_value(source_charge)) / model.length^2,
    )
end

function _mosfet_channel(model::ChargeBasedMOSFET, kind::Symbol, vd, vg, vs, vb; temperature = 300.0)
    channel = _charge_mos_evaluate(model, kind, (vd, vg, vs, vb); temperature, order = Val(1)).channel
    return channel.value, channel.gradient
end

"""
    terminal_charges(model::ChargeBasedMOSFET, kind, vd, vg, vs, vb; temperature=300)

Quasi-static charges in coulombs, ordered/named `(drain, gate, source, bulk)`.
`kind` is `:nmos` or `:pmos`; voltages use physical terminal polarities.
The four charges sum to zero. See the charge-based MOS model manual for scope.
"""
function terminal_charges(model::ChargeBasedMOSFET, kind, vd, vg, vs, vb; temperature = 300.0)
    vd, vg, vs, vb = map(v -> _si_value(v, Unitful.V), (vd, vg, vs, vb))
    temperature = _si_value(temperature, Unitful.K)
    evaluated = _charge_mos_evaluate(model, kind, (vd, vg, vs, vb); temperature, order = Val(0))
    return NamedTuple{(:drain, :gate, :source, :bulk)}(map(q -> q.value * Unitful.C, evaluated.charges))
end

"""
    mosfet_operating_point(model::ChargeBasedMOSFET, kind, vd, vg, vs, vb; temperature=300)

Characterize one transistor without building a circuit. Returns channel `id`,
`gm`, `gds`, `gmb`, `gm_over_id`, `intrinsic_gain`, terminal currents/charges,
`capacitance_matrix` (dQᵢ/dVⱼ in drain/gate/source/bulk order), and normalized
source/drain inversion charges. Ratios are `NaN` when their denominator is zero.
`gm`, `gds`, and `gmb` are signed derivatives at the physical drain terminal.
"""
function mosfet_operating_point(model::ChargeBasedMOSFET, kind, vd, vg, vs, vb; temperature = 300.0)
    vd, vg, vs, vb = map(v -> _si_value(v, Unitful.V), (vd, vg, vs, vb))
    temperature = _si_value(temperature, Unitful.K)
    e = _charge_mos_evaluate(model, kind, (vd, vg, vs, vb); temperature, order = Val(1))
    id = e.channel.value; gds, gm, _, gmb = e.channel.gradient
    names = (:drain, :gate, :source, :bulk)
    return (;
        id = id * Unitful.A, gm = gm * Unitful.S, gds = gds * Unitful.S, gmb = gmb * Unitful.S,
        gm_over_id = (iszero(id) ? NaN : abs(gm / id)) / Unitful.V,
        intrinsic_gain = iszero(gds) ? NaN : abs(gm / gds),
        currents = NamedTuple{names}(map(x -> x.value * Unitful.A, e.currents)),
        charges = NamedTuple{names}(map(x -> x.value * Unitful.C, e.charges)),
        capacitance_matrix = [e.charges[i].gradient[j] for i in 1:4,j in 1:4] .* Unitful.F,
        source_inversion = e.source_inversion, drain_inversion = e.drain_inversion,
        temperature = Float64(temperature) * Unitful.K,
    )
end

"""
    self_heated_operating_point(model, kind, vd, vg, vs, vb;
        thermal_resistance, ambient=300, maximum_temperature=500)

Find a DC heat balance for a single voltage-biased intrinsic charge MOS.
Temperatures are in K and thermal resistance in K/W. Includes DC junction
losses. Assumes one stable equilibrium inside the specified interval.
The returned electrical derivatives are isothermal at the solved temperature.
"""
function self_heated_operating_point(model::ChargeBasedMOSFET, kind, vd, vg, vs, vb;
        thermal_resistance, ambient=300.0, maximum_temperature=500.0)
    r = _si_value(thermal_resistance, Unitful.K / Unitful.W)
    ta = _si_value(ambient, Unitful.K)
    limit = _si_value(maximum_temperature, Unitful.K)
    all(isfinite, (r,ta,limit)) && r >= 0 && 0 < ta < limit ||
        throw(ArgumentError("require nonnegative thermal resistance and 0 < ambient < maximum_temperature"))
    v = map(x -> _si_value(x,Unitful.V), (vd,vg,vs,vb))
    all(isfinite, v) || throw(ArgumentError("terminal voltages must be finite"))
    function dissipation(t)
        e = _charge_mos_evaluate(model,kind,v; temperature=t,order=Val(0))
        watts = sum((v[i]-v[4])*e.currents[i].value for i in 1:3)
        isfinite(watts) || throw(ArgumentError("nonfinite device power"))
        return max(0.0, watts)
    end
    residual(t) = t - ta - r*dissipation(t)
    lo, hi = ta, limit
    if residual(lo) < 0
        residual(hi) >= 0 || throw(ArgumentError("no bracketed heat balance below maximum_temperature"))
        for _ in 1:80
            mid = (lo + hi)/2
            residual(mid) < 0 ? (lo = mid) : (hi = mid)
            hi-lo < 1e-8 && break
        end
    end
    abs(residual(lo)) < 1e-6 || throw(ArgumentError("heat balance did not converge"))
    return (; temperature=lo*Unitful.K, power=dissipation(lo)*Unitful.W,
        point=mosfet_operating_point(model,kind,v...; temperature=lo))
end
