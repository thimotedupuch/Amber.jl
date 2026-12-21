diode(a, b; model = JunctionDiode(), kw...) = _component(:diode, a, b; model, kw...)
npn(c, b, e; model = GummelPoonBJT(), kw...) = _component(:npn, c, b, e; model, kw...)
"""PNP transistor using the polarity-reversed Gummel–Poon model."""
pnp(c, b, e; model = GummelPoonBJT()) = _component(:pnp, c, b, e; model)

_bjt_polarity(kind) = kind === :pnp ? -1.0 : 1.0

function _mosfet_component(
        kind, d, g, s, b; model = Level1MOSFET(), width = nothing, length = nothing,
        multiplicity = nothing, drain_area = nothing, source_area = nothing,
        drain_perimeter = nothing, source_perimeter = nothing, kw...
    )
    for (name, value) in pairs((; width, length, multiplicity, drain_area, source_area, drain_perimeter, source_perimeter))
        value === nothing && continue
        model isa ChargeBasedMOSFET || throw(ArgumentError("explicit MOS geometry requires ChargeBasedMOSFET"))
        model = with_model_parameter(model, name, value)
    end
    return _component(kind, d, g, s, b; model, kw...)
end
nmos(d, g, s, b; kw...) = _mosfet_component(:nmos, d, g, s, b; kw...)
pmos(d, g, s, b; kw...) = _mosfet_component(:pmos, d, g, s, b; kw...)

"""Channel current leaving the drain and its derivatives with respect to d, g, s, b."""
function _mosfet_channel(model::Level1MOSFET, kind::Symbol, vd, vg, vs, vb; temperature = 300.0, tangent=true)
    data = getfield(model, :data)
    polarity = kind === :nmos ? 1.0 : -1.0
    ud, ug, us, ub = polarity .* (vd, vg, vs, vb)
    low = min(ud,us)
    twice_phi = 2 * data.surface_potential
    root_argument = max(twice_phi + low - ub, eps(Float64))
    root = sqrt(root_argument)
    threshold = data.threshold_voltage + data.body_effect * (root - sqrt(twice_phi))
    overdrive = ug - low - threshold
    vds = abs(ud-us); β = data.transconductance; λ = data.channel_length_modulation
    drop = min(vds,max(overdrive,0))
    base = β * drop * (overdrive - drop / 2)
    current = base * (1 + λ * vds)
    normalized = _select_positive(us-ud,-current,current)
    tangent || return polarity * normalized, nothing
    reverse = ud < us
    body_slope = root_argument > eps(Float64) ? data.body_effect / (2root) : 0.0
    overdrive <= 0 && return (zero(current), (0.0, 0.0, 0.0, 0.0))
    if vds < overdrive
        d_overdrive = β * vds * (1 + λ * vds)
        d_vds = β * ((overdrive - vds) * (1 + λ * vds) + λ * (overdrive * vds - vds^2 / 2))
    else
        d_overdrive = β * overdrive * (1 + λ * vds)
        d_vds = β * overdrive^2 * λ / 2
    end
    d_high = d_vds
    d_gate = d_overdrive
    d_low = -d_vds - d_overdrive * (1 + body_slope)
    d_bulk = d_overdrive * body_slope
    if reverse
        derivatives = (-d_low, -d_gate, -d_high, -d_bulk)
    else
        derivatives = (d_high, d_gate, d_low, d_bulk)
    end
    return polarity * normalized, derivatives
end

function _junction_depletion(model::JunctionDiode, voltage)
    data = getfield(model, :data)
    capacitance = data.junction_capacitance; potential = data.junction_potential; grading = data.grading_coefficient
    _structural_zero(capacitance) && return zero(voltage)
    transition = 0.9 * potential
    base(v) = abs(1 - grading) < 1.0e-12 ? -capacitance * potential * log1p(-v / potential) : capacitance * potential / (1 - grading) * (1 - (1 - v / potential)^(1 - grading))
    ctransition = capacitance * (1 - transition / potential)^(-grading)
    return base(min(voltage,transition)) + ctransition * max(voltage-transition,0)
end

charge(model::JunctionDiode, voltage::Real; temperature = 300.0) =
    _diode_charge(model, voltage, temperature)

function _diode_charge(model, voltage, temperature)
    data = getfield(model, :data); vt = _thermal_voltage(temperature) * data.ideality
    forward, _ = _limited_exponential(voltage / vt)
    return _junction_depletion(model, voltage) + data.transit_time * data.saturation_current * forward
end

# dC/dv, using exactly the same continuation as charge and capacitance.
function _capacitance_slope(model::JunctionDiode, voltage; temperature = 300.0)
    data = getfield(model, :data); potential = data.junction_potential
    depletion = voltage < 0.9potential ? data.junction_capacitance * data.grading_coefficient /
        potential * (1 - voltage / potential)^(-data.grading_coefficient - 1) : 0.0
    vt = _thermal_voltage(temperature) * data.ideality; argument = voltage / vt
    diffusion = -80 < argument < 80 ? data.transit_time * data.saturation_current * exp(argument) / vt^2 : 0.0
    return depletion + diffusion
end

function differential_capacitance(model::JunctionDiode, voltage::Real; temperature = 300.0)
    data = getfield(model, :data); potential = data.junction_potential; transition = 0.9 * potential
    depletion = data.junction_capacitance == 0 ? 0.0 : data.junction_capacitance * (1 - min(voltage, transition) / potential)^(-data.grading_coefficient)
    vt = _thermal_voltage(temperature) * data.ideality; _, slope = _limited_exponential(voltage / vt)
    return depletion + data.transit_time * data.saturation_current * slope / vt
end

function _diode_conduction(model::JunctionDiode, voltage, temperature)
    data = getfield(model, :data); vt = _thermal_voltage(temperature) * data.ideality
    forward, forward_slope = _limited_exponential(voltage / vt)
    current = data.saturation_current * forward; conductance = data.saturation_current * forward_slope / vt
    if isfinite(data.breakdown_voltage)
        avalanche_argument = (-voltage - data.breakdown_voltage) / vt
        avalanche, avalanche_slope = _limited_exponential(max(avalanche_argument,0))
        current -= data.breakdown_current * avalanche
        conductance += _select_positive(avalanche_argument,
            data.breakdown_current * avalanche_slope / vt, zero(conductance))
    end
    return current, conductance
end

charge(model::JunctionDiode, voltage::Unitful.AbstractQuantity; temperature=300.0) =
    charge(model, _si_value(voltage, Unitful.V); temperature=_si_value(temperature, Unitful.K)) * Unitful.C

differential_capacitance(model::JunctionDiode, voltage::Unitful.AbstractQuantity; temperature=300.0) =
    differential_capacitance(model, _si_value(voltage, Unitful.V); temperature=_si_value(temperature, Unitful.K)) * Unitful.F
_structural_zero(x) = iszero(x)
