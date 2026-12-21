resistor(a, b; value = 1.0, kw...) = _component(:resistor, a, b; value = value isa IdealResistor ? value.value : value, kw...)
capacitor(a, b; value = 1.0, kw...) = _component(:capacitor, a, b; value = value isa IdealCapacitor ? value.value : value, kw...)
inductor(a, b; value = 1.0, kw...) = _component(:inductor, a, b; value, kw...)
conductance(a, b; value = 1.0, kw...) = _component(:conductance, a, b; value, kw...)

"""A scalar charge or flux law with analytic first and second derivatives.

Each callback takes `(x, temperature)` in SI units. Use voltage for charge
and branch current for flux. The temperature is fixed during each analysis.
"""
struct StorageLaw{F,D,H}
    value::F
    slope::D
    curvature::H
end

"""Create a two-terminal capacitor with current equal to the time derivative of charge."""
charge_capacitor(p, n; law::StorageLaw) = _component(:charge_capacitor, p, n; law)

"""Create a two-terminal inductor with voltage equal to the time derivative of flux linkage."""
flux_inductor(p, n; law::StorageLaw) = _component(:flux_inductor, p, n; law)

# Named callables keep the built-in saturation curve portable across processes.
struct SaturationCurve{T}
    order::Int
    high::T
    difference::T
    scale::T
end
function SaturationCurve(; order, high, difference, scale)
    order in 0:2 && high > 0 && difference >= 0 && scale > 0 &&
        all(isfinite, (high, difference, scale)) || throw(ArgumentError("invalid saturation curve"))
    return SaturationCurve(order, promote(high, difference, scale)...)
end
function (curve::SaturationCurve)(i, temperature)
    (; order, high, difference, scale) = curve
    ratio = tanh(i / scale)
    order == 0 && return high * i + difference * scale * ratio
    order == 1 && return high + difference * (1 - ratio^2)
    return -2 * (difference / scale) * ratio * (1 - ratio^2)
end
StorageLaw(; value, slope, curvature) = StorageLaw(value, slope, curvature)
_SERIALIZABLE_STRUCTS["StorageLaw"] = StorageLaw
_SERIALIZABLE_STRUCTS["SaturationCurve"] = SaturationCurve

"""Create a smooth saturating inductor specified by zero-bias and saturated differential inductances."""
function saturable_inductor(p, n; inductance, saturated_inductance, saturation_current)
    low = _si_value(inductance, Unitful.H)
    high = _si_value(saturated_inductance, Unitful.H)
    scale = _si_value(saturation_current, Unitful.A)
    isfinite(low) && isfinite(high) && 0 < high <= low ||
        throw(ArgumentError("require 0 < saturated_inductance <= inductance"))
    isfinite(scale) && scale > 0 || throw(ArgumentError("saturation_current must be finite and positive"))
    difference = low - high
    curve(order) = SaturationCurve(; order, high, difference, scale)
    law = StorageLaw(curve(0), curve(1), curve(2))
    return flux_inductor(p, n; law)
end

function _validate_coupled_parameter(field, value)
    if field in (:primary, :secondary)
        isfinite(value) && value > 0 || throw(ArgumentError("$field inductance must be finite and positive"))
    elseif field === :coupling
        isfinite(value) && abs(value) < 1 || throw(ArgumentError("coupling must be finite with magnitude less than one"))
    end
    return value
end

"""Create two windings with signed mutual inductance `coupling * sqrt(primary * secondary)`.

The first terminal of each winding defines positive current and the dotted end.
"""
function coupled_inductors(p1, n1, p2, n2; primary, secondary, coupling)
    primary = _validate_coupled_parameter(:primary, _si_value(primary, Unitful.H))
    secondary = _validate_coupled_parameter(:secondary, _si_value(secondary, Unitful.H))
    coupling = _validate_coupled_parameter(:coupling, _si_value(coupling, Unitful.NoUnits))
    return _component(:coupled_inductors, p1, n1, p2, n2; primary, secondary, coupling)
end

_mutual_inductance(parameters) = parameters.coupling * sqrt(parameters.primary) * sqrt(parameters.secondary)
