"""Additional differential gate-drain capacitance with a smooth step in normalized Vgd."""
struct MillerCapacitance
    minimum::Float64
    maximum::Float64
    midpoint::Float64
    width::Float64
    function MillerCapacitance(; minimum, maximum, midpoint = 0.0, width = 1.0)
        lo, hi = map(x -> _si_value(x, Unitful.F), (minimum, maximum))
        mid, w = map(x -> _si_value(x, Unitful.V), (midpoint, width))
        all(isfinite, (lo, hi, mid, w)) && 0 <= lo <= hi && w > 0 ||
            throw(ArgumentError("require finite 0 ≤ minimum ≤ maximum and positive width"))
        new(lo, hi, mid, w)
    end
end

struct MillerCurve
    model::MillerCapacitance
    order::Int
end
MillerCurve(; model, order) = MillerCurve(model, order)
_logcosh_miller(x) = abs(x) + log1p(exp(-2abs(x))) - log(2)
function (curve::MillerCurve)(v, temperature)
    (; minimum, maximum, midpoint, width) = curve.model
    x = (v - midpoint) / width
    half = (maximum - minimum) / 2
    mean = minimum + half
    curve.order == 1 && return mean + half * tanh(x)
    curve.order == 2 && return half / width * (1 - tanh(x)^2)
    return mean * v + half * width * (_logcosh_miller(x) - _logcosh_miller(-midpoint / width))
end
_miller_law(m) = StorageLaw(MillerCurve(m, 0), MillerCurve(m, 1), MillerCurve(m, 2))
_SERIALIZABLE_STRUCTS["MillerCurve"] = MillerCurve
_SERIALIZABLE_STRUCTS["MillerCapacitance"] = MillerCapacitance
