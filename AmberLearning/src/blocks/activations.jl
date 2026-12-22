"""
    DifferentialPair(; bias_current, thermal_voltage)

Steer bias current between matched branches. The ideal bipolar differential output
follows tanh of the differential voltage divided by twice the thermal voltage.
"""
function DifferentialPair(; bias_current, thermal_voltage)
    _static_nonnegative((bias_current,))
    _static_positive((thermal_voltage,))
    transfer(v) = bias_current * tanh(v / (2thermal_voltage))
    slope(v) = bias_current / (2thermal_voltage) * (1 - tanh(v / (2thermal_voltage))^2)
    return _static_unary(:DifferentialPair, (; bias_current, thermal_voltage), transfer, slope;
        current=true)
end

"""
    Rectifier(; threshold)

Pass the positive excursion above a device threshold.
"""
Rectifier(; threshold=0) = _static_unary(:Rectifier, (; threshold),
    x -> max(x - threshold, zero(x)), x -> x > threshold ? one(x) : zero(x))

"""
    SaturatingAmplifier(; gain, rails)

Amplify a voltage with output swing bounded by the supply rails.
"""
function SaturatingAmplifier(; gain, rails)
    low, high = rails
    _static_ordered(low, high)
    return _static_unary(:SaturatingAmplifier, (; gain, rails),
        x -> clamp(gain*x, low, high), x -> low < gain*x < high ? gain : zero(gain))
end

"""
    SoftRectifier(; scale)

Combine exponential and logarithmic stages for a smooth positive-part response.
"""
function SoftRectifier(; scale)
    _static_positive((scale,))
    return _static_unary(:SoftRectifier, (; scale),
        x -> max(x, zero(x)) + scale * log1p(exp(-abs(x) / scale)),
        x -> (1 + tanh(x / (2scale))) / 2)
end

"""
    Threshold(level)

Compare the input voltage with a switching level.
"""
Threshold(level) = _static_unary(:Threshold, (; level),
    x -> x >= level ? one(x) : zero(x), zero)

"""
    SchmittTrigger(low, high; initial=false, tau=1e-6)

Switch at separate rising and falling thresholds and retain the previous state between
them. The storage time constant is `tau` in seconds. The zero-state circuit
initialization corresponds to `initial`. Start inside the band to retain that state.
"""
function SchmittTrigger(low, high; initial=false, tau=1e-6)
    isfinite(low) && isfinite(high) && low < high ||
        throw(ArgumentError("Schmitt thresholds must be strictly ordered and finite"))
    _static_positive((tau,))
    initial = Bool(initial)
    return AnalogBlock(:SchmittTrigger, (; low, high, initial, tau);
        build=(b, inputs, outputs, gnd, name) -> begin
            _static_arity(inputs, outputs, 1, 1)
            input = only(inputs)
            if initial
                inverted = Amber.node!(b, Symbol(name, :_inverted))
                reference = Amber.node!(b, Symbol(name, :_reference))
                Amber.add!(b, Amber.voltage_source(reference, gnd; dc=1); name=Symbol(name, :_bias))
                _static_vcvs!(b, inverted, gnd, only(outputs), reference, -1, Symbol(name, :_invert))
                comparator = Amber.hysteretic_comparator(gnd, input, inverted, gnd;
                    lower=-high, upper=-low, low=0, high=1, tau)
            else
                comparator = Amber.hysteretic_comparator(input, gnd, only(outputs), gnd;
                    lower=low, upper=high, low=0, high=1, tau)
            end
            Amber.add!(b, comparator; name)
        end)
end

"""
    DeadZone(low, high)

Suppress inputs inside the interval and pass excursions beyond its edges.
"""
function DeadZone(low, high)
    _static_ordered(low, high)
    return _static_unary(:DeadZone, (; low, high),
        x -> x - clamp(x, low, high), x -> low <= x <= high ? zero(x) : one(x))
end

"""
    FullWaveRectifier(; gain)

Convert both input polarities to a positive magnitude.
"""
FullWaveRectifier(; gain=1) = _static_unary(:FullWaveRectifier, (; gain),
    x -> gain * abs(x), x -> gain * sign(x))

function _static_ordered(low, high)
    low <= high || throw(ArgumentError("expected ordered limits"))
end

function _static_unary(kind, params, transfer, slope; current=false)
    return AnalogBlock(kind, params; build=(b, inputs, outputs, gnd, name) -> begin
        _static_arity(inputs, outputs, 1, 1)
        controls = ((only(inputs), gnd),)
        gradient = (v, t) -> (slope(v[1]), zero(v[2]), zero(v[3]), zero(v[4]))
        if current
            source = Amber.behavioral_current_source(controls, gnd, only(outputs);
                current=(v, t) -> transfer(v[1]), gradient)
        else
            source = Amber.behavioral_voltage_source(controls, only(outputs), gnd;
                voltage=(v, t) -> transfer(v[1]), gradient)
        end
        Amber.add!(b, source; name)
    end)
end
