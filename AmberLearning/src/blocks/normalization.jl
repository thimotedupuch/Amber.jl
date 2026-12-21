"""
    AutomaticGainControl(; target, attack, release)

Adjust gain from a measured envelope with separate attack and release times. Call
`block(input, envelope, dt)` to obtain both the adjusted output and updated envelope.
Time constants and the step size are in seconds.
"""
function AutomaticGainControl(; target, attack, release)
    _static_nonnegative((target,))
    _static_positive((attack, release))
    return AnalogBlock(:AutomaticGainControl, (; target, attack, release),
        (x, envelope, dt) -> begin
            _static_nonnegative((envelope, dt))
            magnitude = abs(x)
            tau = magnitude > envelope ? attack : release
            next = envelope + (magnitude - envelope) * -expm1(-dt / tau)
            return (iszero(next) ? zero(x) : x * target / next, next)
        end)
end

"""
    DivisiveNormalization(channels; epsilon)

Divide each nonnegative activity by the group sum plus a stabilizing offset.
"""
function DivisiveNormalization(channels::Integer; epsilon=1e-8)
    _static_positive((channels, epsilon))
    return AnalogBlock(:DivisiveNormalization, (; channels, epsilon), x -> begin
        _static_channels(x, channels)
        _static_nonnegative(x)
        x ./ (sum(x; dims=1) .+ epsilon)
    end)
end

"""
    SoftmaxCurrent(channels; total_current, thermal_voltage)

Distribute a fixed current among branches in proportion to exponential voltage
responses.
"""
function SoftmaxCurrent(channels::Integer; total_current, thermal_voltage)
    _static_positive((channels, thermal_voltage))
    _static_nonnegative((total_current,))
    return AnalogBlock(:SoftmaxCurrent, (; channels, total_current, thermal_voltage), x -> begin
        _static_channels(x, channels)
        z = exp.((x .- maximum(x; dims=1)) ./ thermal_voltage)
        total_current .* z ./ sum(z; dims=1)
    end)
end

"""
    WinnerTakeAll(channels; bias_current)

Let competing branches inhibit weaker responses by sharing a current budget. The
ideal model allocates the bias current equally among channels tied for maximum input.
"""
function WinnerTakeAll(channels::Integer; bias_current)
    _static_positive((channels,))
    _static_nonnegative((bias_current,))
    return AnalogBlock(:WinnerTakeAll, (; channels, bias_current), x -> begin
        _static_channels(x, channels)
        winners = x .== maximum(x; dims=1)
        bias_current .* winners ./ sum(winners; dims=1)
    end)
end

"""
    LateralInhibition(couplings)

Suppress neighboring channels according to the inhibitory coupling matrix.
"""
function LateralInhibition(couplings::AbstractMatrix)
    couplings = copy(couplings)
    size(couplings, 1) == size(couplings, 2) ||
        throw(DimensionMismatch("inhibition requires a square matrix"))
    _static_nonnegative(couplings)
    return AnalogBlock(:LateralInhibition, (; couplings), x -> max.(x .- couplings*x, 0))
end

function _static_channels(x, channels)
    size(x, 1) == channels || throw(DimensionMismatch("expected $channels channels"))
end
