function _lif(C, R, rest, threshold, reset)
    C = _dynamic_positive(C, "capacitance")
    all(isfinite, (rest, threshold, reset)) && reset < threshold ||
        throw(ArgumentError("expected finite voltages and reset below threshold"))
    function evaluate(current; dt, state=rest, firing_threshold=threshold)
        dt = _dynamic_positive(dt, "time step")
        next = if isinf(R)
            state + dt * current / C
        else
            target = rest + R * current
            state - expm1(-dt / (R * C)) * (target - state)
        end
        spike = next >= firing_threshold
        return (; spike, state=spike ? reset : next)
    end
    kind = isinf(R) ? :IntegrateAndFire : :LeakyIntegrateAndFire
    return AnalogBlock(kind, (; C, R, rest, threshold, reset, ninputs=1, noutputs=1), evaluate)
end

"""
    IntegrateAndFire(C; threshold=1, reset=0)

Call `block(current; dt, state=reset)` for the step-end spike flag and voltage
state. The input current is held constant and each step may emit one spike.
"""
IntegrateAndFire(C; threshold=1, reset=0) = _lif(C, Inf, reset, threshold, reset)

"""
    LeakyIntegrateAndFire(R, C; rest=0, threshold=1, reset=rest)

Like `IntegrateAndFire`, with exponential relaxation toward `rest`
in the absence of input current.
"""
LeakyIntegrateAndFire(R, C; rest=0, threshold=1, reset=rest) =
    _lif(C, _dynamic_positive(R, "resistance"), rest, threshold, reset)

"""
    AdaptiveLIF(neuron; adaptation)

Increase the threshold by `adaptation.increment` volts after a spike, then
relax with `adaptation.time_constant` in seconds. State has fields
`voltage` and `offset`.
"""
function AdaptiveLIF(neuron; adaptation)
    neuron isa AnalogBlock && neuron.kind in (:IntegrateAndFire, :LeakyIntegrateAndFire) ||
        throw(ArgumentError("expected an integrate-and-fire neuron"))
    increment = adaptation.increment
    isfinite(increment) && increment >= 0 || throw(ArgumentError("invalid threshold increment"))
    τ = _dynamic_positive(adaptation.time_constant, "time constant")
    function evaluate(current; dt, state=(; voltage=neuron.params.rest, offset=0))
        dt = _dynamic_positive(dt, "time step")
        offset = state.offset * exp(-dt / τ)
        result = neuron(current; dt, state=state.voltage,
            firing_threshold=neuron.params.threshold + offset)
        return (; spike=result.spike, state=(; voltage=result.state, offset=offset + increment * result.spike))
    end
    return AnalogBlock(:AdaptiveLIF, (; neuron, adaptation, ninputs=1, noutputs=1), evaluate)
end

function _synapse(kind, conductance, reversal)
    isfinite(conductance) && conductance >= 0 && isfinite(reversal) ||
        throw(ArgumentError("invalid conductance or reversal potential"))
    evaluate(activation, voltage) = activation * conductance * (reversal - voltage)
    evaluate(input) = evaluate(input...)
    function build(b, inputs, outputs, gnd, name)
        _dynamic_ports(inputs, outputs, 2, 1)
        activation, postsynaptic = inputs
        controls = ((activation, gnd), (postsynaptic, gnd))
        current(v, _) = evaluate(v[1], v[2])
        gradient(v, _) = (conductance * (reversal - v[2]), -conductance * v[1], 0, 0)
        Amber.add!(b, Amber.behavioral_current_source(controls, gnd, only(outputs); current, gradient);
            name=Symbol(name, :_synapse))
        return nothing
    end
    return AnalogBlock(kind, (; conductance, reversal, ninputs=2, noutputs=1, quantity=:current), evaluate; build)
end

"""Return inward current `activation*conductance*(reversal-voltage)`."""
ExcitatorySynapse(; conductance, reversal) = _synapse(:ExcitatorySynapse, conductance, reversal)

"""Return current toward the inhibitory reversal potential."""
InhibitorySynapse(; conductance, reversal) = _synapse(:InhibitorySynapse, conductance, reversal)

"""
    SynapticFilter(; time_constant)

Call `block(pulse; dt, state=0)` to decay the previous current over `dt`
and add the amplitude of a step-end pulse.
"""
function SynapticFilter(; time_constant)
    τ = _dynamic_positive(time_constant, "time constant")
    evaluate(pulse; dt, state=0) = state * exp(-_dynamic_positive(dt, "time step") / τ) + pulse
    return AnalogBlock(:SynapticFilter, (; time_constant=τ, ninputs=1, noutputs=1), evaluate)
end

"""
    Refractory(duration)

Call `block(spike; dt, state=0)` with a proposed step-end spike and the
previous remaining refractory time. Return the accepted spike and new
remaining time in seconds.
"""
function Refractory(duration)
    isfinite(duration) && duration >= 0 || throw(ArgumentError("invalid refractory duration"))
    function evaluate(spike::Bool; dt, state=0)
        remaining = max(0, state - _dynamic_positive(dt, "time step"))
        accepted = spike && remaining == 0
        return (; spike=accepted, state=accepted ? duration : remaining)
    end
    return AnalogBlock(:Refractory, (; duration, ninputs=1, noutputs=1), evaluate)
end

"""
    SpikeEncoder(; encoding=:rate)

Return ordered event times within a `window` in seconds (default 1).
For `:rate`, interpret the amplitude as events per second and emit regularly
spaced events. For `:latency`, map amplitudes in [0, 1] to a single time
`(1 - amplitude) * window`.
"""
function SpikeEncoder(; encoding=:rate)
    encoding in (:rate, :latency) || throw(ArgumentError("unsupported spike encoding"))
    function evaluate(amplitude; window=1)
        window = _dynamic_positive(window, "window")
        isfinite(amplitude) && amplitude >= 0 || throw(ArgumentError("invalid amplitude"))
        if encoding === :latency
            amplitude <= 1 || throw(ArgumentError("latency amplitude must be in [0, 1]"))
            return [(1 - amplitude) * window]
        end
        count = floor(Int, amplitude * window)
        return [i / amplitude for i in 1:count]
    end
    return AnalogBlock(:SpikeEncoder, (; encoding, ninputs=1, noutputs=1), evaluate)
end

"""
    SpikeDecoder(; window, encoding=:rate)

Estimate the rate from event times inside the closed interval `[0, window]`.
For `:latency`, decode the first event and return zero if none is present.
"""
function SpikeDecoder(; window, encoding=:rate)
    window = _dynamic_positive(window, "window")
    encoding in (:rate, :latency) || throw(ArgumentError("unsupported spike encoding"))
    function evaluate(events)
        inside = [event for event in events if 0 <= event <= window]
        encoding === :rate && return length(inside) / window
        return isempty(inside) ? zero(window) : 1 - minimum(inside) / window
    end
    return AnalogBlock(:SpikeDecoder, (; window, encoding, ninputs=1, noutputs=1), evaluate)
end
