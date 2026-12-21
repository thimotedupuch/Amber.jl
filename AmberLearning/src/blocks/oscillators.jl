"""
    Oscillator(; frequency, amplitude=1)

Generate `amplitude*sin(2π*frequency*t + phase)` at time `t` in seconds.
This phase model assumes a steady amplitude and ignores startup transients.
Electrical assembly uses an ideal waveform voltage source with zero phase.
"""
function Oscillator(; frequency, amplitude=1)
    frequency = _dynamic_positive(frequency, "frequency")
    isfinite(amplitude) && amplitude >= 0 || throw(ArgumentError("invalid amplitude"))
    evaluate(t; phase=0) = amplitude .* sin.(2π .* frequency .* t .+ phase)
    function build(b, inputs, outputs, gnd, name)
        _dynamic_ports(inputs, outputs, 0, 1)
        Amber.add!(b, Amber.voltage_source(only(outputs), gnd; waveform=t -> evaluate(t));
            name=Symbol(name, :_waveform))
        return nothing
    end
    return AnalogBlock(:Oscillator, (; frequency, amplitude, ninputs=0, noutputs=1), evaluate; build)
end

"""
    CoupledOscillators(oscillators, couplings)

Advance a Kuramoto phase network one forward Euler step. `couplings[i,j]`
sets the influence of oscillator j on i in radians per second.
Call `block(; dt, state=zeros(n), drive=zeros(n))` with optional phase-rate
drive. The return value contains `output` (waveforms) and `state` (phases).
"""
function CoupledOscillators(oscillators, couplings)
    blocks = collect(oscillators)
    n = length(blocks)
    n > 0 && all(b -> b isa AnalogBlock && b.kind === :Oscillator, blocks) ||
        throw(ArgumentError("expected oscillator blocks"))
    K = float.(Matrix(couplings))
    size(K) == (n, n) || throw(DimensionMismatch("invalid coupling size"))
    all(isfinite, K) || throw(ArgumentError("couplings must be finite"))
    ω = [2π * b.params.frequency for b in blocks]
    amplitude = [b.params.amplitude for b in blocks]
    function evaluate(; dt, state=zeros(n), drive=zeros(n))
        dt = _dynamic_positive(dt, "time step")
        phase = _dynamic_vector(state)
        rate = _dynamic_vector(drive)
        length(phase) == length(rate) == n || throw(DimensionMismatch("invalid oscillator state or drive"))
        next = [mod2pi(phase[i] + dt * (ω[i] + rate[i] +
            sum(K[i,j] * sin(phase[j] - phase[i]) for j in 1:n))) for i in 1:n]
        return (; output=amplitude .* sin.(next), state=next)
    end
    evaluate(drive; kwargs...) = evaluate(; drive, kwargs...)
    return AnalogBlock(:CoupledOscillators, (; oscillators=blocks, couplings=K, ninputs=n, noutputs=n), evaluate)
end

"""
    PhaseDetector(; gain=1)

Return `gain*sin(a-b)` for two input phases in radians. Electrical assembly
interprets each input voltage as a phase in radians.
"""
function PhaseDetector(; gain=1)
    isfinite(gain) || throw(ArgumentError("gain must be finite"))
    evaluate(a, b) = gain * sin(a - b)
    evaluate(input) = evaluate(input...)
    function build(b, inputs, outputs, gnd, name)
        _dynamic_ports(inputs, outputs, 2, 1)
        controls = ((inputs[1], gnd), (inputs[2], gnd))
        voltage(v, _) = evaluate(v[1], v[2])
        function gradient(v, _)
            slope = gain * cos(v[1] - v[2])
            return (slope, -slope, zero(slope), zero(slope))
        end
        Amber.add!(b, Amber.behavioral_voltage_source(controls, only(outputs), gnd; voltage, gradient);
            name=Symbol(name, :_detector))
        return nothing
    end
    return AnalogBlock(:PhaseDetector, (; gain, ninputs=2, noutputs=1), evaluate; build)
end

_phase_order(phases) = abs(sum(cis, phases)) / length(phases)

"""
    SynchronizationLayer(oscillators; readout)

Advance a coupled oscillator block and read out its phases. By default the
readout is the magnitude of the mean unit phasor, ranging from zero to one.
"""
function SynchronizationLayer(oscillators; readout=_phase_order)
    function evaluate(args...; kwargs...)
        result = oscillators(args...; kwargs...)
        return (; output=readout(result.state), state=result.state)
    end
    return AnalogBlock(:SynchronizationLayer, (; oscillators, readout), evaluate)
end

function _reservoir(kind, network, activation, readout)
    function evaluate(args...; kwargs...)
        result = network(args...; kwargs...)
        if result isa NamedTuple && haskey(result, :output) && haskey(result, :state)
            return (; output=readout(activation.(result.output)), state=result.state)
        end
        return readout(activation.(result))
    end
    return AnalogBlock(kind, (; network, activation, readout), evaluate)
end

"""
    Reservoir(network; readout=identity)

Apply a readout to a driven network's output. When the network returns
`(; output, state)`, preserve its state for the next update.
"""
Reservoir(network; readout=identity) = _reservoir(:Reservoir, network, identity, readout)

"""Apply a readout to the relaxation features of an RC network."""
RCReservoir(network; readout=identity) = _reservoir(:RCReservoir, network, identity, readout)

"""Apply a readout to the mode responses of an RLC network."""
RLCReservoir(network; readout=identity) = _reservoir(:RLCReservoir, network, identity, readout)

"""Apply an elementwise activation to the network output before the readout."""
NonlinearReservoir(network; activation=tanh, readout=identity) =
    _reservoir(:NonlinearReservoir, network, activation, readout)

"""Apply a readout to the waveform features of a coupled oscillator network."""
OscillatorReservoir(oscillators; readout=identity) =
    _reservoir(:OscillatorReservoir, oscillators, identity, readout)
