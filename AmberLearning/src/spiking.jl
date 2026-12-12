const SPIKE_PERIOD = 20.0e-3

_order_pulse(delay) = Amber.Pulse(
    frequency = inv(SPIKE_PERIOD), duty_cycle = 0.16e-3 / SPIKE_PERIOD,
    rise = 3.0e-6, fall = 3.0e-6, delay = delay,
)

"""
    spike_order_circuit(; direct_conductance=40e-6, delayed_conductance=200e-6, threshold=0.19,
                        delay_a=BufferedRC(), delay_b=BufferedRC(), neuron_ab, neuron_ba)

Build a two-neuron analog detector for the order of two input spikes.
Pass independent `CoincidenceNeuron` blocks as `neuron_ab` and `neuron_ba`
to override the shared conductance defaults for either direction.
Each direction combines a direct path and a replaceable delay block.
The default delay is a buffered two-pole RC path.
Positive synaptic conductances are in siemens, the threshold is in volts.
A switched hold capacitor in each output generates the reset pulse.
"""
spike_order_circuit(; kwargs...) = _order_design(; kwargs...).design

function _order_design(;
        direct_conductance::Real = 40.0e-6, delayed_conductance::Real = 200.0e-6,
        threshold::Real = 0.19, delay_a = BufferedRC(), delay_b = BufferedRC(),
        neuron_ab::CoincidenceNeuron = CoincidenceNeuron(; direct_conductance, delayed_conductance),
        neuron_ba::CoincidenceNeuron = CoincidenceNeuron(; direct_conductance, delayed_conductance),
    )
    level = Float64(threshold)
    _positive(level) || throw(ArgumentError("threshold must be finite and positive"))
    for delay in (delay_a, delay_b)
        ports(delay) == ports(BufferedRC()) ||
            throw(ArgumentError("a delay must have input, ground and output ports"))
    end

    b = CircuitBuilder(:SpikeOrder)
    g = ground!(b, :gnd)
    a, bb = node!(b, :input_A), node!(b, :input_B)
    ref = node!(b, :threshold)
    supply = node!(b, :reset_supply)
    add!(b, voltage_source(a, g; waveform = _order_pulse(1.0e-3)); name = :StimulusA)
    add!(b, voltage_source(bb, g; waveform = _order_pulse(1.55e-3)); name = :StimulusB)
    add!(b, voltage_source(ref, g; dc = level); name = :Threshold)
    add!(b, voltage_source(supply, g; dc = 1.0); name = :ResetSupply)
    delayed_a = instantiate!(b, delay_a; name = :A, input = a, ground = g)
    delayed_b = instantiate!(b, delay_b; name = :B, input = bb, ground = g)
    refs = (; ground = g, threshold = ref, supply)
    ab = instantiate!(b, neuron_ab; name = :AB, direct = bb, delayed = delayed_a.output, refs...)
    ba = instantiate!(b, neuron_ba; name = :BA, direct = a, delayed = delayed_b.output, refs...)
    return (; design = finish(b), parameters = (AB = ab.parameters, BA = ba.parameters))
end

struct SpikeOrderDetector{C,P}
    circuit::C
    parameters::P
end

"""Compile once and retain the actual parameter paths returned by both neurons."""
function compile_spike_order(; kwargs...)
    (; design, parameters) = _order_design(; kwargs...)
    return SpikeOrderDetector(Amber.compile(design), parameters)
end

"""Map four positive conductances in siemens (AB then BA, direct then delayed) to Amber overrides."""
function spike_overrides(detector::SpikeOrderDetector, levels)
    length(levels) == 4 || throw(DimensionMismatch("expected four conductances"))
    all(_positive, levels) || throw(ArgumentError("invalid conductance"))
    (; AB, BA) = detector.parameters
    return Pair.((AB.direct, AB.delayed, BA.direct, BA.delayed), Tuple(levels))
end

function spike_order_trial(detector::SpikeOrderDetector, a::Real, b::Real; kwargs...)
    return spike_order_trial(detector.circuit, a, b; kwargs...)
end

function _spike_edges(trace, port)
    signal = Amber.voltage(trace, port)
    return [
        trace.axis[i - 1] + ((0.5 * Amber.V - signal[i - 1]) / (signal[i] - signal[i - 1])) *
            (trace.axis[i] - trace.axis[i - 1])
            for i in 2:length(signal) if signal[i - 1] < 0.5 * Amber.V <= signal[i]
    ]
end

"""
    spike_order_trial(circuit, t_a, t_b; max_step=2e-6, overrides=())

Set pulse arrival times in seconds and simulate the Amber circuit.
Pass additional device parameter pairs via `overrides` for one trial.
Return the trace, the rising output edges and a decision
(`:AB`, `:BA`, `:both` or `:none`). All thresholding and reset dynamics
are performed by circuit elements. The edge detector only reads their output.
"""
function spike_order_trial(circuit, t_a::Real, t_b::Real; max_step::Real = 2.0e-6, overrides = ())
    a, b = Float64.((t_a, t_b))
    stop = max(a, b) + 2.0e-3
    min(a, b) >= 0 && stop < SPIKE_PERIOD ||
        throw(ArgumentError("pulse times must be nonnegative and fit inside one stimulus period"))
    trace = Amber.transient(
        circuit, 0.0 => stop; max_step, method = :bdf1,
        integration = Amber.IntegrationOptions(reltol = 0.005, voltage_abstol = 1.0e-5),
        overrides = ("StimulusA.waveform" => _order_pulse(a), "StimulusB.waveform" => _order_pulse(b), overrides...),
    )
    spikes = (AB = _spike_edges(trace, :spike_AB), BA = _spike_edges(trace, :spike_BA))
    decision = isempty(spikes.AB) ? (isempty(spikes.BA) ? :none : :BA) :
        (isempty(spikes.BA) ? :AB : :both)
    return (; trace, spikes, decision)
end
