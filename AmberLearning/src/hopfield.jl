"""
A continuous Hopfield circuit with clamped differential input rails and two
or more reciprocally coupled populations of capacitor/diode neurons. Crosspoints model
the nondestructive read state of programmable two-terminal memristors.
"""
struct HopfieldCrossbar{C, P}
    compiled::C
    ports::P
    input_count::Int
    output_nodes::Vector{Symbol}
    state_nodes::Vector{Symbol}
    cell_nodes::Vector{Tuple{Int, Int}}
    cell_names::Vector{Symbol}
    probes::Vector{Int}
    beta::Float64
    reference_conductance::Float64
    conductance_range::Tuple{Float64, Float64}
    levels::Int
    conductances::Vector{Float64}
end

const HOPFIELD_BIAS = 0.3
const HOPFIELD_SWITCH = SmoothSwitch(ron = 1.0, roff = 1.0e12, transition = 0.02)

function _hopfield_array!(b, nodes, endpoints, names, name, left, right, initial)
    block = ReciprocalArray(fill(initial, length(left), length(right)))
    array = instantiate!(b, block; name, left = nodes[left], right = nodes[right])
    # Keep the original row-major cell order for saved programming vectors.
    for i in eachindex(left), j in eachindex(right)
        push!(endpoints, (left[i], right[j]))
        push!(names, array.names[i, j])
    end
end

function _hopfield_probe!(b, g, a, other, sample, cell; centered)
    difference = node!(b)
    square = node!(b, Symbol(:cell_square_, cell))
    held = node!(b)
    readout = node!(b, Symbol(:local_update_, cell))
    add!(b, voltage_controlled_voltage_source(a, other, difference, g))
    add!(b, analog_multiplier(difference, g, difference, g, square, g))
    _hold!(b, g, (square,), (held,), sample, Symbol(:local_memory_, cell))
    positive, negative = centered ? (held, square) : (square, held)
    add!(b, voltage_controlled_voltage_source(positive, negative, readout, g))
    return readout
end

"""
    HopfieldCrossbar(inputs, hidden, outputs; beta=0.1, reference_conductance=100e-6,
                     conductance_range=(1e-6, 500e-6), levels=4096, probes=Int[], centered=false, accumulate=false)

Build and compile a reciprocal circuit. Each external feature and the fixed
bias use two opposite-polarity columns. A second crossbar connects the hidden
and output nodes in both directions. With an integer hidden width, inputs
also drive the outputs directly, preserving the original Iris topology.
With a tuple of hidden widths, rails drive only the first hidden layer
and crossbars connect adjacent populations reciprocally. The positive nudge is a switched load of
conductance `beta * reference_conductance` to each target DAC. Optional cell
indices enable analog sample-and-hold probes for local EqProp signals.
With `centered=true`, a signed transconductance stage applies symmetric
nudges, and the probes store the positively nudged crosspoint squares.
With `accumulate=true`, local capacitors integrate over the final quarter
of the last phase. Their values determine the gradient in `equilibrium_trace`.
"""
function HopfieldCrossbar(
        inputs::Int, hidden::Union{Int, Tuple{Vararg{Int}}}, outputs::Int;
        beta = 0.1, reference_conductance = 100.0e-6,
        conductance_range = (1.0e-6, 500.0e-6), levels::Int = 4096,
        probes = Int[], centered::Bool = false, accumulate::Bool = false,
    )
    layered = hidden isa Tuple
    widths = layered ? hidden : (hidden,)
    !isempty(widths) && all(>(0), (inputs, widths..., outputs)) ||
        throw(ArgumentError("population sizes must be positive"))
    nhidden = sum(widths)
    lo, hi = Float64.(conductance_range)
    isfinite(hi) && 0 < lo < hi || throw(ArgumentError("expected finite positive conductance bounds in increasing order"))
    gref, beta = Float64(reference_conductance), Float64(beta)
    port = NudgePort(; beta, reference_conductance = gref, centered)
    levels >= 2 || throw(ArgumentError("at least two memristor levels are required"))

    b = CircuitBuilder(:HopfieldCrossbar)
    g = ground!(b, :gnd)
    feature_nodes = [Symbol(:input_, i) for i in 1:(2 * (inputs + 1))]
    inputs_nets = [node!(b, name) for name in feature_nodes]
    for (i, (name, node)) in enumerate(zip(feature_nodes, inputs_nets))
        value = i == length(feature_nodes) - 1 ? HOPFIELD_BIAS : i == length(feature_nodes) ? -HOPFIELD_BIAS : 0.0
        add!(b, voltage_source(node, g; dc = value); name)
    end

    neurons = vcat([Symbol(:hidden_, i) for i in 1:nhidden], [Symbol(:output_, i) for i in 1:outputs])
    neuron_nets = [node!(b, name) for name in neurons]
    junction = Amber.JunctionDiode(saturation_current = 1.0e-8)
    for node in neuron_nets
        add!(b, capacitor(node, g; value = 20.0e-9))
        add!(b, conductance(node, g; value = gref))
        add!(b, Amber.diode(node, g; model = junction))
        add!(b, Amber.diode(g, node; model = junction))
    end

    nodes = vcat(inputs_nets, neuron_nets)
    nrails = length(inputs_nets)
    endpoints = Tuple{Int, Int}[]
    names = Symbol[]
    initial = clamp(0.5gref, lo, hi)
    driven = layered ? first(widths) : length(neuron_nets)
    _hopfield_array!(b, nodes, endpoints, names, :M_input, 1:nrails, nrails .+ (1:driven), initial)
    offset = nrails
    for (layer, (left, right)) in enumerate(zip(widths, (Base.tail(widths)..., outputs)))
        prefix = layered ? Symbol(:M_layer_, layer) : :M_recurrent
        _hopfield_array!(b, nodes, endpoints, names, prefix, offset .+ (1:left),
            (offset + left) .+ (1:right), initial)
        offset += left
    end

    selected = unique(Int.(probes))
    all(i -> 1 <= i <= length(names), selected) || throw(ArgumentError("invalid cell probe index"))
    accumulate && isempty(selected) && throw(ArgumentError("accumulation requires cell probes"))
    if accumulate
        gate = node!(b, :integrate_clock)
        add!(b, voltage_source(gate, g; waveform = Amber.Step(high = 0.0)); name = :IntegrateClock)
        # Integrate the same gate on a reference capacitor. Its voltage
        # calibrates the actual integration window on the solver time grid.
        node_ref = node!(b, :integral_reference)
        add!(b, Amber.transconductance(gate, g, g, node_ref; gm = 10e-6))
        add!(b, capacitor(node_ref, g; value = 10e-9))
        add!(b, conductance(node_ref, g; value = 1e-12))
    end
    nudge = node!(b, :nudge_clock)
    nudge_waveform = if isempty(selected)
        nothing
    elseif centered
        Amber.Pulse(high = 0.0, low = 0.0)
    else
        Amber.Step(low = 0.0, high = 0.0)
    end
    add!(b, voltage_source(nudge, g; waveform = nudge_waveform); name = :NudgeClock)
    control = if centered
        negative_nudge = node!(b, :negative_nudge_clock)
        signed = node!(b, :signed_nudge)
        waveform = isempty(selected) ? nothing : Amber.Step(high = 0.0)
        add!(b, voltage_source(negative_nudge, g; waveform); name = :NegativeNudgeClock)
        add!(b, voltage_controlled_voltage_source(nudge, negative_nudge, signed, g))
        signed
    else
        nudge
    end
    target_names = [Symbol(:target_, i) for i in 1:outputs]
    for (i, name) in enumerate(target_names)
        target = node!(b, name)
        output = neuron_nets[nhidden + i]
        add!(b, voltage_source(target, g); name)
        instantiate!(b, port; name = Symbol(:nudge_, i), output, target, clock = control, ground = g)
    end

    if !isempty(selected)
        sample = node!(b, :sample_clock)
        sample_waveform = Amber.Step(low = 1.0, high = 1.0)
        add!(b, voltage_source(sample, g; dc = 1.0, waveform = sample_waveform); name = :SampleClock)
        for k in selected
            i, j = endpoints[k]
            signal = _hopfield_probe!(b, g, nodes[i], nodes[j], sample, k; centered)
            if accumulate
                instantiate!(b, LocalAccumulator(); name = Symbol(:integral_, k),
                    input = signal, clock = gate, ground = g)
            end
        end
    end

    compiled = Amber.compile(finish(b))
    handle(name, field) = Amber.parameter_handle(compiled, string(name, '.', field))
    ports = (;
        feature = map(name -> handle(name, :dc), feature_nodes[1:(2inputs)]),
        target = map(name -> handle(name, :dc), target_names),
        nudge = handle(:NudgeClock, :dc), accumulate,
        negative_nudge = centered ? handle(:NegativeNudgeClock, :dc) : nothing,
        cells = map(name -> handle(name, :value), names),
    )
    network = HopfieldCrossbar(
        compiled, ports, inputs, neurons[(nhidden + 1):end],
        vcat(feature_nodes, neurons), endpoints, names, selected, beta, gref, (lo, hi), levels, fill(initial, length(names))
    )
    return program_memristors(network, fill(initial, length(names)))
end

"""
    program_memristors(network, conductances)

Apply ideal write/verify to the same compiled cells and return the circuit
with the programmed conductance levels in siemens.
"""
function program_memristors(network::HopfieldCrossbar, conductances::AbstractVector)
    length(conductances) == length(network.cell_names) || throw(DimensionMismatch("one conductance per cell is required"))
    all(isfinite, conductances) || throw(ArgumentError("programming requests must be finite"))
    lo, hi = network.conductance_range
    lsb = (hi - lo) / (network.levels - 1)
    levels = round.((clamp.(conductances, lo, hi) .- lo) ./ lsb)
    values = clamp.(lo .+ lsb .* levels, lo, hi)
    cc = Amber.with_parameters(network.compiled, network.ports.cells .=> values)
    return HopfieldCrossbar(
        cc, network.ports, network.input_count, network.output_nodes, network.state_nodes,
        network.cell_nodes, network.cell_names, network.probes, network.beta, network.reference_conductance,
        network.conductance_range, network.levels, Float64.(values),
    )
end

function _hopfield_inputs(network, inputs)
    length(inputs) == network.input_count || throw(DimensionMismatch("one voltage per input feature is required"))
    all(isfinite, inputs) || throw(ArgumentError("input voltages must be finite"))
    rails = [iseven(i) ? -Float64(inputs[cld(i, 2)]) : Float64(inputs[cld(i, 2)]) for i in 1:(2 * length(inputs))]
    return Amber.with_parameters(network.compiled, network.ports.feature .=> rails)
end

function _hopfield_targets(network, cc, target)
    length(target) == length(network.output_nodes) || throw(DimensionMismatch("one target per output is required"))
    all(isfinite, target) || throw(ArgumentError("target voltages must be finite"))
    return Amber.with_parameters(cc, network.ports.target .=> Float64.(target))
end

function _hopfield_dc(cc, workspace)
    op = Amber.operating_point(cc; workspace)
    op.stats[:converged] || error("Hopfield circuit failed to reach equilibrium")
    return op
end

"""Read the free equilibrium output voltages from an Amber DC solve."""
function hopfield_predict(
        network::HopfieldCrossbar, inputs::AbstractVector;
        workspace = Amber.SimulationWorkspace(network.compiled)
    )
    op = _hopfield_dc(_hopfield_inputs(network, inputs), workspace)
    return [_measure(op, port, 1) for port in network.output_nodes]
end

_cell_drops(network, voltages) = [voltages[i] - voltages[j] for (i, j) in network.cell_nodes]

"""
    equilibrium_step(network, inputs, target; workspace)

Measure the free and nudged Amber operating points at unchanged cell settings.
For a centered circuit also measure the negatively nudged operating point.
Return the output voltages and per-cell EqProp gradient in coordinates
`conductance / reference_conductance`. Each gradient uses only the squared
terminal-voltage changes of that cell.
"""
function equilibrium_step(
        network::HopfieldCrossbar, inputs::AbstractVector, target::AbstractVector;
        workspace = Amber.SimulationWorkspace(network.compiled)
    )
    cc = _hopfield_targets(network, _hopfield_inputs(network, inputs), target)
    free = _hopfield_dc(cc, workspace)
    nudged = _hopfield_dc(Amber.with_parameters(cc, network.ports.nudge => 1.0), workspace)
    free_drop = _cell_drops(network, [_measure(free, net, 1) for net in network.state_nodes])
    nudged_drop = _cell_drops(network, [_measure(nudged, net, 1) for net in network.state_nodes])
    output = [_measure(free, net, 1) for net in network.output_nodes]
    nudged_output = [_measure(nudged, net, 1) for net in network.output_nodes]
    if network.ports.negative_nudge !== nothing
        negative = _hopfield_dc(Amber.with_parameters(cc, network.ports.negative_nudge => 1.0), workspace)
        negative_drop = _cell_drops(network, [_measure(negative, net, 1) for net in network.state_nodes])
        negative_output = [_measure(negative, port, 1) for port in network.output_nodes]
        gradient = (nudged_drop .^ 2 .- negative_drop .^ 2) ./ (4network.beta)
        return (; output, nudged_output, negative_output, free_drop, nudged_drop, negative_drop, gradient)
    end
    gradient = (nudged_drop .^ 2 .- free_drop .^ 2) ./ (2network.beta)
    return (; output, nudged_output, free_drop, nudged_drop, gradient)
end

"""
Simulate the clocked phases on the same circuit. For centered nudging the
positive and negative pulses are separated by a return to the free state.
The optional Amber `initial` state can expose the initial relaxation.
Return the transient, free
output voltages, and the selected cells' analog square/hold/subtract signals
and their calibrated gradients.
"""
function equilibrium_trace(
        network::HopfieldCrossbar, inputs::AbstractVector, target::AbstractVector;
        phase_duration::Real = 5.0e-3, steps_per_phase::Int = 100, initial = nothing
    )
    isempty(network.probes) && throw(ArgumentError("enable at least one analog cell probe"))
    steps_per_phase >= 4 || throw(ArgumentError("at least four steps per phase are required"))
    phase = Float64(phase_duration)
    isfinite(5phase) && phase / 100 > 0 || throw(ArgumentError("invalid phase duration"))
    cc = _hopfield_targets(network, _hopfield_inputs(network, inputs), target)
    centered = network.ports.negative_nudge !== nothing
    rise = phase / 100
    stop, free_time, scale, overrides = if centered
        sample = Amber.Step(low = 1.0, high = 0.0, at = 2phase - 2rise, rise = rise)
        positive = Amber.Pulse(
            low = 0.0, high = 1.0, frequency = inv(5phase),
            delay = phase, duty_cycle = 0.2, rise = rise, fall = rise
        )
        negative = Amber.Step(low = 0.0, high = 1.0, at = 3phase, rise = rise)
        (
            4phase, phase, 4network.beta, (
                "SampleClock.waveform" => sample,
                "NudgeClock.waveform" => positive, "NegativeNudgeClock.waveform" => negative,
            ),
        )
    else
        sample = Amber.Step(low = 1.0, high = 0.0, at = phase / 2, rise = rise)
        nudge = Amber.Step(low = 0.0, high = 1.0, at = phase, rise = rise)
        (2phase, phase / 2, 2network.beta, ("SampleClock.waveform" => sample, "NudgeClock.waveform" => nudge))
    end
    if network.ports.accumulate
        window = Amber.Step(low = 0.0, high = 1.0, at = stop - phase / 4, rise = rise)
        overrides = (overrides..., "IntegrateClock.waveform" => window)
    end
    trace = Amber.transient(
        cc, 0.0 => stop; adaptive = false, max_step = phase / steps_per_phase, initial, overrides
    )
    signals = [_measure(trace, Symbol(:local_update_, k), length(trace.axis)) for k in network.probes]
    forward_index = searchsortedlast(trace.axis, free_time)
    output = [_measure(trace, port, forward_index) for port in network.output_nodes]
    result = (; trace, output, cells = copy(network.probes), signals, gradient = signals ./ scale)
    network.ports.accumulate || return result
    reference = _measure(trace, :integral_reference, length(trace.axis))
    _positive(reference) || error("empty accumulation window")
    stored = [_measure(trace, Symbol(:integral_, k, :_out), length(trace.axis)) for k in network.probes]
    return (; result..., stored, reference, gradient = stored ./ (reference * scale))
end
