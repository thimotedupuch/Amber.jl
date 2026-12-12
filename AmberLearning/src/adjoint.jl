using Amber: CircuitBuilder, node, node!, ground!, add!, finish, instance!, @subcircuit
using Amber: voltage_source, voltage_controlled_voltage_source, current_controlled_voltage_source
using Amber: conductance, capacitor, analog_multiplier, voltage_limiter, analog_switch, SmoothSwitch

"""
A generated Amber circuit plus its control interface, parameter paths, readout
schedule, and a digest binding the netlist to its readout metadata. Use [`audit`](@ref) to inspect its manifest.
"""
struct AdjointCircuit{C, L, P, Y, X}
    design::Amber.CircuitDesign
    controls::C
    layers::L
    parameter_layout::P
    output_nodes::Y
    cotangent_nodes::X
    phase_duration::Float64
    manifest_sha256::String
end

_nodes!(b, name, count) = [node!(b, Symbol(name, :_, i)) for i in 1:count]
_device_name(layer, name, indices...) = Symbol(:layer_, layer, :_, name, (Symbol(:_, i) for i in indices)...)

function _route!(b, g, a, dest, clock, model)
    return add!(b, analog_switch(a, dest, clock, g; model))
end

function _gain!(b, g, input, output; gain = 1.0)
    return add!(b, voltage_controlled_voltage_source(input, g, output, g; gain))
end

function _hold!(b, g, signal, held, clock, prefix)
    for (i, (input, output)) in enumerate(zip(signal, held))
        _stamp!(b, SampleHold(), input, output, clock, g, Symbol(prefix, :_, i))
    end
    return nothing
end

function _activation!(b, g, ::LinearActivation, signal, output, held, seed, delta)
    _gain!(b, g, signal, output)
    return _gain!(b, g, seed, delta)
end

function _activation!(b, g, ::TanhActivation, signal, output, held, seed, delta)
    add!(b, voltage_limiter(signal, g, output, g))
    slope = node!(b)
    add!(b, analog_multiplier(held, g, held, g, slope, g; gain = -1.0, offset = 1.0))
    return add!(b, analog_multiplier(slope, g, seed, g, delta, g))
end

function _crossbar!(b, g, block, p, layer, ports, clocks, reference)
    columns = _nodes!(b, _device_name(layer, :column), _columns(block))
    rows = _nodes!(b, _device_name(layer, :row), 2 * block.outputs)
    deltas = _nodes!(b, _device_name(layer, :delta), block.outputs)
    readouts = _nodes!(b, _device_name(layer, :tia_out), max(length(rows), length(columns)))

    # Reconfigure a bank of ideal transimpedance amplifiers. Each clamp
    # connects to a row during forward evaluation and to a column during reverse.
    for i in eachindex(readouts)
        sense = node!(b)
        raw = isfinite(clocks.limit) ? node!(b) : readouts[i]
        _stamp!(b, Transimpedance(block.transresistance), sense, raw, g,
            _device_name(layer, :zero_reference, i), _device_name(layer, :tia, i))
        if isfinite(clocks.limit)
            add!(b, voltage_limiter(raw, g, readouts[i], g; low = -clocks.limit, high = clocks.limit))
        end
        i <= length(rows) && _route!(b, g, rows[i], sense, clocks.forward, clocks.routing)
        i <= length(columns) && _route!(b, g, columns[i], sense, clocks.reverse, clocks.routing)
    end

    for j in eachindex(columns)
        drive = j <= block.inputs ? ports.inputs[j] : reference
        _route!(b, g, drive, columns[j], clocks.forward, clocks.routing)
        j <= block.inputs && _gain!(b, g, readouts[j], ports.input_cotangents[j])
    end

    for i in 1:block.outputs
        positive, negative = 2i - 1, 2i
        preactivation = node!(b)
        add!(b, voltage_controlled_voltage_source(readouts[positive], readouts[negative], preactivation, g))
        _activation!(
            b, g, block.activation, preactivation, ports.outputs[i],
            ports.held_outputs[i], ports.output_cotangents[i], deltas[i]
        )

        inverted = node!(b)
        _gain!(b, g, deltas[i], inverted; gain = -1.0)
        _route!(b, g, deltas[i], rows[positive], clocks.reverse, clocks.routing)
        _route!(b, g, inverted, rows[negative], clocks.reverse, clocks.routing)

        for j in eachindex(columns)
            add!(
                b, conductance(columns[j], rows[positive]; value = p.gplus[i, j]);
                name = _device_name(layer, :Gplus, i, j)
            )
            add!(
                b, conductance(columns[j], rows[negative]; value = p.gminus[i, j]);
                name = _device_name(layer, :Gminus, i, j)
            )

            held = j <= block.inputs ? ports.held_inputs[j] : reference
            grad_plus = node!(b, _device_name(layer, :gradient_plus, i, j))
            grad_minus = node!(b, _device_name(layer, :gradient_minus, i, j))
            add!(b, analog_multiplier(held, g, deltas[i], g, grad_plus, g; gain = block.transresistance))
            _gain!(b, g, grad_plus, grad_minus; gain = -1.0)
        end
    end
    return nothing
end

function _control!(b, controls, g, name, role; dc, waveform = nothing)
    net = node!(b, name)
    add!(b, voltage_source(net, g; dc, waveform); name)
    push!(controls, (; name, role))
    return net
end

function _validate_circuit_block(block::DenseCrossbar, p)
    block.activation isa Union{LinearActivation, TanhActivation} ||
        throw(ArgumentError("no circuit adjoint rule for $(typeof(block.activation))"))
    for g in (p.gplus, p.gminus)
        all(x -> x isa Real && isfinite(Float64(x)) && x >= 0, g) ||
            throw(ArgumentError("conductances must be finite and nonnegative"))
    end
    return nothing
end
_validate_circuit_block(block::Sequential, p) = foreach(_validate_circuit_block, block.blocks, p)
_validate_circuit_block(block::Residual, p) = _validate_circuit_block(block.block, p)
_has_bias(block::DenseCrossbar) = block.bias
_has_bias(block::Sequential) = any(_has_bias, block.blocks)
_has_bias(block::Residual) = _has_bias(block.block)

function _wire!(b, g, block::DenseCrossbar, p, ports, control, shapes)
    layer = length(shapes) + 1
    push!(shapes, (; rows = block.outputs, columns = _columns(block), path = block.path, bias = block.bias))
    _hold!(b, g, ports.outputs, ports.held_outputs, control.sample, _device_name(layer, :sample_output))
    _crossbar!(b, g, block, p, layer, ports, control, control.bias)
    return layer
end

_local_nodes!(b, count) = [node!(b) for _ in 1:count]

function _wire!(b, g, block::Sequential, p, ports, control, shapes)
    inputs, held_inputs = ports.inputs, ports.held_inputs
    input_cotangents = ports.input_cotangents
    return ntuple(length(block.blocks)) do i
        stage = block.blocks[i]
        last = i == length(block.blocks)
        outputs = last ? ports.outputs : _local_nodes!(b, _outputs(stage))
        held_outputs = last ? ports.held_outputs : _local_nodes!(b, _outputs(stage))
        output_cotangents = last ? ports.output_cotangents : _local_nodes!(b, _outputs(stage))
        stage_ports = (; inputs, held_inputs, input_cotangents, outputs, held_outputs, output_cotangents)
        layout = _wire!(b, g, stage, p[i], stage_ports, control, shapes)
        inputs, held_inputs, input_cotangents = outputs, held_outputs, output_cotangents
        return layout
    end
end

function _sum!(b, g, a, other, output)
    for (x, y, z) in zip(a, other, output)
        _stamp!(b, AnalogSum(), x, y, z, g)
    end
    return nothing
end

function _wire!(b, g, block::Residual, p, ports, control, shapes)
    width = _outputs(block)
    branch = merge(
        ports, (;
            outputs = _local_nodes!(b, width), held_outputs = _local_nodes!(b, width),
            input_cotangents = _local_nodes!(b, width),
        )
    )
    layout = _wire!(b, g, block.block, p, branch, control, shapes)
    _sum!(b, g, ports.inputs, branch.outputs, ports.outputs)
    _sum!(b, g, ports.held_inputs, branch.held_outputs, ports.held_outputs)
    _sum!(b, g, ports.output_cotangents, branch.input_cotangents, ports.input_cotangents)
    return layout
end

"""
    generate_adjoint(block, parameters, inputs; cotangent, phase_duration=1e-4)
    generate_adjoint(block, parameters, inputs; target, phase_duration=1e-4)

Generate one two-phase circuit for a single sample. External controls supply
the inputs and either an output cotangent or a target. With a target, a
controlled source computes the output error from the held output voltage.
Times, voltages and conductances are supplied as real numbers in SI units.
`switch_resistance` is the routing on-resistance in ohms (default 0.1).
A finite `amplifier_limit` in volts adds symmetric tanh saturation to each
TIA during both phases. The readout rule does not compensate for saturation.
"""
function generate_adjoint(
        block::LearningBlock, parameters, inputs::AbstractVector;
        cotangent = nothing, target = nothing, phase_duration::Real = 1.0e-4,
        switch_resistance::Real = 0.1, amplifier_limit::Real = Inf,
    )
    (cotangent === nothing) != (target === nothing) ||
        throw(ArgumentError("provide exactly one of cotangent or target"))
    reference_data = cotangent === nothing ? target : cotangent
    reference_data isa AbstractVector || throw(ArgumentError("cotangent or target must be a vector"))
    length(inputs) == _inputs(block) || throw(DimensionMismatch("incorrect number of inputs"))
    length(reference_data) == _outputs(block) || throw(DimensionMismatch("incorrect number of outputs"))
    all(x -> x isa Real && isfinite(Float64(x)), inputs) &&
        all(x -> x isa Real && isfinite(Float64(x)), reference_data) ||
        throw(ArgumentError("external data must be finite real voltages"))
    ron, limit = Float64(switch_resistance), Float64(amplifier_limit)
    0 < ron < 1e9 || throw(ArgumentError("switch resistance must be between 0 and 1 GΩ"))
    limit > 0 || throw(ArgumentError("amplifier limit must be positive"))
    routing = SmoothSwitch(; ron, roff = 1e9, transition = 0.02)
    phase = Float64(phase_duration)
    isfinite(4phase) && phase > 0 && phase / 100 > 0 ||
        throw(ArgumentError("phase duration must be finite and positive"))

    _check_shape(block, parameters)
    _validate_circuit_block(block, parameters)

    b = CircuitBuilder(:LearningAdjoint)
    g = ground!(b, :gnd)
    controls = NamedTuple{(:name, :role), Tuple{Symbol, Symbol}}[]
    ramp = phase / 10
    forward_clock = _control!(
        b, controls, g, :forward_clock, :phase; dc = 1.0,
        waveform = Amber.Step(low = 1.0, high = 0.0, at = 2phase, rise = ramp)
    )
    sample_clock = _control!(
        b, controls, g, :sample_clock, :sample; dc = 1.0,
        waveform = Amber.Step(low = 1.0, high = 0.0, at = phase, rise = ramp)
    )
    reverse_clock = _control!(
        b, controls, g, :reverse_clock, :phase; dc = 0.0,
        waveform = Amber.Step(low = 0.0, high = 1.0, at = 3phase, rise = ramp)
    )
    reference = _has_bias(block) ?
        _control!(b, controls, g, :bias_reference, :fixed_reference; dc = 1.0) : g
    control = (; forward = forward_clock, reverse = reverse_clock, sample = sample_clock, bias = reference, routing, limit)

    external_inputs = [
        _control!(b, controls, g, Symbol(:input_, i), :input; dc = Float64(x))
            for (i, x) in enumerate(inputs)
    ]
    held_inputs = _nodes!(b, :held_input, length(inputs))
    _hold!(b, g, external_inputs, held_inputs, sample_clock, :sample_input)

    external_role = cotangent === nothing ? :target : :output_cotangent
    external_seed = [
        _control!(b, controls, g, Symbol(external_role, :_, i), external_role; dc = Float64(x))
            for (i, x) in enumerate(reference_data)
    ]
    input_cotangents = _nodes!(b, :input_cotangent, length(inputs))
    loss_seed = target === nothing ? external_seed : _nodes!(b, :loss_cotangent, length(target))
    outputs = _nodes!(b, :output, length(reference_data))
    held_outputs = _nodes!(b, :held_output, length(reference_data))
    shapes = NamedTuple{(:rows, :columns, :path, :bias), Tuple{Int, Int, Symbol, Bool}}[]
    ports = (;
        inputs = external_inputs, held_inputs, input_cotangents, outputs,
        held_outputs, output_cotangents = loss_seed,
    )
    layout = _wire!(b, g, block, parameters, ports, control, shapes)

    if target !== nothing
        for i in eachindex(external_seed)
            add!(
                b, voltage_controlled_voltage_source(held_outputs[i], external_seed[i], loss_seed[i], g);
                name = Symbol(:error_, i)
            )
        end
    end

    design = finish(b)
    output_nodes = Tuple(Symbol(:output_, i) for i in eachindex(outputs))
    cotangent_nodes = Tuple(Symbol(:input_cotangent_, i) for i in eachindex(inputs))
    metadata = (Tuple(controls), Tuple(shapes), layout, output_nodes, cotangent_nodes, phase)
    netlist_digest = bytes2hex(sha256(Amber.serialize_circuit(design)))
    return AdjointCircuit(design, metadata..., _manifest_digest(netlist_digest, metadata))
end

# The metadata consists of immutable tuples, symbols and timing values.
function _manifest_digest(netlist_digest, metadata)
    return bytes2hex(sha256(repr((netlist_digest, metadata))))
end

function _conductance_names(layers)
    return map(Tuple(enumerate(layers))) do (l, shape)
        (
            gplus = [_device_name(l, :Gplus, i, j) for i in 1:shape.rows, j in 1:shape.columns],
            gminus = [_device_name(l, :Gminus, i, j) for i in 1:shape.rows, j in 1:shape.columns],
        )
    end
end

function _encoded_parameter(device, name)
    return only(entry["value"] for entry in device["parameters"]["entries"] if entry["key"] == name)
end

function _auditable_device(device)
    kind = device["kind"]
    if kind == "behavioral_voltage_source"
        law = _encoded_parameter(device, "voltage")
        gradient = _encoded_parameter(device, "gradient")
        law["type"] == "struct" && law["name"] == "CatalogLaw" || return false
        gradient["type"] == "struct" && gradient["name"] == "CatalogGradient" || return false
        law_kind = only(field["value"] for field in law["fields"] if field["key"] == "kind")
        return law_kind["type"] == "symbol" && law_kind["value"] in ("limiter", "multiplier")
    end
    return kind in ("voltage_source", "vcvs", "ccvs", "conductance", "capacitor", "switch")
end

"""
Check the generated netlist and readout metadata against their original manifest.
Return the declared external sources, clamp references and shared parameter paths.
"""
function audit(circuit::AdjointCircuit)
    digest = bytes2hex(sha256(Amber.serialize_circuit(circuit.design)))
    snapshot = Amber.circuit_snapshot(circuit.design)
    devices = snapshot["root_body"]["primitives"]
    sources = Dict(Symbol(p["name"]) => p for p in devices if p["kind"] == "voltage_source")
    parameters = _conductance_names(circuit.layers)
    internal = Tuple(
        _device_name(l, :zero_reference, i)
            for (l, shape) in enumerate(circuit.layers) for i in 1:max(2 * shape.rows, shape.columns)
    )
    expected = union(Set(c.name for c in circuit.controls), Set(internal))
    known_models = all(_auditable_device, devices) && all(snapshot["templates"]) do template
        all(p -> p["kind"] in ("capacitor", "switch", "vcvs"), template["body"]["primitives"])
    end
    zero_references = keys(sources) == expected && all(internal) do name
        device = sources[name]
        dc = _encoded_parameter(device, "dc")
        dc["type"] == "float" && iszero(dc["value"]) &&
            _encoded_parameter(device, "waveform")["type"] == "nothing"
    end
    declared_parameters = Set(Symbol(p["name"]) for p in devices if p["kind"] == "conductance")
    physical_parameters = Set(name for layer in parameters for bank in layer for name in bank)
    metadata = (
        circuit.controls, circuit.layers, circuit.parameter_layout,
        circuit.output_nodes, circuit.cotangent_nodes, circuit.phase_duration,
    )
    manifest_digest = _manifest_digest(digest, metadata)
    valid = manifest_digest == circuit.manifest_sha256 && known_models && zero_references &&
        declared_parameters == physical_parameters
    return (;
        valid, netlist_sha256 = digest, manifest_sha256 = manifest_digest, controls = circuit.controls,
        zero_references = internal, conductance_devices = parameters,
        layer_paths = map(layer -> layer.path, circuit.layers),
    )
end

_gradient_tree(index::Int, gradients) = gradients[index]
_gradient_tree(layout::Tuple, gradients) = map(index -> _gradient_tree(index, gradients), layout)

_measure(trace, node, i) = Amber.ustrip(Amber.V, Amber.voltage(trace, node)[i])

"""
Run the audited Amber transient and read the forward output, input cotangent,
and physical conductance gradients with the same tree structure as the parameters.
"""
function simulate_adjoint(circuit::AdjointCircuit; max_step::Real = circuit.phase_duration / 100)
    _positive(max_step) || throw(ArgumentError("max_step must be finite and positive"))
    receipt = audit(circuit)
    receipt.valid || throw(ArgumentError("generated circuit failed its netlist audit"))
    phase = circuit.phase_duration
    trace = Amber.transient(circuit.design, 0.0 => 4phase; adaptive = false, max_step)
    forward_readout = searchsortedlast(trace.axis, phase)
    output = [_measure(trace, node, forward_readout) for node in circuit.output_nodes]
    last_time = length(trace.axis)
    input_cotangent = [_measure(trace, node, last_time) for node in circuit.cotangent_nodes]
    layer_gradients = map(Tuple(enumerate(circuit.layers))) do (l, shape)
        (
            gplus = [
                _measure(trace, _device_name(l, :gradient_plus, i, j), last_time)
                    for i in 1:shape.rows, j in 1:shape.columns
            ],
            gminus = [
                _measure(trace, _device_name(l, :gradient_minus, i, j), last_time)
                    for i in 1:shape.rows, j in 1:shape.columns
            ],
        )
    end
    gradient = _gradient_tree(circuit.parameter_layout, layer_gradients)
    return (; output, input_cotangent, gradient, trace, receipt)
end
