function _checked_receipt(circuit)
    receipt = audit(circuit)
    receipt.valid || throw(ArgumentError("generated circuit failed its netlist audit"))
    return receipt
end

function _layer_index(paths, key)
    if key isa Integer
        checkbounds(Bool, 1:length(paths), key) || throw(BoundsError(paths, key))
        return Int(key)
    end
    matches = findall(==(Symbol(key)), paths)
    isempty(matches) && throw(KeyError(key))
    length(matches) == 1 || throw(ArgumentError("ambiguous layer path $key, use a layer index"))
    return only(matches)
end

"""Resolve a Lux path or one-based physical layer index to audited Amber devices and voltage nodes."""
function layer_info(circuit::AdjointCircuit, key)
    receipt = _checked_receipt(circuit)
    index = _layer_index(receipt.layer_paths, key)
    shape = circuit.layers[index]
    nodes(kind, count) = ntuple(i -> _device_name(index, kind, i), count)
    return (; index, shape..., devices = receipt.conductance_devices[index],
        column_nodes = nodes(:column, shape.columns), deltas = nodes(:delta, shape.rows),
        readouts = nodes(:tia_out, max(2shape.rows, shape.columns)))
end

"""Map a physical conductance name to its layer, differential bank and weight or bias coordinate."""
function device_origin(circuit::AdjointCircuit, name)
    receipt = _checked_receipt(circuit)
    for (index, devices) in enumerate(receipt.conductance_devices), bank in keys(devices)
        location = findfirst(==(Symbol(name)), devices[bank])
        isnothing(location) && continue
        row, column = Tuple(location)
        shape = circuit.layers[index]
        parameter = shape.bias && column == shape.columns ? :bias : :weight
        return (; index, shape.path, bank, row, column, parameter)
    end
    throw(KeyError(name))
end

"""Read forward inputs (including bias), preactivations and reverse deltas in volts from a matching transient."""
function observe_layer(circuit::AdjointCircuit, trial, key)
    trial.receipt.manifest_sha256 == circuit.manifest_sha256 ||
        throw(ArgumentError("trial belongs to another circuit"))
    info = layer_info(circuit, key)
    trace = trial.trace
    t = searchsortedlast(trace.axis, circuit.phase_duration)
    readout(i) = _measure(trace, info.readouts[i], t)
    return (; info.path, info.index,
        inputs = [_measure(trace, node, t) for node in info.column_nodes],
        preactivation = [readout(2i - 1) - readout(2i) for i in 1:info.rows],
        delta = [_measure(trace, node, length(trace.axis)) for node in info.deltas])
end

_find_leaf(index::Int, tree, wanted) = index == wanted ? tree : nothing
function _find_leaf(layout::Tuple, tree, wanted)
    tree isa Tuple && length(layout) == length(tree) ||
        throw(DimensionMismatch("parameter tree does not match the circuit"))
    for i in eachindex(layout)
        leaf = _find_leaf(layout[i], tree[i], wanted)
        isnothing(leaf) || return leaf
    end
    return nothing
end

"""
    layer_parameters(circuit, tree, key)

Select the conductance or gradient pair at a Lux path or physical index.
The returned arrays alias the supplied tree. Changing the tree does not
modify an already generated circuit.
"""
function layer_parameters(circuit::AdjointCircuit, tree, key)
    info = layer_info(circuit, key)
    leaf = _find_leaf(circuit.parameter_layout, tree, info.index)
    leaf isa NamedTuple && hasproperty(leaf, :gplus) && hasproperty(leaf, :gminus) &&
        size(leaf.gplus) == size(leaf.gminus) == (info.rows, info.columns) ||
        throw(DimensionMismatch("expected a differential pair matching $(info.path)"))
    return leaf
end
