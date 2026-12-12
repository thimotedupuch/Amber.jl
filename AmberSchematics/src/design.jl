const VALUE_PARAMETERS = Dict(
    :resistor => (:value, "Ω"), :conductance => (:value, "S"),
    :capacitor => (:value, "F"), :inductor => (:value, "H"),
    :voltage_source => (:dc, "V"), :current_source => (:dc, "A"),
    :vccs => (:gm, "S"), :ccvs => (:transresistance, "Ω"),
    :vcvs => (:gain, ""), :cccs => (:gain, ""),
)
const SI_PREFIXES = ("f", "p", "n", "μ", "m", "", "k", "M", "G", "T")

function _si_label(value, unit)
    value isa Real && isfinite(value) || return nothing
    iszero(value) && return isempty(unit) ? "0" : "0 $unit"
    exponent = isempty(unit) ? 0 : clamp(floor(Int, log10(abs(value)) / 3), -5, 4)
    scaled = round(value / 10.0^(3exponent); sigdigits = 4)
    if !isempty(unit) && abs(scaled) >= 1000 && exponent < 4
        exponent += 1
        scaled /= 1000
    end
    number = abs(scaled) < 1e12 && isinteger(scaled) ? string(round(Int, scaled)) : string(scaled)
    return isempty(unit) ? number : "$number $(SI_PREFIXES[exponent + 6])$unit"
end

function _value_label(parameters, kind, values)
    haskey(VALUE_PARAMETERS, kind) || return nothing
    field, unit = VALUE_PARAMETERS[kind]
    if kind in (:voltage_source, :current_source)
        waveform = Amber._materialize_parameter(get(parameters, :waveform, nothing), values)
        if waveform isa Amber.Sine
            amplitude = _si_label(waveform.amplitude, unit)
            frequency = _si_label(waveform.frequency, "Hz")
            return isnothing(amplitude) || isnothing(frequency) ? nothing : "$amplitude · $frequency"
        end
        waveform === nothing || return nothing
    end
    value = Amber._materialize_parameter(get(parameters, field, nothing), values)
    value = Amber._component_parameter(kind, field, value)
    return _si_label(value, unit)
end

function _drawing_design(design, instance)
    nets = Dict(Int(net.id) => string(net.path) for net in Amber.nets(design; limit = typemax(Int)))
    ground = Int(design.root_ir.ground_net)
    records = instances(design; limit = typemax(Int))
    ports = NamedTuple{(:pin, :net, :ground), Tuple{String, String, Bool}}[]
    if instance === nothing
        return (; body = design.root_ir, names = design.names, nets, ground,
            mapping = collect(eachindex(design.root_ir.net_names)), ports,
            children = filter(item -> Int(design.root.records[Int(item.id)].parent) == 0, records),
            path = "", values = Amber._EmptyParameterValues())
    end

    found = findfirst(item -> string(item.path) == string(instance), records)
    isnothing(found) && throw(ArgumentError("unknown subcircuit instance `$instance`"))
    item = records[found]
    record = design.root.records[Int(item.id)]
    template = design.templates.templates[Int(record.template)]
    body = template.body
    offset = Int(record.connections.start) - 1
    count = length(template.ports)
    mapping = Int[design.root.connection_data[offset + i] for i in 1:count]
    next_net = length(nets)
    for i in count+1:length(body.net_names)
        segment = body.net_names[i]
        push!(mapping, next_net + i - count)
        nets[last(mapping)] = string(Amber.NetPath([
            item.path.segments; (Amber._name(template.names, segment.base), segment.index)]))
    end
    for (i, port) in enumerate(template.ports)
        net = mapping[i]
        push!(ports, (pin = Amber._name(template.names, port.name), net = nets[net], ground = net == ground))
    end
    children = filter(child -> design.root.records[Int(child.id)].parent == item.id, records)
    values = Amber._InstanceParameterValues(template.parameters, design.root.parameter_data,
        Int(record.parameters.start))
    return (; body, names = template.names, nets, ground, mapping, ports, children,
        path = string(item.path), values)
end
