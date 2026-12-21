# Use Amber's parameter codec for units, waveforms and supported model objects.
const COMPONENT_SCHEMA = "amber-component"

"""Serialize a portable request as versioned TOML."""
function serialize_component(request::ComponentRequest)
    (; kind, pins, parameters, technology, model, fidelity, capabilities) = request
    fields = (; kind, pins, parameters, technology, model, fidelity, capabilities)
    data = Dict("schema" => COMPONENT_SCHEMA, "version" => 1,
        "request" => Amber._encode_value(fields))
    return sprint(io -> TOML.print(io, data; sorted = true))
end

"""Read a portable request and validate its pins and model selection."""
function deserialize_component(text::AbstractString)
    data = TOML.parse(text)
    get(data, "schema", nothing) == COMPONENT_SCHEMA ||
        throw(ArgumentError("expected an Amber component document"))
    get(data, "version", nothing) === 1 ||
        throw(ArgumentError("unsupported Amber component schema version"))
    fields = Amber._decode_value(data["request"], nothing, nothing)
    kind = fields.kind
    options = Base.structdiff(fields, (; kind))
    return ComponentRequest(kind; options...)
end
