module AmberComponents

import Amber
import TOML

export ComponentSpec, ComponentModel, ComponentRequest, ComponentSelectionError
export component_specs, component_spec, select_model, component
export serialize_component, deserialize_component

"""One catalogued implementation and its supported selection attributes."""
struct ComponentModel
    id::Symbol
    technology::Symbol
    fidelity::Symbol
    capabilities::Tuple{Vararg{Symbol}}
    keyword::Union{Nothing, Symbol}
    constructor::Union{Nothing, Type}
end

"""Registry entry containing canonical pins in Amber constructor order."""
struct ComponentSpec
    kind::Symbol
    pins::Tuple{Vararg{Symbol}}
    default_model::Symbol
    models::Tuple{Vararg{ComponentModel}}
end

struct ComponentSelectionError <: Exception
    message::String
end
Base.showerror(io::IO, err::ComponentSelectionError) = print(io, err.message)

include("registry.jl")

"""Return the immutable tuple of registered component specifications."""
component_specs() = SPECS

function component_spec(kind::Symbol)
    return get(SPECS_BY_KIND, kind) do
        throw(ComponentSelectionError("unknown component kind :$kind"))
    end
end

function select_model(kind::Symbol; technology = nothing, model = nothing,
        fidelity = nothing, capabilities = ())
    spec = component_spec(kind)
    candidates = filter(spec.models) do entry
        (technology === nothing || technology === entry.technology) &&
            (model === nothing || model === entry.id ||
                (entry.constructor !== nothing && model isa entry.constructor)) &&
            (fidelity === nothing || fidelity === entry.fidelity) &&
            all(in(entry.capabilities), capabilities)
    end
    isempty(candidates) && throw(ComponentSelectionError(
        "no model for :$kind matches technology=$(repr(technology)), model=$(repr(model)), " *
        "fidelity=$(repr(fidelity)), capabilities=$(repr(capabilities))"))
    length(candidates) == 1 && return only(candidates)
    defaults = filter(entry -> entry.id === spec.default_model, candidates)
    length(defaults) == 1 && return only(defaults)
    choices = join(("$(entry.id)/$(entry.technology)" for entry in candidates), ", ")
    throw(ComponentSelectionError("ambiguous model for :$kind ($choices). Specify a model or technology."))
end

"""A component kind, named net bindings, constructor parameters and model requirements."""
struct ComponentRequest{P <: NamedTuple, K <: NamedTuple, M}
    kind::Symbol
    pins::P
    parameters::K
    technology::Union{Nothing, Symbol}
    model::M
    fidelity::Union{Nothing, Symbol}
    capabilities::Tuple{Vararg{Symbol}}
end

function ComponentRequest(kind::Symbol; pins::NamedTuple, parameters::NamedTuple = (;),
        technology = nothing, model = nothing, fidelity = nothing, capabilities = ())
    spec = component_spec(kind)
    missing = setdiff(spec.pins, keys(pins))
    extra = setdiff(keys(pins), spec.pins)
    isempty(missing) && isempty(extra) || throw(ArgumentError(
        "invalid pins for :$kind, missing $(repr(missing)), unexpected $(repr(extra))"))
    for keyword in (:model, :material, :dielectric)
        haskey(parameters, keyword) && throw(ArgumentError(
            "pass the Amber :$keyword object using the component model selector"))
    end
    required = Tuple(capabilities)
    select_model(kind; technology, model, fidelity, capabilities = required)
    ordered = NamedTuple{spec.pins}(map(pin -> pins[pin], spec.pins))
    return ComponentRequest(kind, ordered, parameters, technology, model, fidelity, required)
end

component(kind::Symbol; resolve_pin = identity, kwargs...) =
    component(ComponentRequest(kind; kwargs...); resolve_pin)

function component(request::ComponentRequest; resolve_pin = identity)
    (; kind, pins, parameters, technology, model, fidelity, capabilities) = request
    selected = select_model(kind; technology, model, fidelity, capabilities)
    if selected.constructor !== nothing && !(kind in (:power_nmos, :power_pmos) && selected.id === :level1 && (model === nothing || model isa Symbol))
        # Power MOSFET constructors supply family-specific Level 1 defaults.
        value = model === nothing || model isa Symbol ? selected.constructor() : model
        parameters = merge(parameters, NamedTuple{(selected.keyword,)}((value,)))
    end
    terminals = map(resolve_pin, values(pins))
    constructor = getproperty(Amber, kind)
    if kind in (:behavioral_current_source, :behavioral_voltage_source)
        haskey(parameters, :controls) || throw(ArgumentError(":$kind requires parameters.controls"))
        controls = parameters.controls
        rest = Base.structdiff(parameters, (; controls))
        return constructor(map(pair -> map(resolve_pin, pair), controls), terminals...; rest...)
    elseif kind in (:current_controlled_switch, :current_controlled_current_source, :current_controlled_voltage_source)
        haskey(parameters, :control) || throw(ArgumentError(":$kind requires parameters.control"))
        control = parameters.control
        rest = Base.structdiff(parameters, (; control))
        return constructor(control, terminals...; rest...)
    end
    return constructor(terminals...; parameters...)
end

include("serialization.jl")

end
