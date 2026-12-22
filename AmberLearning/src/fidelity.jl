"""
    realize(block, level; parameters=nothing, factory=nothing, drive=true)

Select a realization. Only dedicated CircuitLayer kernels support :mathematical,
`:behavioral` for the model object, or `:electrical` for an Amber design
assembled with `compose_electrical`.

A factory for `:device`, `:detailed` or `:fabrication` receives
`(block, physical_parameters)` and returns the desired model. These levels require
a circuit-specific factory. At the other levels a factory rebuilds the model before
selection. To change the captured parameters of an `AnalogBlock`, supply a factory.
`CircuitLayer` component overrides can be applied directly in SI units.
"""
function realize(block, level; parameters=nothing, factory=nothing, drive=true)
    level in (:mathematical, :behavioral, :electrical, :device, :detailed, :fabrication) ||
        throw(ArgumentError("unknown fidelity level $level"))
    values = isnothing(parameters) ? _fidelity_parameters(block) :
        map_parameters(block, block, parameters)
    if level in (:device, :detailed, :fabrication)
        isnothing(factory) && throw(ArgumentError("$level requires a realization factory"))
        return factory(block, values)
    end
    model = if isnothing(factory)
        _fidelity_rebuild(block, values)
    else
        factory(block, values)
    end
    level === :behavioral && return model
    if level === :mathematical
        return _mathematical_realization(model)
    end
    model isa Union{AnalogBlock,CircuitLayer} ||
        throw(ArgumentError("electrical realization requires a model with a circuit builder"))
    return compose_electrical(model; drive)
end

_fidelity_parameters(block::AnalogBlock) = block.params
_fidelity_parameters(block::CircuitLayer) = block.nominal
_fidelity_parameters(values::NamedTuple) = values

function _fidelity_rebuild(block::AnalogBlock, values)
    isequal(block.params, values) ||
        throw(ArgumentError("changing parameters of $(block.kind) requires a factory"))
    return block
end

function _fidelity_rebuild(block::CircuitLayer, values)
    isequal(block.nominal, values) && return block
    return CircuitLayer(block.simulate, values; inputs=block.inputs, outputs=block.outputs,
                        trainable=block.trainable)
end

_mathematical_realization(block::CircuitLayer) = x -> block.simulate(x, block.nominal)
_mathematical_realization(::AnalogBlock) = throw(ArgumentError("analog blocks require an Amber analysis"))

"""
    map_parameters(source, destination, parameters; mapping=(;))

Transfer physical values between blocks or named tuples of nominal values. Shared
names map directly by default and destination-only values keep their defaults.
In `mapping`, a destination key can name a different source field with the same
units. Mapping several destinations to one source field assigns the same value
object to each destination. Pass decoded SI component values for a `CircuitLayer`.
"""
function map_parameters(source, destination, parameters::NamedTuple; mapping::NamedTuple=(;))
    source_values = _fidelity_parameters(source)
    defaults = _fidelity_parameters(destination)
    all(key -> haskey(source_values, key), keys(parameters)) ||
        throw(ArgumentError("parameters include a field absent from the source"))
    all(key -> haskey(defaults, key), keys(mapping)) ||
        throw(ArgumentError("mapping includes an unknown destination field"))
    values = merge(source_values, parameters)
    return NamedTuple{keys(defaults)}(map(keys(defaults)) do key
        source_key = get(mapping, key, key)
        if haskey(mapping, key) && !haskey(values, source_key)
            throw(ArgumentError("mapping names an unknown source field $source_key"))
        end
        nominal = defaults[key]
        value = get(values, source_key, nominal)
        if nominal isa AbstractArray || value isa AbstractArray
            nominal isa AbstractArray && value isa AbstractArray && axes(nominal) == axes(value) ||
                throw(DimensionMismatch("parameter $key changed array shape"))
        end
        value
    end)
end

"""
    compare_realizations(models, stimuli; observables=identity, evaluate=(model, stimulus) -> model(stimulus))

Evaluate named models on every stimulus using the same readout. An observable can be
a function of the output, a symbol, or a tuple of symbols selecting named output fields.
Return `(; reference, observations, rmse)` with root-mean-square error for each model
against the first named model. Aggregate over all observed scalar entries.
Supply an evaluator to drive electrical designs and extract their readouts.
"""
function compare_realizations(models::NamedTuple, stimuli; observables=identity,
                              evaluate=(model, stimulus) -> model(stimulus))
    isempty(models) && throw(ArgumentError("expected at least one realization"))
    inputs = collect(stimuli)
    isempty(inputs) && throw(ArgumentError("expected at least one stimulus"))
    observations = map(models) do model
        map(stimulus -> _fidelity_observe(observables, evaluate(model, stimulus)), inputs)
    end
    reference = first(observations)
    rmse = map(observations) do outputs
        error, count = 0, 0
        for (expected, actual) in zip(reference, outputs)
            delta, entries = _fidelity_error(expected, actual)
            error += delta
            count += entries
        end
        count > 0 || throw(ArgumentError("expected at least one observed scalar value"))
        sqrt(error / count)
    end
    return (; reference=first(keys(models)), observations, rmse)
end

_fidelity_observe(readout, value) = readout(value)
_fidelity_observe(key::Symbol, value) = getproperty(value, key)
_fidelity_observe(keys::Tuple, value) = map(key -> getproperty(value, key), keys)

_fidelity_error(expected::Number, actual::Number) = (abs2(actual - expected), 1)
function _fidelity_error(expected::AbstractArray, actual::AbstractArray)
    axes(expected) == axes(actual) || throw(DimensionMismatch("observable array shape differs"))
    return sum(abs2, actual .- expected; init=0), length(expected)
end

function _fidelity_error(expected::Union{Tuple,NamedTuple}, actual::Union{Tuple,NamedTuple})
    keys(expected) == keys(actual) || throw(DimensionMismatch("observable fields differ"))
    error, count = 0, 0
    for (x, y) in zip(expected, actual)
        delta, entries = _fidelity_error(x, y)
        error += delta
        count += entries
    end
    return error, count
end

_fidelity_error(expected, actual) = throw(ArgumentError("expected matching numeric observables"))
