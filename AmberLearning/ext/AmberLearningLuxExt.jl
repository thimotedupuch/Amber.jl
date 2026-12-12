module AmberLearningLuxExt

import AmberLearning: DenseCrossbar, LinearActivation, TanhActivation, conductance_parameters
import AmberLearning: realize, Sequential, Residual
import Lux
import LuxCore

_activation(::typeof(identity)) = LinearActivation()
_activation(::typeof(tanh)) = TanhActivation()
_activation(f) = throw(ArgumentError("unsupported Lux.Dense activation: $f"))

"""Map a Lux.Dense layer and its parameters to a crossbar and conductance pair."""
function DenseCrossbar(layer::Lux.Dense, ps::NamedTuple; transresistance = 1e3, floor = 0, path = :model)
    bias = hasproperty(ps, :bias)
    block = DenseCrossbar(layer.in_dims, layer.out_dims;
        activation = _activation(layer.activation), bias, transresistance, path)
    weights = bias ? hcat(ps.weight, ps.bias) : ps.weight
    return block, conductance_parameters(block, weights; floor)
end

realize(model::LuxCore.AbstractLuxLayer, ps::NamedTuple; kwargs...) =
    _realize(model, ps, "model"; kwargs...)

function _realize(layer::Lux.Dense, ps, path; kwargs...)
    layer.activation in (identity, tanh) ||
        throw(ArgumentError("$path: unsupported dense activation $(layer.activation)"))
    return DenseCrossbar(layer, ps; path = Symbol(path), kwargs...)
end

function _realize(chain::Lux.Chain, ps, path; kwargs...)
    keys(chain.layers) == keys(ps) || throw(ArgumentError("$path: mismatched layer parameters"))
    children = map(keys(chain.layers)) do key
        _realize(chain.layers[key], ps[key], "$path.$key"; kwargs...)
    end
    return Sequential(map(first, children)...), map(last, children)
end

function _realize(skip::Lux.SkipConnection, ps, path; kwargs...)
    skip.connection === (+) || throw(ArgumentError("$path: only additive skip connections are supported"))
    block, parameters = _realize(skip.layers, ps, "$path.layers"; kwargs...)
    return Residual(block), parameters
end

_realize(layer, ps, path; kwargs...) = throw(ArgumentError("$path: unsupported layer $(typeof(layer))"))

end
