"""
    EquilibriumLayer(network; readout=identity)

Measure the DC operating point of an Amber network. A callable network may
produce an Amber circuit from its inputs or directly return an equilibrium
value. Dynamic stability requires a separate check.
"""
function EquilibriumLayer(network; readout=identity)
    function evaluate(args...; kwargs...)
        result = if network isa Union{Amber.AbstractCircuitDefinition, Amber.AbstractCompiledCircuit}
            isempty(args) || throw(ArgumentError("pass input sources through a circuit factory"))
            Amber.operating_point(network; kwargs...)
        else
            generated = network(args...; kwargs...)
            if generated isa Union{Amber.AbstractCircuitDefinition, Amber.AbstractCompiledCircuit}
                Amber.operating_point(generated)
            else
                generated
            end
        end
        return readout(result)
    end
    return AnalogBlock(:EquilibriumLayer, (; network, readout), evaluate)
end

"""
    HopfieldLayer(weights; activation=tanh)

Require symmetric recurrent weights. Call with an initial vector and optional
`bias`, `steps`, and `tolerance` keywords. Update neurons sequentially and
stop when a complete sweep changes the state by at most the tolerance.
"""
function HopfieldLayer(weights; activation=tanh)
    W = float.(Matrix(weights))
    n = size(W, 1)
    n > 0 && LinearAlgebra.issymmetric(W) && all(isfinite, W) ||
        throw(ArgumentError("expected finite symmetric weights"))
    function evaluate(input; bias=zeros(n), steps=100, tolerance=1e-8)
        x = float.(_dynamic_vector(input))
        length(x) == n && length(bias) == n || throw(DimensionMismatch("invalid input or bias"))
        steps isa Integer && steps >= 0 && isfinite(tolerance) && tolerance >= 0 ||
            throw(ArgumentError("invalid iteration controls"))
        for _ in 1:steps
            change = 0.0
            for i in 1:n
                next = activation(LinearAlgebra.dot(view(W, i, :), x) + bias[i])
                change = max(change, abs(next - x[i]))
                x[i] = next
            end
            change <= tolerance && break
        end
        return x
    end
    return AnalogBlock(:HopfieldLayer, (; weights=W, activation, ninputs=n, noutputs=n), evaluate)
end

"""
    EnergyBasedLayer(network; energy)

Run a callable equilibrium network and return its measured equilibrium and
`energy(equilibrium)` in a named tuple.
"""
function EnergyBasedLayer(network; energy)
    function evaluate(args...; kwargs...)
        equilibrium = network(args...; kwargs...)
        return (; equilibrium, energy=energy(equilibrium))
    end
    return AnalogBlock(:EnergyBasedLayer, (; network, energy), evaluate)
end

"""
    AssociativeMemory(patterns; dynamics=nothing)

Learn symmetric Hebbian weights from a matrix of bipolar patterns (one
pattern per column). By default use sequential bipolar threshold updates.
A custom `dynamics(weights)` may return the retrieval callable.
"""
function AssociativeMemory(patterns; dynamics=nothing)
    P = float.(Matrix(patterns))
    n = size(P, 1)
    !isempty(P) && all(x -> x in (-1, 1), P) ||
        throw(ArgumentError("expected a nonempty matrix of bipolar patterns"))
    W = P * P' / n
    for i in 1:n
        W[i, i] = 0
    end
    model = isnothing(dynamics) ? HopfieldLayer(W; activation=x -> x >= 0 ? 1 : -1) : dynamics(W)
    evaluate(args...; kwargs...) = model(args...; kwargs...)
    return AnalogBlock(:AssociativeMemory, (; patterns=P, weights=W, dynamics, ninputs=n, noutputs=n), evaluate)
end
