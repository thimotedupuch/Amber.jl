function _dynamic_wrapper(kind, network; params=(;))
    network isa AnalogBlock || throw(ArgumentError("provide a wired AnalogBlock"))
    interface = ports(network)
    return AnalogBlock(kind, merge(params, (; network, interfaces=interface,
        ninputs=interface.input.channels, noutputs=interface.output.channels)); build=network.build)
end

"""
    EquilibriumLayer(network; readout=identity)

Wire an electrical network for DC analysis. For a different readout, compose
the network with an electrical readout block before wrapping it.
"""
function EquilibriumLayer(network; readout=identity)
    readout === identity || throw(ArgumentError("compose an electrical readout block with the network"))
    return _dynamic_wrapper(:EquilibriumLayer, network)
end

"""
    HopfieldLayer(weights; activation=tanh, derivative)

Build a recurrent network of leaky capacitive neurons with voltage inputs that
supply additive bias. Each neuron receives the sum of its weighted neighbors
through transconductances. A local current law applies `activation` to the sum.
"""
function HopfieldLayer(weights; activation=tanh, derivative=x -> _local_slope(activation, x))
    W = float.(Matrix(weights))
    n = size(W, 1)
    n > 0 && LinearAlgebra.issymmetric(W) && all(isfinite, W) ||
        throw(ArgumentError("expected finite symmetric weights"))
    function build(b, inputs, outputs, gnd, name)
        _dynamic_ports(inputs, outputs, n, n)
        for i in 1:n
            sum_node = Amber.node!(b, Symbol(name, :_sum_, i))
            Amber.add!(b, Amber.resistor(sum_node, gnd; value=1); name=Symbol(name, :_load_, i))
            Amber.add!(b, Amber.transconductance(inputs[i], gnd, gnd, sum_node; gm=1);
                name=Symbol(name, :_bias_, i))
            for j in 1:n
                iszero(W[i,j]) && continue
                Amber.add!(b, Amber.transconductance(outputs[j], gnd, gnd, sum_node; gm=W[i,j]);
                    name=Symbol(name, :_weight_, i, :_, j))
            end
            Amber.add!(b, Amber.resistor(outputs[i], gnd; value=1); name=Symbol(name, :_leak_, i))
            Amber.add!(b, Amber.capacitor(outputs[i], gnd; value=1); name=Symbol(name, :_C_, i))
            current(v, _) = activation(v[1])
            gradient(v, _) = (derivative(v[1]), 0.0, 0.0, 0.0)
            Amber.add!(b, Amber.behavioral_current_source(((sum_node, gnd),), gnd,
                outputs[i]; current, gradient); name=Symbol(name, :_activation_, i))
        end
        return nothing
    end
    return AnalogBlock(:HopfieldLayer, (; weights=W, activation, ninputs=n, noutputs=n); build)
end

"""
    EnergyBasedLayer(network; energy)

Wire an electrical network whose equilibrium is associated with `energy`.
Keep the energy expression as analysis metadata.
"""
EnergyBasedLayer(network; energy) = _dynamic_wrapper(:EnergyBasedLayer, network; params=(; energy))

"""
    AssociativeMemory(patterns; dynamics=nothing)

Wire a Hopfield network with Hebbian weights from bipolar pattern columns.
A custom `dynamics(weights)` must return an electrical block.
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
    network = isnothing(dynamics) ? HopfieldLayer(W; activation=x -> tanh(4x)) : dynamics(W)
    return _dynamic_wrapper(:AssociativeMemory, network; params=(; patterns=P, weights=W, dynamics))
end
