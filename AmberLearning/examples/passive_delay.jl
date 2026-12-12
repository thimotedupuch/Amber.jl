using AmberLearning
import Amber

# A user-defined delay with no isolating buffer. The synapse loads this RC node.
struct PassiveDelay end

AmberLearning.ports(::PassiveDelay) = (inputs = (:input,), references = (:ground,), outputs = (:output,))

function AmberLearning.instantiate!(b::Amber.CircuitBuilder, ::PassiveDelay; name::Symbol, input, ground)
    output = Amber.node!(b, Symbol(name, :_passive))
    Amber.observe!(b, Amber.voltage(output); name)
    Amber.add!(b, Amber.resistor(input, output; value = 100e3); name = Symbol(name, :_R))
    Amber.add!(b, Amber.capacitor(output, ground; value = 5e-9); name = Symbol(name, :_C))
    return (; output)
end

if abspath(PROGRAM_FILE) == @__FILE__
    for delay_a in (BufferedRC(), PassiveDelay())
        circuit = Amber.compile(spike_order_circuit(; delay_a))
        trial = spike_order_trial(circuit, 1e-3, 1.55e-3)
        println(typeof(delay_a), " → ", trial.decision,
            ", peak AB membrane voltage = ", maximum(Amber.voltage(trial.trace, :membrane_AB)))
    end
end
