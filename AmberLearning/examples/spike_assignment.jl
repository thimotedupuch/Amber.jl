using AmberLearning
using Random
import Amber

# Both output names are physical port identifiers. Neither implies a class.
function assignment_bank()
    b = Amber.CircuitBuilder(:OrderAssignment)
    ground = Amber.ground!(b, :gnd)
    threshold = Amber.node!(b, :threshold)
    supply = Amber.node!(b, :reset_supply)
    Amber.add!(b, Amber.voltage_source(threshold, ground; dc = 0.19))
    Amber.add!(b, Amber.voltage_source(supply, ground; dc = 1.0))
    inputs = map((:A, :B)) do name
        input = Amber.node!(b, Symbol(:input_, name))
        drive = Amber.voltage_source(input, ground; waveform = Amber.Pulse(delay = 0.2e-3))
        Amber.add!(b, drive; name = Symbol(:Stimulus, name))
        delayed = instantiate!(b, BufferedRC(); name, input, ground)
        return (; input, delayed = delayed.output)
    end
    sources = (inputs[1].input, inputs[2].input, inputs[1].delayed, inputs[2].delayed)
    paths = map((:AB, :BA)) do name
        membrane = Amber.node!(b, Symbol(:membrane_, name))
        instantiate!(b, LeakyIntegrator(); name, membrane, ground)
        instantiate!(b, ThresholdReset(); name, membrane, ground, threshold, supply)
        map(sources, (20e-6, 20e-6, 100e-6, 100e-6), (1, 2, 3, 4)) do left, value, i
            cell = instantiate!(b, ProgrammableSynapse(value);
                name = Symbol(name, :_cell_, i), left, right = membrane)
            cell.path
        end
    end
    return (; circuit = Amber.compile(Amber.finish(b)), paths)
end

function assignment_pair(bank, weights, onset, gap)
    overrides = Pair.((bank.paths[1]..., bank.paths[2]...), (weights[1]..., weights[2]...) .* 1e-6)
    return map(((onset, onset + gap), (onset + gap, onset))) do times
        sample = acquire(SpikeReadout()) do
            spike_order_trial(bank.circuit, times...; overrides, max_step = 4e-6)
        end
        sample.observation
    end
end

"""
Estimate two contrast directions with paired perturbations in µS. Each row
has a fixed total direct and delayed conductance. Select the endpoint of
each contrast using the observed change in the supervised peak margin.
"""
function learn_assignment(bank, labels)
    # Probe the direct contrast on the first output and delayed contrast
    # on the second. Both see the same inputs through ideal voltage buffers.
    plus = ((25., 15., 100., 100.), (20., 20., 120., 80.))
    minus = ((15., 25., 100., 100.), (20., 20., 80., 120.))
    a = assignment_pair(bank, plus, 0.2e-3, 0.5e-3)
    b = assignment_pair(bank, minus, 0.2e-3, 0.5e-3)
    function fit(output)
        contrasts = map((1, 2)) do probe
            sum((labels[i] === output ? 1 : -1) * (a[i].peaks[probe] - b[i].peaks[probe])
                for i in 1:2)
        end
        all(x -> isfinite(x) && abs(x) > 1e-6, contrasts) ||
            error("unresolved peak contrast")
        direct = contrasts[1] > 0 ? (39.9, 0.1) : (0.1, 39.9)
        delayed = contrasts[2] > 0 ? (199.9, 0.1) : (0.1, 199.9)
        return (direct..., delayed...)
    end
    return (; weights = (fit(:AB), fit(:BA)), probes = (a, b))
end

function run_spike_assignment(; seed = 42, swapped = rand(Xoshiro(seed), Bool))
    labels = swapped ? (:BA, :AB) : (:AB, :BA)
    bank = assignment_bank()
    fit = learn_assignment(bank, labels)
    held_out = assignment_pair(bank, fit.weights, 0.32e-3, 0.65e-3)
    accuracy = count(i -> held_out[i].decision === labels[i], 1:2) / 2
    return (; labels, fit..., held_out, accuracy)
end

if abspath(PROGRAM_FILE) == @__FILE__
    @show run_spike_assignment()
end
