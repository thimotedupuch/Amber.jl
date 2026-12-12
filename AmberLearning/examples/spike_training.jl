using AmberLearning
using Random
import Amber

# Four ideal programmable cells in µS, direct then delayed for each output.
const MANUAL_SPIKE = (40., 200., 40., 200.)
const INITIAL_SPIKE = (55., 170., 30., 230.)

function spike_pair(onset, gap)
    gap > 0.1e-3 || throw(ArgumentError("gaps ≤ 100 µs are ambiguous"))
    onset >= 0 && onset + gap + 0.17e-3 < 2e-3 ||
        throw(ArgumentError("both pulses must fit in the peak window"))
    late = onset + gap
    return ((a = onset, b = late, label = :AB), (a = late, b = onset, label = :BA))
end

function spike_measure(circuit, weights, sample)
    overrides = spike_overrides(circuit, weights .* 1e-6)
    # Every transient starts afresh. Model two peak detectors over [0, 2 ms].
    result = acquire(SpikeReadout()) do
        spike_order_trial(circuit, sample.a, sample.b; overrides, max_step = 4e-6)
    end
    return spike_loss(result.observation, sample.label)
end

function spike_loss(observation, label)
    (; peaks, decision) = observation
    margin = (peaks[1] - peaks[2]) * (label === :AB ? 1 : -1)
    loss = max(0., 0.04 - margin) # hinge with a 40 mV target
    return (; peaks, margin, loss, decision)
end

function spike_score(circuit, weights, pair)
    observations = map(sample -> spike_measure(circuit, weights, sample), pair)
    correct = count(i -> observations[i].decision === pair[i].label, eachindex(pair))
    return (;
        observations, loss = sum(o.loss for o in observations) / 2,
        peak_accuracy = count(o -> o.margin > 0, observations) / 2,
        spike_accuracy = correct / 2, both = count(o -> o.decision === :both, observations),
        none = count(o -> o.decision === :none, observations),
    )
end

function training_cost(score, invalid_penalty)
    return score.loss + invalid_penalty * (score.both + score.none) / 2
end

function spike_fit(circuit, pairs, rng, method; perturbation = 3., invalid_penalty = 0.)
    isfinite(invalid_penalty) && invalid_penalty >= 0 || throw(ArgumentError("invalid event penalty"))
    method in (:spsa, :random) || throw(ArgumentError("unknown calibration method"))
    lower, upper = (20., 140., 20., 140.), (65., 260., 65., 260.)
    0 < perturbation <= 5 || throw(ArgumentError("use a perturbation in (0, 5] µS"))
    weights = INITIAL_SPIKE
    history = NamedTuple[]
    writes = NamedTuple[]
    current = Ref(weights)
    for (step, pair) in enumerate(pairs)
        function program!(phase, levels)
            push!(writes, (; step, phase, levels))
            current[] = levels
        end
        read_pair() = spike_score(circuit, current[], pair)
        result = calibration_step!(program!, read_pair, rng, weights, lower, upper;
            step, method, perturbation, gain = 2500, cost = s -> training_cost(s, invalid_penalty))
        weights = result.levels
        push!(history, (; step, pair, result.a, result.b, weights, cell_writes = step * result.cell_writes))
    end
    return (; history, writes, weights, trials = 4length(pairs), peak_reads = 8length(pairs))
end

"""
Calibrate an already wired order detector with fixed RC mismatch. Julia reads
peaks and computes updates. Component draws and gaps for evaluation are held
out. Evaluation uses separate simulations excluded from the programming budget.
"""
function run_spike_training(; seed = 42, steps = 8, invalid_penalty = 0., test_gaps = (0.35e-3, 0.55e-3, 0.75e-3))
    steps > 0 || throw(ArgumentError("steps must be positive"))
    train_gaps = (0.3e-3, 0.5e-3, 0.7e-3)
    !isempty(test_gaps) && isempty(intersect(train_gaps, test_gaps)) ||
        throw(ArgumentError("provide held-out test gaps"))
    rng = Xoshiro(seed)
    onset() = (0.15 + 0.2rand(rng)) * 1e-3
    pairs = [spike_pair(onset(), train_gaps[mod1(i, 3)]) for i in 1:steps]
    tests = [spike_pair(onset(), gap) for gap in test_gaps]
    draw() = ntuple(_ -> 100e3 * (0.9 + 0.2rand(rng)), 2)
    resistance = (train = draw(), test = draw())
    compile_rc(r) = compile_spike_order(
        delay_a = BufferedRC(resistance = r[1]), delay_b = BufferedRC(resistance = r[2]),
    )
    train, test = compile_rc(resistance.train), compile_rc(resistance.test)
    spsa = spike_fit(train, pairs, rng, :spsa; invalid_penalty)
    random = spike_fit(train, pairs, rng, :random; invalid_penalty)
    scores = NamedTuple[]
    function evaluate(method, weights, cell_writes)
        for (gap, pair) in zip(test_gaps, tests)
            score = spike_score(test, weights, pair)
            push!(scores, (; method, gap, cell_writes, weights, pair, score...))
        end
    end
    evaluate(:manual, MANUAL_SPIKE, 0)
    evaluate(:frozen, INITIAL_SPIKE, 0)
    for (method, fit) in ((:spsa, spsa), (:random, random))
        for i in unique((cld(steps, 2), steps))
            row = fit.history[i]
            evaluate(method, row.weights, row.cell_writes)
        end
    end
    # Each input delivers one identical complete pulse. Integrated drive ties
    # for every example, so the charge-only classifier always chooses AB.
    charge_accuracy = count(s -> s.label === :AB, Iterators.flatten(tests)) / (2length(tests))
    return (; seed, invalid_penalty, resistance, spsa, random, scores, charge_accuracy)
end

if abspath(PROGRAM_FILE) == @__FILE__
    result = run_spike_training()
    println("method,gap_s,cell_writes,peak_accuracy,spike_accuracy,both,none")
    for r in result.scores
        println(join((r.method, r.gap, r.cell_writes, r.peak_accuracy, r.spike_accuracy, r.both, r.none), ','))
    end
    @show result.charge_accuracy
end
