using AmberLearning
using LinearAlgebra

# Each of two groups contains a reference pixel and its opposite.
# Labels indicate whether the two groups agree or disagree.
const PHASE_PATTERNS = [1 1; -1 -1; 1 -1; -1 1]

function phase_features(bank, label, offset; cycles = 2)
    pattern = PHASE_PATTERNS[:, label]
    angles = ifelse.(pattern .> 0, 0.0, π) .+ offset
    result = oscillatory_recall(bank, angles; cycles, steps_per_cycle = 24)
    return result.similarity[:, end]
end

function phase_training(; steps = 2, cycles = 2)
    steps >= 0 || throw(ArgumentError("negative training length"))
    base = oscillatory_conductances(PHASE_PATTERNS; coupling = 8e-6)
    train = [(label, sign .* [0.2, 0.4, -0.5, 0.6]) for label in 1:2 for sign in (-1, 1)]
    test = [(label, [0.5, -0.4, flip == 3 ? 2.2 : 0.3, flip == 4 ? -2.2 : -0.3])
        for label in 1:2 for flip in (3, 4)]
    features(bank, data) = stack(phase_features(bank, label, noise; cycles) for (label, noise) in data)
    targets(data) = stack(PHASE_PATTERNS[:, label] for (label, _) in data)
    x, y = features(base, train), targets(train)
    readout = (y * x') / (x * x' + 0.01I)
    # Adjust only the reciprocal, negative coupling within the second pair.
    # Both quadratures share this value. Conductances below are in µS.
    function bank_at(value)
        negative = copy(base.gminus)
        negative[4, 5] = negative[5, 4] = value * 1e-6
        return (; base.gplus, gminus = negative)
    end
    loss(value) = sum(abs2, readout * features(bank_at(value), train) - y) / length(y)
    value = base.gminus[4, 5] * 1e6
    history = NamedTuple[]
    for _ in 1:steps
        delta = 0.25
        upper, lower = loss(value + delta), loss(value - delta)
        derivative = (upper - lower) / (2delta)
        value = clamp(value - 500 * derivative, delta, 30.0)
        push!(history, (; upper, lower, derivative, value))
    end
    truth = targets(test)
    score(z) = (; errors = count(sign.(z) .!= truth), mse = sum(abs2, z - truth) / length(truth))
    fixed = features(base, test)
    return (; projection = score(fixed), fitted = score(readout * fixed),
        perturbed = score(readout * features(bank_at(value), test)), history, readout)
end

if abspath(PROGRAM_FILE) == @__FILE__
    @show phase_training()
end
