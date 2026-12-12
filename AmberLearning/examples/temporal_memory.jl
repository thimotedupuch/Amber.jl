using AmberLearning
using LinearAlgebra
using Random

# Reduced model: each column stores a physical RC voltage. A buffered tanh
# stage drives the next capacitor. The linear control uses the same states.
function memory_states(input, scales; nonlinear = true, offset = 0.0, dt = 1e-4)
    layer = BufferedRC(stages = 1)
    states = zeros(length(input), length(scales))
    drive = reshape(input, 1, :)
    for (i, scale) in pairs(scales)
        v = vec(rc_batch(layer, dt, drive, [scale]))
        states[:, i] .= v
        drive = reshape(nonlinear ? tanh.(2 .* v .+ offset) : v, 1, :)
    end
    return states
end

function memory_experiment(; seed = 41, n = 1024, delays = (1, 2, 4, 8), warmup = 48, task = :recall)
    0 < minimum(delays) <= maximum(delays) <= warmup < n ||
        throw(ArgumentError("delays must be positive and fit within the warmup"))
    task in (:recall, :parity) || throw(ArgumentError("choose :recall or :parity"))
    rng = Xoshiro(seed)
    train, test = ntuple(_ -> rand(rng, (-1.0, 1.0), n), 2)
    rows = (warmup + 1):n
    offset = task === :parity ? 0.3 : 0.0
    designs = (
        instantaneous = x -> reshape(x, :, 1),
        linear = x -> memory_states(x, fill(0.25, 6); nonlinear = false),
        uniform = x -> memory_states(x, fill(0.25, 6); offset),
        cascade = x -> memory_states(x, [0.1, 0.1, 0.1, 0.4, 0.4, 0.4]; offset),
    )
    # A purely odd cascade with a linear readout cannot represent even parity.
    # For parity, supply a fixed offset before each limiter to break this symmetry.
    target_bits(stream, d) = task === :recall ? stream[rows .- d] :
        -stream[rows .- d] .* stream[rows]
    scores = NamedTuple[]
    for (name, design) in pairs(designs)
        X, Z = design(train)[rows, :], design(test)[rows, :]
        # All designs receive the same intercept at the readout.
        X, Z = hcat(X, ones(length(rows))), hcat(Z, ones(length(rows)))
        for delay in delays
            target = target_bits(train, delay)
            weights = (X' * X + 1e-5I) \ (X' * target)
            prediction = Z * weights
            truth = target_bits(test, delay)
            push!(scores, (; seed, task, name, delay, states = size(X, 2) - 1,
                accuracy = count((prediction .>= 0) .== (truth .> 0)) / length(rows),
                mse = sum(abs2, prediction - truth) / length(rows)))
        end
    end
    return scores
end

if abspath(PROGRAM_FILE) == @__FILE__
    println("seed,task,name,delay,states,accuracy,mse")
    for seed in 41:43, task in (:recall, :parity), result in memory_experiment(; seed, task)
        println(join(values(result), ','))
    end
end
