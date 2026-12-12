using AmberLearning
using Random
import Amber

const IRIS_CLASSES = ("Iris-setosa", "Iris-versicolor", "Iris-virginica")

function iris_data()
    rows = split.(readlines(joinpath(@__DIR__, "data", "bezdekIris.data")), ',')
    features = hcat([parse.(Float64, row[1:4]) for row in rows]...)
    labels = [something(findfirst(==(row[5]), IRIS_CLASSES)) for row in rows]
    return features, labels
end

function split_iris(features, labels, rng)
    groups = [shuffle(rng, findall(==(i), labels)) for i in eachindex(IRIS_CLASSES)]
    train = vcat([group[1:40] for group in groups]...)
    test = vcat([group[41:end] for group in groups]...)
    fit = features[:, train]
    center = sum(fit; dims = 2) ./ length(train)
    scale = sqrt.(sum(abs2, fit .- center; dims = 2) ./ length(train))
    volts = clamp.(0.21 .* (features .- center) ./ scale, -0.5, 0.5)
    return volts, train, test
end

target_voltages(label) = [k == label ? 0.22 : -0.11 for k in 1:3]

function assess(network, volts, labels, indices, workspace)
    confusion = zeros(Int, 3, 3)
    loss = 0.0
    for i in indices
        output = hopfield_predict(network, view(volts, :, i); workspace)
        actual = labels[i]
        confusion[actual, argmax(output)] += 1
        target = target_voltages(actual)
        loss += sum(abs2, output .- target) / 2
    end
    correct = sum(confusion[i, i] for i in 1:3)
    return (; correct, loss = loss / length(indices), confusion)
end

function run_iris(; epochs = 50, seed = 41, report = nothing, clocked = false, centered = false, writer = nothing, mismatch = 0.0, accumulate = false)
    epochs > 0 || throw(ArgumentError("epochs must be positive"))
    0 <= mismatch < 1 || throw(ArgumentError("mismatch must be in [0,1)"))
    features, labels = iris_data()
    rng = MersenneTwister(seed)
    volts, train, test = split_iris(features, labels, rng)
    clocked = clocked || accumulate
    network = HopfieldCrossbar(4, 3, 3; centered)
    if clocked
        network = HopfieldCrossbar(4, 3, 3; probes = eachindex(network.cell_names), centered, accumulate)
    end
    initial = network.reference_conductance .* (0.25 .+ 0.5 .* rand(rng, length(network.cell_names)))
    network = program_memristors(network, initial)
    initial = copy(network.conductances)
    workspace = Amber.SimulationWorkspace(network.compiled)
    # Device draws do not alter the partition or the order of the training samples.
    device_rng = Xoshiro(seed + 1)
    gains = 1 .+ mismatch .* (2 .* rand(device_rng, length(initial)) .- 1)
    estimate = initial
    gradient = zeros(length(initial))
    before = assess(network, volts, labels, test, workspace)
    println("before: ", before.correct, "/", length(test), " test samples correct")
    history = NamedTuple[]
    for epoch in 1:epochs
        train_loss = 0.0
        pulses = reads = missed = 0
        for batch in Iterators.partition(shuffle(rng, train), 12)
            fill!(gradient, 0.0)
            for i in batch
                target = target_voltages(labels[i])
                input = view(volts, :, i)
                result = acquire(GradientReadout()) do
                    clocked ? equilibrium_trace(network, input, target; steps_per_phase = 20) :
                        equilibrium_step(network, input, target; workspace)
                end
                step = result.observation
                gradient .+= step.gradient
                train_loss += sum(abs2, step.output .- target) / 2
            end
            request = estimate .- (8 * network.reference_conductance / length(batch)) .* gradient
            if isnothing(writer)
                network = program_memristors(network, request)
                estimate = network.conductances
            else
                receipt = write_verify(writer, network, request; rng = device_rng, gains)
                estimate = Float64.(receipt.measured)
                network = receipt.network
                pulses += sum(receipt.pulses)
                reads += sum(receipt.reads)
                missed += count(!, receipt.converged)
            end
        end
        loss = train_loss / length(train)
        push!(history, (; epoch, loss, pulses, reads, missed))
        if epoch == 1 || epoch % 10 == 0
            println("epoch ", epoch, " training loss = ", round(loss; digits = 5))
            isnothing(writer) || println("pulses = $pulses, reads = $reads, unmet targets = $missed")
            flush(stdout)
        end
    end
    final = assess(network, volts, labels, test, workspace)
    println("after:  ", final.correct, "/", length(test), " test samples correct")
    println("test loss: ", before.loss, " → ", final.loss)
    println("confusion matrix (rows actual, columns predicted): ", final.confusion)
    println("changed programmed cells: ", count(network.conductances .!= initial), "/", length(initial))

    # Verify a clocked acquisition of every local update on a training sample.
    probes = collect(eachindex(network.cell_names))
    monitored = clocked ? network : program_memristors(HopfieldCrossbar(4, 3, 3; probes, centered), network.conductances)
    i = first(train)
    input = view(volts, :, i)
    target = target_voltages(labels[i])
    dc = equilibrium_step(monitored, input, target)
    transient = equilibrium_trace(monitored, input, target)
    expected = (centered ? 4 : 2) * monitored.beta .* dc.gradient
    discrepancy = maximum(abs, transient.signals .- expected)
    @assert discrepancy <= 2.0e-5
    goal = estimate .- 8 * monitored.reference_conductance .* transient.gradient
    clocked_update = isnothing(writer) ? program_memristors(monitored, goal) :
        write_verify(writer, monitored, goal; rng = device_rng, gains).network
    after_pulse = hopfield_predict(clocked_update, input)
    pulse_loss = (sum(abs2, dc.output .- target) / 2, sum(abs2, after_pulse .- target) / 2)
    isnothing(writer) && @assert pulse_loss[2] < pulse_loss[1]
    println("maximum deviation across analog update signals: ", discrepancy, " V")
    println("one clocked write/verify step on a training sample: ", pulse_loss[1], " → ", pulse_loss[2])
    report === nothing || open(report, "w") do io
        println(io, isnothing(writer) ? "epoch,train_loss" : "epoch,train_loss,pulses,reads,missed")
        for record in history
            columns = isnothing(writer) ? (record.epoch, record.loss) : values(record)
            println(io, join(columns, ','))
        end
    end
    return (; before, final, history, network, transient, discrepancy, pulse_loss, input, target)
end

if abspath(PROGRAM_FILE) == @__FILE__
    positional = filter(arg -> arg ∉ ("--clocked", "--centered", "--pulsed", "--accumulate", "--noisy"), ARGS)
    run_iris(;
        accumulate = "--accumulate" in ARGS,
        mismatch = "--noisy" in ARGS ? 0.1 : 0.0,
        writer = "--noisy" in ARGS ? PulseWriter(read_noise = 1, write_noise = 0.15) :
            "--pulsed" in ARGS ? PulseWriter() : nothing,
        clocked = "--clocked" in ARGS, centered = "--centered" in ARGS,
        epochs = isempty(positional) ? 50 : parse(Int, positional[1]),
        report = length(positional) < 2 ? nothing : positional[2]
    )
end
