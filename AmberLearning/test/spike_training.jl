include("../examples/spike_training.jl")

@testset "Spike-order calibration" begin
    @test_throws ArgumentError spike_pair(0.2e-3, 0.1e-3)
    @test_throws ArgumentError run_spike_training(test_gaps = (0.3e-3,))
    pair = spike_pair(0.2e-3, 0.55e-3)
    @test (pair[1].a, pair[1].b) == (pair[2].b, pair[2].a)
    @test_throws ArgumentError spike_fit(nothing, [pair], Xoshiro(1), :spsa; perturbation = eps())

    rebuilt = Amber.compile(spike_order_circuit(
        neuron_ab = CoincidenceNeuron(direct_conductance = 55e-6, delayed_conductance = 170e-6),
        neuron_ba = CoincidenceNeuron(direct_conductance = 30e-6, delayed_conductance = 230e-6),
    ))
    trial = spike_order_trial(rebuilt, pair[1].a, pair[1].b; max_step = 4e-6)
    programmed = spike_measure(compile_spike_order(), INITIAL_SPIKE, pair[1])
    @test programmed.decision === trial.decision
    for (node, peak) in zip((:membrane_AB, :membrane_BA), programmed.peaks)
        @test maximum(Amber.voltage(trial.trace, node)) ≈ peak * Amber.V rtol = 1e-4
    end

    result = run_spike_training(steps = 1, test_gaps = (0.55e-3,))
    @test result.charge_accuracy == 0.5
    @test result.resistance.train != result.resistance.test
    @test result.spsa.trials == result.random.trials == 4
    @test result.spsa.peak_reads == 8
    for fit in (result.spsa, result.random)
        @test getproperty.(fit.writes, :phase) == [:plus, :minus, :restore, :commit]
        @test fit.writes[3].levels == INITIAL_SPIKE
        @test fit.writes[4].levels == fit.weights
        @test only(fit.history).cell_writes == 16
    end
    @test result.spsa.weights != INITIAL_SPIKE
    @test map(s -> s.method, result.scores) == [:manual, :frozen, :spsa, :random]
    @test all(s -> s.spike_accuracy + (s.both + s.none) / 2 <= 1, result.scores)
end

@testset "Spike event cost" begin
    score = (; loss = 0.01, both = 1, none = 1)
    @test training_cost(score, 0.) == score.loss
    @test training_cost(score, 0.04) ≈ 0.05
    @test_throws ArgumentError spike_fit(nothing, (), Xoshiro(1), :spsa; invalid_penalty = -1)
end
