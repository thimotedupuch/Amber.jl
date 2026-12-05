@testset "Reciprocal Hopfield crossbar and Equilibrium Propagation" begin
    initial = HopfieldCrossbar(1, 1, 2; beta = 0.001, levels = 1_000_001, probes = [2, 14])
    n = length(initial.conductances)
    @test n == 4 * 3 + 2
    g = collect(range(20.0e-6, 105.0e-6; length = n))
    network = program_memristors(initial, g)
    @test network.compiled.topology === initial.compiled.topology
    @test maximum(abs, network.conductances .- g) <= 0.5e-9
    @test isempty(Amber.check(network.compiled.design))
    @test_throws DimensionMismatch hopfield_predict(network, [0.2, 0.3])

    input, target = [0.33], [0.22, -0.11]
    step = equilibrium_step(network, input, target)
    @test step.output ≈ hopfield_predict(network, input) atol = 2.0e-9
    @test sum(abs2, step.nudged_output .- target) < sum(abs2, step.output .- target)

    # Check the local EqProp estimate against a finite difference of circuit loss
    # for a cell connecting the two free populations.
    cell = n
    perturbation = zeros(n)
    perturbation[cell] = 8.0e-7
    upper = program_memristors(network, network.conductances + perturbation)
    lower = program_memristors(network, network.conductances - perturbation)
    loss(model) = sum(abs2, hopfield_predict(model, input) .- target) / 2
    delta = (upper.conductances[cell] - lower.conductances[cell]) / network.reference_conductance
    @test step.gradient[cell] ≈ (loss(upper) - loss(lower)) / delta rtol = 5.0e-3

    clocked = equilibrium_trace(network, input, target; steps_per_phase = 20)
    expected = 2 * network.beta .* step.gradient[clocked.cells]
    @test clocked.signals ≈ expected atol = 5.0e-8
    @test clocked.output ≈ step.output atol = 2.0e-9
    @test clocked.gradient ≈ step.gradient[clocked.cells] atol = 3.0e-5
    @test Amber.voltage(clocked.trace, :nudge_clock)[end] ≈ 1.0 * Amber.V
    @test abs(Amber.voltage(clocked.trace, :sample_clock)[end]) <= 1.0e-9 * Amber.V
end

@testset "Centered nudging with analog square and hold" begin
    initial = HopfieldCrossbar(1, 1, 2; beta = 0.15, centered = true, levels = 1_000_001, probes = 1:14)
    network = program_memristors(initial, collect(range(20.0e-6, 105.0e-6; length = 14)))
    @test_throws ArgumentError HopfieldCrossbar(1, 1, 2; beta = 1.0, centered = true)
    input, target = [0.33], [0.22, -0.11]
    loss(model) = sum(abs2, hopfield_predict(model, input) .- target) / 2
    step = equilibrium_step(network, input, target)
    @test sum(abs2, step.nudged_output .- target) < sum(abs2, step.output .- target) <
        sum(abs2, step.negative_output .- target)

    ref = map(eachindex(network.conductances)) do cell
        high, low = copy(network.conductances), copy(network.conductances)
        high[cell] += 5.0e-8
        low[cell] -= 5.0e-8
        upper, lower = program_memristors(network, high), program_memristors(network, low)
        delta = (upper.conductances[cell] - lower.conductances[cell]) / network.reference_conductance
        (loss(upper) - loss(lower)) / delta
    end
    one_sided = (step.nudged_drop .^ 2 .- step.free_drop .^ 2) ./ (2network.beta)
    @test sum(abs2, step.gradient .- ref) < sum(abs2, one_sided .- ref) / 10

    clocked = equilibrium_trace(network, input, target; phase_duration = 0.002, initial = :discharged)
    @test clocked.output ≈ step.output atol = 2.0e-6
    @test clocked.gradient ≈ step.gradient atol = 2.0e-6
    @test Amber.voltage(clocked.trace, :signed_nudge)[end] ≈ -1.0 * Amber.V
end
