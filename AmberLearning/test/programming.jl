@testset "Bounded pulse programming" begin
    initial = HopfieldCrossbar(1, 1, 1; levels = 101, conductance_range = (1e-6, 101e-6))
    original = fill(51e-6, length(initial.conductances))
    network = program_memristors(initial, original)
    goal = copy(original)
    goal[1:2] .= (120e-6, 0.0)
    held = write_verify(PulseWriter(budget = 0), network, goal)
    @test held.network.conductances == network.conductances
    @test all(iszero, held.pulses)
    result = write_verify(PulseWriter(budget = 2), network, goal)
    @test result.network.conductances[1:2] ≈ [67e-6, 39e-6]
    @test result.durations[2] == [-1, -1]
    @test result.reads[1:2] == [3, 3]
    @test count(result.clipped) == 2
    @test count(!, result.converged) == 2
    @test result.network.conductances[3:end] == network.conductances[3:end]
    final = write_verify(PulseWriter(), result.network, goal)
    @test all(final.converged)
    @test final.network.conductances == program_memristors(network, goal).conductances
    @test final.network.compiled.topology === network.compiled.topology
    @test network.conductances ≈ original
    @test_throws ArgumentError PulseWriter(up = 0)
    @test_throws ArgumentError write_verify(PulseWriter(), network, original .* NaN)
end

@testset "Readback, programming scatter and fixed mismatch" begin
    initial = HopfieldCrossbar(1, 1, 1; levels = 101, conductance_range = (1e-6, 101e-6))
    n = length(initial.conductances)
    network = program_memristors(initial, fill(51e-6, n))
    selected = BitVector(i <= 2 for i in 1:n)
    targets = fill(90e-6, n)
    gains = ones(n)
    gains[2] = 0.5
    first = write_verify(PulseWriter(budget = 1), network, targets; gains, selected)
    @test first.network.conductances[1:2] ≈ [59e-6, 55e-6]
    @test all(iszero, first.reads[3:end])
    @test all(ismissing, first.measured[3:end])
    @test first.network.conductances[3:end] == network.conductances[3:end]
    noisy = PulseWriter(budget = 6, read_noise = 2, write_noise = 0.3)
    run() = write_verify(noisy, network, targets; rng = Random.Xoshiro(17), gains)
    a, b = run(), run()
    @test a.durations == b.durations
    @test a.measured == b.measured
    @test all(a.reads .<= 7)
    @test any(a.measured .!= a.network.conductances)
    @test all(a.verified .== isapprox.(a.measured, targets))
    @test_throws ArgumentError PulseWriter(read_noise = -1)
    @test_throws ArgumentError write_verify(noisy, network, targets; gains = zeros(n))
end
