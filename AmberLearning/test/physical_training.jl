@testset "Physical initialization" begin
    init = LogUniformTimeConstants(1e-3, 1)
    times = init(Random.MersenneTwister(21), 2, 4)
    @test size(times) == (2, 4)
    @test all(t -> 1e-3 <= t <= 1, times)
    @test times == init(Random.MersenneTwister(21), 2, 4)
    paired = BalancedConductances(; common_mode=2.0)([-2.0, 0.0, 4.0])
    @test paired.positive - paired.negative == [-2.0, 0.0, 4.0]
    @test paired.positive + paired.negative == fill(4.0, 3)
    @test BalancedConductances(; common_mode=1.0)(0.5).positive == 1.25
    @test ConstantTotalConductance(6; axis=2)([1 2; 0 0]) ≈ [2 4; 3 3]
    @test UnityGain(; load=2)([2.0], (settings, load) -> only(settings) / load) == [2.0]
    @test CriticalDamping(; topology=:series)(4, 1) == 4
    @test CriticalDamping(; topology=:parallel)(4, 1) == 1
    @test FrequencySpacing(1, 100; spacing=:log)(3) ≈ [1, 10, 100]
    @test FrequencySpacing(1, 100; spacing=:linear)(1) == [1]
    @test OperatingPointInit(; targets=(voltage=2,))((targets, r) -> targets.voltage / r, 4) == 0.5
    @test StableRecurrentInit(; margin=0.25)([1.0 -2; 0 1]) ≈ [0.25 -0.5; 0 0.25]
end

@testset "Physical constraints" begin
    @test PositiveValues(:r)((r=[-1.0, 2.0], other=0)).r == [floatmin(Float64), 2]
    @test ConductanceBounds(0.1, 1.0)([-1, 0.5, 2]) == [0.1, 0.5, 1]
    @test PreferredValues([4, 2, 6])([1, 3, 5, 7]) == [2, 2, 4, 6]
    @test ProgrammingLevels([0, 2])(1.8) == 2
    @test CurrentBudget(3)([2, 4]) == [1, 2]
    @test SupplyLimits(-1, 3)(4.0) == 3
    @test SymmetricCouplings(:g)((g=[1 2; 4 5], scale=1)) == (g=[1 3; 3 5], scale=1)
    @test ProgrammingLimits(; step=2, rate=1)([3, 3], [0, 9], 0.5) == [2.5, 3.5]
    @test ProgrammingLimits(; step=2, rate=1)([3, 3], [0, 9], 3) == [1, 5]
    @test_throws ArgumentError ConductanceBounds(-1, 2)
end

@testset "Physical penalties" begin
    times = [0.0, 1, 3]
    energy = EnergyPenalty(; supplies=:rail, interval=(0.5, 2))
    @test energy(times, (rail=[2, 2, 2],), (rail=[0, 1, 3],)) ≈ 3.75
    settling = SettlingTimePenalty(; tolerance=0.1, target=1.0)
    @test settling([0, 1, 2, 3], [1.0, 0.5, 1.2, 1.05]) == 3
    @test settling(times, [1.0, 1.05, 0.95]) == 0
    @test isinf(settling(times, [1, 1, 2]))
    area = AreaPenalty((key, size) -> (key === :r ? 2 : 1) .* size)
    @test area((r=[2, 3], c=4), (r=3, c=2)) == 38
    perturbations = (x -> x .+ 1, x -> x .- 2)
    sensitivity = SensitivityPenalty(perturbations; observables=(:a, :b))
    @test sensitivity(x -> (a=x, b=first(x)), [1, 2]) == 2.5
end
