@testset "Gated local EP accumulation" begin
    @test_throws ArgumentError LocalAccumulator(gm = 0)
    @test_throws ArgumentError HopfieldCrossbar(1, 1, 1; accumulate = true)
    for centered in (true, false)
        m = HopfieldCrossbar(1, (1,), 1; probes = 1:5, accumulate = true, centered)
        m = program_memristors(m, [90, 20, 75, 35, 100] .* 1e-6)
        input, target = [0.24], [-0.08]
        dc = equilibrium_step(m, input, target)
        trial = equilibrium_trace(m, input, target; steps_per_phase = 100, initial = :discharged)
        @test trial.reference ≈ 1.225 atol = 0.04
        @test all(isfinite, trial.stored)
        @test trial.gradient ≈ dc.gradient rtol = 0.002
        @test trial.stored ./ trial.reference ≈ trial.signals rtol = 0.002
    end
end
