include("../examples/phase_learning.jl")
@testset "Phase readout and reciprocal coupling training" begin
    result = phase_training(steps = 1, cycles = 1)
    @test size(result.readout) == (4, 4)
    @test isfinite(only(result.history).derivative)
    @test only(result.history).upper != only(result.history).lower
    @test all(r -> isfinite(r.mse) && 0 <= r.errors <= 16,
        (result.projection, result.fitted, result.perturbed))
end
