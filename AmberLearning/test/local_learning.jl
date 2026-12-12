include("../examples/local_learning.jl")

@testset "Local write feedback within one transient" begin
    up = local_learning()
    down = local_learning(target = -0.1)
    frozen = local_learning(enabled = false)
    @test all(diff(up.loss) .< 0)
    @test last(up.positive) > 0 > last(up.negative)
    @test down.predictions ≈ -up.predictions atol = 1e-6
    @test maximum(abs, frozen.predictions) < 1e-5
    @test maximum(abs, frozen.positive) < 1e-8
    @test last(up.loss) < last(frozen.loss)
end
