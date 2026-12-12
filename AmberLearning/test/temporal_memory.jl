include("../examples/temporal_memory.jl")

@testset "Temporal memory with held-out bit streams" begin
    scores = memory_experiment(; n = 512, delays = (1, 4))
    @test length(scores) == 8
    parity = memory_experiment(; n = 512, delays = (1,), task = :parity)
    @test last(parity).accuracy > first(parity).accuracy
    @test_throws ArgumentError memory_experiment(task = :unknown)
    @test all(r -> isfinite(r.mse) && 0 <= r.accuracy <= 1, scores)
    @test scores[3].accuracy > scores[1].accuracy
    @test_throws ArgumentError memory_experiment(; warmup = 2)
    x = [1., -1., 1., -1.]
    @test memory_states(x, [0.1, 0.4])[1:2, :] == memory_states(x[1:2], [0.1, 0.4])
end
