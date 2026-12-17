import Reactant
@testset "State space sequence chunks and compiled batches" begin
    m = RCStateSpace([0.001, 0.003], [0.8, -0.2])
    dt = 0.001
    x = Float32[0.2 -0.3 0.1 0.5; -0.5 0 0.1 0]
    full = run_sequence(m, dt, x)
    a = run_sequence(m, dt, x[:, 1:2])
    b = run_sequence(m, dt, x[:, 3:4]; state = a.state)
    @test hcat(a.output, b.output) ≈ full.output
    @test b.state ≈ full.state
    @test full.output[1, 1] ≈ 0.2 * sum(m.weights .* (1 .- exp.(-dt ./ m.tau)))
    device_x, state = map(Reactant.to_rarray, (x[:, 3:4], a.state))
    run = compile_sequence(m, dt, device_x, state)
    result = run(device_x, state)
    @test Array(result.output) ≈ b.output
    @test Array(result.state) ≈ b.state
    @test_throws DimensionMismatch run_sequence(m, dt, x; state = zeros(Float32, 2, 1))
    @test_throws ArgumentError RCStateSpace([0.], [1.])
    @test_throws ArgumentError run_sequence(m, 0, x)
end
