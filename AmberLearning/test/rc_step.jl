import LuxCore, Lux, Reactant, Random
@testset "RC capacitor state in Lux and Reactant" begin
    block = BufferedRC(stages = 3)
    layer = RCStep(block, 1e-4)
    rng = Random.Xoshiro(1)
    ps, initial = LuxCore.setup(rng, layer)
    @test isempty(ps)
    x = Float32[1 2 3; 4 5 6]
    y, state = LuxCore.apply(layer, x, ps, initial)
    z, _ = LuxCore.apply(layer, -x, ps, state)
    reference = rc_batch(block, 1e-4, hcat(vec(x), vec(-x)), Float32[1])
    @test vec(y) ≈ reference[:, 1, 1]
    @test vec(z) ≈ reference[:, 1, 2]
    @test all(iszero, first(initial.voltages))
    @test_throws DimensionMismatch layer(x[:, 1:1], ps, state)
    @test_throws ArgumentError RCStep(block, 0)
    model = Lux.Chain(layer, Lux.Dense(2 => 1))
    params, st = LuxCore.setup(rng, model)
    @test size(first(model(x, params, st))) == (1, 3)
    device_x, device_state = map(Reactant.to_rarray, (-x, state))
    advance(input, memory) = layer(input, ps, memory)
    run = Reactant.@compile advance(device_x, device_state)
    device_z, next = run(device_x, device_state)
    @test Array(device_z) ≈ z
    @test Array(last(next.voltages)) ≈ z
end
