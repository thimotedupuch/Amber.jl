@testset "Realization fidelity" begin
    amp = Amplifier(2.0)
    @test realize(amp, :mathematical)(0.5) == 1
    @test realize(amp, :behavioral) === amp
    @test typeof(realize(amp, :electrical)) == typeof(compose_electrical(amp))
    @test_throws ArgumentError realize(amp, :device)
    @test_throws ArgumentError realize(amp, :behavioral; parameters=(gain=3.0,))
    factory = (_, p) -> Amplifier(p.gain; p.bandwidth)
    @test realize(amp, :device; parameters=(gain=3.0,), factory)(2.0) == 6
    @test realize(amp, :mathematical; parameters=(gain=3.0,), factory)(2.0) == 6

    layer = CircuitLayer((x, c) -> x .* c.gain, (gain=[2.0],); inputs=(:x,), outputs=(:y,))
    @test realize(layer, :mathematical; parameters=(gain=[4.0],))([1.0, 2.0]) == [4.0, 8.0]

    resonator = Resonator(1e-6)
    revised_design = realize(resonator, :electrical; parameters=(R=[200.0],))
    @test revised_design.root_ir.primitives[2].parameters.value == 200.0

    trained = [1.0, 2.0]
    mapped = map_parameters((g=zeros(2),), (left=zeros(2), right=zeros(2), bias=1.0),
                            (g=trained,); mapping=(left=:g, right=:g))
    @test mapped.left === mapped.right === trained
    @test mapped.bias == 1.0
    @test_throws DimensionMismatch map_parameters((g=zeros(2),), (g=zeros(1),), (g=trained,))

    models = (ideal=x -> (y=x, state=0), perturbed=x -> (y=x + 2, state=4))
    result = compare_realizations(models, [0, 1]; observables=:y)
    @test result.reference === :ideal
    @test result.observations == (ideal=[0, 1], perturbed=[2, 3])
    @test result.rmse == (ideal=0.0, perturbed=2.0)
    @test compare_realizations(models, [0, 1]; observables=(:y, :state)).rmse.perturbed ≈ sqrt(10)
    @test compare_realizations((one=1, two=2), [2]; evaluate=*).rmse.two == 2
end
