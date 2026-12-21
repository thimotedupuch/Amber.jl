import Amber

function filter_design()
    b = Amber.CircuitBuilder(:LoadedRC)
    g = Amber.ground!(b)
    vin, out = map(n -> Amber.node!(b, n), (:vin, :out))
    Amber.add!(b, Amber.voltage_source(vin, g; dc=1.0); name=:Supply)
    Amber.add!(b, Amber.resistor(vin, out; value=1000.0); name=:R)
    Amber.add!(b, Amber.resistor(out, g; value=2000.0); name=:Load)
    Amber.add!(b, Amber.capacitor(out, g; value=1e-6); name=:C)
    return Amber.finish(b)
end

@testset "Shared Amber matrix on device" begin
    design = filter_design()
    x = reshape(collect(range(-1.0, 1.0; length=128)), 1, :)
    ps = (r=[0.1], c=[-0.1])
    p, u = map(Reactant.to_rarray, (ps, x))
    for analysis in (Amber.OperatingPoint(),
                     Amber.Transient(0.0=>1e-3; method=:bdf1, max_step=1e-4,
                        adaptive=false, initial=:discharged))
        model = AmberLayer(design; analysis, inputs=(v="Supply.dc",),
            trainable=(r="R.value", c="C.value"), outputs=(Amber.voltage(:out),))
        predict = compile_inference(model, p, u)
        y = Array(predict(p, u))
        ref = first(model(x, ps, (;)))
        @test y ≈ ref
        target = zero(ref)
        t = Reactant.to_rarray(target)
        differentiate = compile_gradient(model, p, u, t)
        result = differentiate(p, u, t)
        expected = loss_gradient(model, ps, x, target)
        @test Float64(result.loss) ≈ expected.loss
        @test Array(result.gradient.r) ≈ expected.gradient.r
        @test Array(result.gradient.c) ≈ expected.gradient.c
        opt = LocalDescent(0.1)
        update = compile_step(model, p, opt, u, t)
        trained = update(p, opt, u, t)
        @test mse(Array(predict(trained.ps, u)), target) < expected.loss
    end
end
