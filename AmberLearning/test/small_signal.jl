@testset "Small-signal phasors and bias" begin
    b = Amber.CircuitBuilder(:DiodeFilter)
    g = Amber.ground!(b)
    vin, out = map(n -> Amber.node!(b, n), (:vin, :out))
    Amber.add!(b, Amber.voltage_source(vin, g; dc=0.64, ac=0.1); name=:Supply)
    Amber.add!(b, Amber.resistor(vin, out; value=1000.0); name=:R)
    Amber.add!(b, Amber.capacitor(out, g; value=1e-6); name=:C)
    Amber.add!(b, Amber.diode(out, g); name=:D)
    cc = Amber.compile(Amber.finish(b))
    analysis = Amber.SmallSignal([100.0, 1000.0]; source=:Supply)
    outputs = (Amber.voltage(:out), Amber.current(:C), Amber.current(:D))
    m = AmberLayer(cc; analysis, outputs,
        trainable=(r="R.value", c="C.value", bias="Supply.dc", ac="Supply.ac"))
    ps, st = LuxCore.setup(Xoshiro(1), m)
    x = zeros(0,1)
    y = first(m(x, ps, st))
    native = Amber.simulate(cc, analysis)
    for (i, obs) in enumerate(outputs)
        @test complex.(y[i,1,:,1], y[i,1,:,2]) ≈ Amber.ustrip.(Amber.trace(native, obs))
    end
    check_derivatives(m, x)
end
