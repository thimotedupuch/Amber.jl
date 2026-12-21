@testset "Moving threshold and injected charge" begin
    b = Amber.CircuitBuilder(:SampleHold)
    g = Amber.ground!(b)
    ctrl, held = map(n -> Amber.node!(b,n), (:control, :held))
    Amber.add!(b, Amber.current_source(ctrl, g; dc=1.0); name=:I)
    Amber.add!(b, Amber.resistor(ctrl, g; value=1e6); name=:Leak)
    Amber.add!(b, Amber.capacitor(ctrl, g; value=1.0, initial_voltage=1.0); name=:Ramp)
    model = Amber.EventSwitch(threshold=0.53, ron=0.5, roff=100.0, charge_injection=0.07)
    Amber.add!(b, Amber.analog_switch(g, held, ctrl, g; model); name=:S)
    Amber.add!(b, Amber.capacitor(held, g; value=0.5); name=:Hold)
    Amber.add!(b, Amber.resistor(held, g; value=2.0); name=:Load)
    cc = Amber.compile(Amber.finish(b))
    analysis = Amber.Transient(0.0=>1.0; initial=:discharged, max_step=0.2, adaptive=false)
    m = AmberLayer(cc; analysis, outputs=(Amber.voltage(:held), Amber.current(:Hold)),
        trainable=(threshold="S.threshold", q="S.charge_injection", ramp="Ramp.value"))
    @test length(Amber.simulate(cc, analysis).stats[:event_times]) == 1
    check_derivatives(m, zeros(0,1))
end
