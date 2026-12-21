@testset "Mixed transistor and switch network" begin
    b = Amber.CircuitBuilder(:Mixed)
    g = Amber.ground!(b)
    u, v, z = map(n -> Amber.node!(b,n),(:input,:vdd,:output))
    Amber.add!(b, Amber.voltage_source(u,g; dc=0.0); name=:Drive)
    Amber.add!(b, Amber.voltage_source(v,g; dc=1.5))
    Amber.add!(b, Amber.resistor(v,z; value=500.0); name=:R)
    Amber.add!(b, Amber.npn(z,u,g))
    Amber.add!(b, Amber.nmos(z,u,g,g; model=Amber.Level1MOSFET(threshold_voltage=0.2)))
    Amber.add!(b, Amber.pmos(z,u,v,v))
    Amber.add!(b, Amber.analog_switch(z,g,u,g; model=Amber.SmoothSwitch(ron=2000.0,transition=0.2)))
    layer = AmberLayer(Amber.finish(b); inputs=(v="Drive.dc",),
        outputs=(Amber.voltage(:output),),trainable=(r="R.value",))
    x = reshape(collect(range(0.1,0.64; length=16)),1,:)
    ps = (r=[0.1],)
    ref = first(layer(x,ps,(;)))
    p, a, y = map(Reactant.to_rarray,(ps,x,zero(ref)))
    @test Array(compile_inference(layer,p,a)(p,a)) ≈ ref rtol=2e-5
    result = compile_gradient(layer,p,a,y)(p,a,y)
    expected = loss_gradient(layer,ps,x,zero(ref))
    @test Array(result.gradient.r) ≈ expected.gradient.r rtol=2e-5
end
