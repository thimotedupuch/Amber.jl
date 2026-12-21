@testset "Nonlinear stored charge and model parameters" begin
    b = Amber.CircuitBuilder(:Junction)
    g = Amber.ground!(b)
    u, z = Amber.node!(b,:input), Amber.node!(b,:output)
    Amber.add!(b, Amber.voltage_source(u,g; dc=0.0); name=:Drive)
    Amber.add!(b, Amber.resistor(u,z; value=1000.0))
    model = Amber.JunctionDiode(junction_capacitance=1e-7,transit_time=1e-5)
    Amber.add!(b, Amber.diode(z,g;model); name=:D)
    analysis = Amber.Transient(0.0=>6e-4;method=:bdf1,max_step=1e-4,
        adaptive=false,initial=:discharged)
    layer = AmberLayer(Amber.finish(b);analysis,inputs=(u="Drive.dc",),
        outputs=(Amber.voltage(:output),),
        trainable=(n="D.ideality",c="D.junction_capacitance"))
    x, ps = [-0.3 0.3 0.6 0.8], (n=[0.1],c=[-0.1])
    ref = first(layer(x,ps,(;)))
    p,a,y = map(Reactant.to_rarray,(ps,x,zero(ref)))
    @test Array(compile_inference(layer,p,a)(p,a)) ≈ ref rtol=2e-5
    result = compile_gradient(layer,p,a,y)(p,a,y)
    expected = loss_gradient(layer,ps,x,zero(ref))
    for k in keys(ps)
        @test Array(result.gradient[k]) ≈ expected.gradient[k] rtol=2e-4
    end
end
