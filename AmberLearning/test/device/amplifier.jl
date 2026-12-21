@testset "Native amplifier with a trainable offset" begin
    b = Amber.CircuitBuilder(:Follower)
    g = Amber.ground!(b)
    u, z, hi, lo = map(n -> Amber.node!(b,n),(:input,:out,:hi,:lo))
    Amber.add!(b,Amber.voltage_source(u,g;dc=0.0);name=:Drive)
    Amber.add!(b,Amber.voltage_source(hi,g;dc=1.5))
    Amber.add!(b,Amber.voltage_source(lo,g;dc=-1.5))
    Amber.add!(b,Amber.opamp(u,z,z,hi,lo;model=Amber.BehavioralOpAmp(
        dc_gain=20.0,gain_bandwidth=1e4));name=:A)
    Amber.add!(b,Amber.resistor(z,g;value=1000.0))
    m = AmberLayer(Amber.finish(b);inputs=(u="Drive.dc",),
        outputs=(Amber.voltage(:out),),trainable=(offset="A.input_offset",))
    ps, x = (offset=[0.02],), [-0.5 0.1 0.6]
    p, a, y = map(Reactant.to_rarray,(ps,x,zero(x)))
    @test Array(compile_inference(m,p,a)(p,a)) ≈ first(m(x,ps,(;))) rtol=2e-5
    result = compile_gradient(m,p,a,y)(p,a,y)
    @test Array(result.gradient.offset) ≈ loss_gradient(m,ps,x,zero(x)).gradient.offset rtol=2e-5
end
