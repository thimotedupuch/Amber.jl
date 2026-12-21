@testset "Finite-rate hysteresis and trainable transconductance" begin
    # C dz/dt = gm*u + tanh(3z) - z. At u=0 the two stable
    # equilibria store the sign of the preceding saturation pulse.
    b = Amber.CircuitBuilder(:Memory)
    g = Amber.ground!(b)
    u, z = Amber.node!(b,:input), Amber.node!(b,:output)
    Amber.add!(b, Amber.voltage_source(u,g; dc=0.0); name=:Drive)
    Amber.add!(b, Amber.transconductance(u,g,g,z; gm=1.0); name=:Input)
    Amber.add!(b, Amber.resistor(z,g; value=1.0))
    Amber.add!(b, Amber.capacitor(z,g; value=1.0))
    Amber.add!(b, Amber.behavioral_current_source(((z,g),),g,z;
        current=(v,t) -> tanh(3v[1]),
        gradient=(v,t) -> (3*(1-tanh(3v[1])^2),0.0,0.0,0.0)))
    analysis = Amber.Transient(0.0=>8.0; method=:bdf1,max_step=0.1,
        adaptive=false,initial=:discharged)
    layer = AmberLayer(Amber.finish(b); analysis,inputs=(v="Drive.dc",),
        outputs=(Amber.voltage(:output),),trainable=(gm="Input.gm",))
    x = zeros(1,2,80)
    x[:,:,1:10] .= [1.5 -1.5]
    x[:,:,41:50] .= [-2.5 2.5]
    p,a,y = map(Reactant.to_rarray,((gm=[0.0],),x,zeros(1,2,81)))
    predict = compile_inference(layer,p,a)
    states = Array(predict(p,a))
    @test states[1,1,41] > 0.9 && states[1,2,41] < -0.9
    @test states[1,1,end] < -0.9 && states[1,2,end] > 0.9
    objective(h) = mse(Array(predict(Reactant.to_rarray((gm=[h],)),a)),zeros(1,2,81))
    result = compile_gradient(layer,p,a,y)(p,a,y)
    @test only(Array(result.gradient.gm)) ≈ (objective(1e-5)-objective(-1e-5))/2e-5 rtol=2e-5
end
