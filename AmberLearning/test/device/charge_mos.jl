@testset "Charge-based MOS geometry against independent CPU differences" begin
    b = Amber.CircuitBuilder(:Current)
    g = Amber.ground!(b)
    u,z = Amber.node!(b,:input),Amber.node!(b,:out)
    Amber.add!(b,Amber.voltage_source(u,g;dc=0.0);name=:Drive)
    Amber.add!(b,Amber.resistor(u,z;value=1000.0);name=:R)
    Amber.add!(b,Amber.nmos(z,u,g,g;model=Amber.ChargeBasedMOSFET());name=:M)
    m = AmberLayer(Amber.finish(b); inputs=(v="Drive.dc",),trainable=(w="M.width",),outputs=(Amber.voltage(:out),))
    x = [0.2 0.6 0.9]
    ps=(w=[0.1],)
    p,a,y=map(Reactant.to_rarray,(ps,x,zero(x)))
    f(w) = mse(first(m(x,(w=[w],),(;))),zero(x))
    result = compile_gradient(m,p,a,y)(p,a,y)
    @test Float64(result.loss) ≈ f(0.1) rtol=2e-5
    @test only(Array(result.gradient.w)) ≈ (f(0.10001)-f(0.09999))/2e-5 rtol=1e-4
end
