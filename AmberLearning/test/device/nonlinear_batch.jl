@testset "Independent Newton solves and implicit gradients" begin
    for feedback in (false,true)
        b = Amber.CircuitBuilder(:Nonlinear)
        g = Amber.ground!(b)
        u, z = Amber.node!(b,:input), Amber.node!(b,:output)
        Amber.add!(b, Amber.voltage_source(u,g; dc=0.0); name=:Drive)
        Amber.add!(b, Amber.resistor(u,z; value=1000.0); name=:R)
        if feedback
            Amber.add!(b, Amber.behavioral_current_source(((z,g),),z,g;
                current=(v,t) -> 0.001*tanh(v[1]),
                gradient=(v,t) -> (0.001*(1-tanh(v[1])^2),0.0,0.0,0.0)))
        else
            Amber.add!(b, Amber.diode(z,g))
            Amber.add!(b, Amber.capacitor(z,g; value=1e-7))
        end
        analysis = feedback ? Amber.OperatingPoint() :
            Amber.Transient(0.0=>5e-4; method=:bdf1,max_step=1e-4,
                adaptive=false,initial=:discharged)
        layer = AmberLayer(Amber.finish(b); analysis, inputs=(v="Drive.dc",),
            outputs=(Amber.voltage(:output),),trainable=(r="R.value",))
        x = reshape(collect(range(-0.2,0.85; length=32)),1,:)
        ps = (r=[0.1],)
        ref = first(layer(x,ps,(;)))
        p, a, y = map(Reactant.to_rarray,(ps,x,zero(ref)))
        @test Array(compile_inference(layer,p,a)(p,a)) ≈ ref rtol=2e-5
        result = compile_gradient(layer,p,a,y)(p,a,y)
        expected = loss_gradient(layer,ps,x,zero(ref))
        @test Array(result.gradient.r) ≈ expected.gradient.r rtol=2e-5
    end
end

@testset "Sequence of drives at BDF1 step ends" begin
    analysis = Amber.Transient(0.0=>4e-4; method=:bdf1,max_step=1e-4,
        adaptive=false,initial=:discharged)
    model = AmberLayer(filter_design(); analysis, inputs=(u="Supply.dc",),
        outputs=(Amber.voltage(:out),),trainable=(r="R.value",))
    x = reshape([0.1,0.3,-1.0,1.0,0.4,-0.5,0.0,0.0],1,2,4)
    function reference(r)
        g = exp(-r)/1000
        y = zeros(1,2,5)
        for t in 1:4
            y[:,:,t+1] = (g .* x[:,:,t] .+ 0.01 .* y[:,:,t]) ./ (g+0.0005+0.01)
        end
        return y
    end
    p, a, target = map(Reactant.to_rarray,((r=[0.0],),x,zero(reference(0))))
    @test Array(compile_inference(model,p,a)(p,a)) ≈ reference(0)
    result = compile_gradient(model,p,a,target)(p,a,target)
    loss(r) = mse(reference(r),zeros(1,2,5))
    @test only(Array(result.gradient.r)) ≈ (loss(1e-5)-loss(-1e-5))/2e-5
    @test_throws DimensionMismatch compile_inference(model,p,Reactant.to_rarray(x[:,:,1:3]))
end
