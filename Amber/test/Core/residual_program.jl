@testset "Native currents and charges recorded as batched expressions" begin
    b = CircuitBuilder(:Program)
    g = ground!(b)
    u, z, v, w = map(s -> node!(b,s),(:u,:z,:v,:w))
    add!(b,voltage_source(u,g;dc=0.1);name=:Drive)
    add!(b,resistor(u,z;value=1000.0);name=:R)
    add!(b,diode(z,g;model=JunctionDiode(junction_capacitance=1e-10,
        transit_time=1e-9,breakdown_voltage=2.0));name=:D)
    add!(b,nmos(z,u,g,g;model=ChargeBasedMOSFET());name=:M)
    add!(b,voltage_source(v,g;dc=3.0))
    add!(b,opamp(z,w,w,v,g);name=:Amp)
    add!(b,behavioral_current_source(((u,g),),w,g;
        current=(x,t)->sin(t+x[1]),gradient=(x,t)->error("unused tangent")))
    cc = Amber.compile(finish(b))
    paths = ("R.value","D.ideality","M.width","Amp.dc_gain")
    program = Amber.residual_program(cc,paths)
    states = reshape(collect(range(-0.2,0.65;length=3cc.n)),cc.n,3)
    p = [500.0 1000 2000; 1.0 1.3 1.8; 1e-6 2e-6 3e-6; 500 1000 2000]
    f = Amber.evaluate_residual(program.f,states,p,0.2)
    q = Amber.evaluate_residual(program.q,states,p,0.2)
    for k in 1:3
        updated = with_parameters(cc,(path=>p[i,k] for (i,path) in enumerate(paths))...)
        z = states[:,k]
        @test f[:,k] ≈ Amber.residual(updated,z,zero(z),0.2)
        @test q[:,k] ≈ Amber._storage(updated,z)
    end
end

@testset "Parameter propagation and ideal event boundaries" begin
    b = CircuitBuilder(:LossyStorage)
    g = ground!(b)
    z = node!(b,:state)
    dielectric = Polypropylene(loss_tangent=0.02,reference_frequency=1000.0)
    add!(b,capacitor(z,g;value=1e-6,dielectric);name=:C)
    add!(b,resistor(z,g;value=10.0))
    cc = Amber.compile(finish(b))
    program = Amber.residual_program(cc,("C.value",))
    states = fill(0.25,cc.n,2)
    p = [0.8e-6 2e-6]
    for (code,reference) in ((program.f,(c,z)->Amber.residual(c,z,zero(z),0.0)),
                             (program.q,Amber._storage))
        result = Amber.evaluate_residual(code,states,p,0.0)
        for k in axes(states,2)
            updated = with_parameters(cc,"C.value"=>p[k])
            @test result[:,k] ≈ reference(updated,states[:,k])
        end
    end

    b = CircuitBuilder(:Ideal)
    g = ground!(b)
    z = node!(b,:state)
    add!(b,resistor(z,g;value=1.0);name=:R)
    add!(b,analog_switch(z,g,z,g;model=EventSwitch()))
    @test_throws ArgumentError Amber.residual_program(Amber.compile(finish(b)),("R.value",))
end

@testset "Catalogue laws retain direction in each column" begin
    b = CircuitBuilder(:Directions)
    g = ground!(b)
    z = node!(b,:state)
    add!(b,resistor(z,g;value=1000.0))
    add!(b,njfet(z,g,g))
    add!(b,pjfet(z,g,g))
    add!(b,varistor(z,g;vref=1.0,exponent=3.0))
    cc = Amber.compile(finish(b))
    program = Amber.residual_program(cc,())
    states = [-2.5 -0.5 0.1 2.5]
    currents = Amber.evaluate_residual(program.f,states,zeros(0,1),0.0)
    for k in axes(states,2)
        @test currents[:,k] ≈ Amber.residual(cc,states[:,k],zeros(1),0.0)
    end
end
