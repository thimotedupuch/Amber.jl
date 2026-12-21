module AmplifierFixture
using Amber

@subcircuit Stage(vcc, output, reference) begin
    base = node()
    emitter = node()
    Rb = resistor(vcc, base; value=220e3)
    Rc = resistor(vcc, output; value=2e3)
    Re = resistor(emitter, reference; value=500.0)
    Q = npn(output, base, emitter; model=GummelPoonBJT(forward_beta=150.0))
end

@circuit Amplifier() begin
    gnd = ground()
    supply = node()
    output = node()
    Vcc = voltage_source(supply, gnd; dc=5.0)
    Amp = Stage(supply, output, gnd)
end
end

@testset "Hierarchical BJT with branch and power probes" begin
    circuit = AmplifierFixture.Amplifier()
    outputs = (Amber.voltage(:output), Amber.current("Amp.Q", :base), Amber.power("Amp.Q"))
    m = AmberLayer(circuit; inputs=(supply="Vcc.dc",), outputs,
        trainable=(beta="Amp.Q.forward_beta", load="Amp.Rc.value"))
    check_derivatives(m, [4.5 5.0])
    ps, st = LuxCore.setup(Xoshiro(1), m)
    y = first(m([5.0;;], ps, st))
    native = Amber.operating_point(circuit)
    @test y[:,1] ≈ [Amber.ustrip(only(Amber.trace(native, obs))) for obs in outputs]
end
