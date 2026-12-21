using Amber
using Test

@circuit BipolarMirror(; make_device = npn, polarity = 1) begin
    ref = ground()
    c = node()
    b = node()
    VC = voltage_source(c, ref; dc = polarity * 2V)
    VB = voltage_source(b, ref; dc = polarity * 0.65V, ac = 1V)
    Q = make_device(c, b, ref)
end

@circuit JFETBias(; make_device = njfet, polarity = 1) begin
    ref = ground()
    d = node()
    g = node()
    VD = voltage_source(d, ref; dc = polarity * 2V)
    VG = voltage_source(g, ref; dc = polarity * 0.4V, ac = 1V)
    J = make_device(d, g, ref)
end

@circuit PowerBias(; make_device = power_nmos, polarity = 1, drain_bias = -0.65V, gate_bias = 0V) begin
    ref = ground()
    d = node()
    g = node()
    VD = voltage_source(d, ref; dc = polarity * drain_bias)
    VG = voltage_source(g, ref; dc = polarity * gate_bias, ac = 1V)
    M = make_device(d, g, ref)
end

@testset "Phase 1 semiconductors" begin
    model = GummelPoonBJT(base_resistance = 10Ω, cbe_zero_bias = 3pF, cbc_zero_bias = 1pF)
    n = BipolarMirror(make_device = (c, b, e) -> npn(c, b, e; model))
    p = BipolarMirror(make_device = (c, b, e) -> pnp(c, b, e; model), polarity = -1)
    opn, opp = operating_point(n), operating_point(p)
    for branch in (:collector, :base, :emitter)
        @test current(opn, :Q, branch) ≈ -current(opp, :Q, branch)
    end
    @test region(opp, :Q) == ForwardActive
    @test power(opn, :Q) ≈ power(opp, :Q)
    ac = small_signal(p, [1MHz]; source = :VB)
    @test current(ac, :Q, :base) ≈ -current(ac, :VB)

    for (device, polarity) in ((njfet, 1), (pjfet, -1))
        circuit = JFETBias(make_device = device, polarity = polarity)
        op = operating_point(circuit)
        @test polarity * only(current(op, :J)) > 1mA
        @test only(current(op, "J.gate_source")) > 0A
        @test only(current(op, "J.gate_drain")) < 0A
        @test only(charge(op, "J.gate_drain")) < 0C
        ac = small_signal(circuit, [1MHz]; source = :VG)
        @test !iszero(imag(only(current(ac, :VG))))
        serialized = serialize_circuit(circuit)
        @test serialize_circuit(deserialize_circuit(serialized)) == serialized
    end

    for (device, polarity) in ((power_nmos, 1), (power_pmos, -1))
        off = operating_point(PowerBias(make_device = device, polarity = polarity))
        @test only(current(off, "M.body_diode")) > 0A
        @test iszero(only(current(off, :M)))
        @test only(charge(off, "M.body_diode")) > 0C
        on = operating_point(PowerBias(make_device = device, polarity = polarity, drain_bias = 2V, gate_bias = 5V))
        @test polarity * only(current(on, :M)) > 1A
    end
end
