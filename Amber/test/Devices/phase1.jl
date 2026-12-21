using Amber, Test

@testset "Phase 1 waveforms" begin
    w = PWL([(0s, 0mV), (1ms, 1000mV), (2ms, 0mV)])
    @test w(-1ms) == 0V
    @test w(0.5ms) ≈ 0.5V
    @test w(2ms) == 0V
    @test_throws ArgumentError PWL([0, 0], [1, 2])
    e = Exponential(low=0V, high=2V, rise_delay=1ms, rise_tau=1ms,
        fall_delay=3ms, fall_tau=2ms)
    @test e(1ms) == 0V
    @test e(2ms) ≈ 2(1-exp(-1)) * V
    @test e(5ms) ≈ 2(exp(-1)-exp(-4)) * V
    @test_throws ArgumentError Exponential(rise_tau=0)
end

@circuit Phase1Switch() begin
    g = ground(); drive = node(); load = node(); sense = node()
    voltage_source(drive, g; dc=1V)
    sensor = voltage_source(drive, sense)
    resistor(sense, g; value=100Ω)
    current_controlled_switch(sensor, drive, load; threshold=5mA, ron=10Ω)
    resistor(load, g; value=10Ω)
    off = node()
    current_controlled_switch(sensor, drive, off; threshold=20mA, roff=10kΩ)
    resistor(off, g; value=10Ω)
end

@circuit Phase1Comparator() begin
    g = ground(); input = node(); output = node(); expout = node()
    voltage_source(input, g; waveform=PWL([0, 1, 2, 3, 4, 5, 6],
        [0.5, 0.8, 0.8, 0.5, 0.2, 0.2, 0.5]))
    voltage_source(expout, g; waveform=Exponential(rise_delay=1.25, rise_tau=1))
    hysteretic_comparator(input, g, output, g; tau=0.05)
    resistor(output, g; value=1kΩ)
end

@testset "Phase 1 serialized devices" begin
    roundtrip(c) = deserialize_circuit(serialize_circuit(c))
    op = operating_point(roundtrip(Phase1Switch()))
    @test only(voltage(op, :load)) ≈ 0.5V
    @test only(voltage(op, :off)) ≈ (10 / 10010) * V
    result = transient(roundtrip(Phase1Comparator()), 0=>6;
        saveat=0.25, max_step=0.01, method=:bdf1, adaptive=false)
    at(node, time) = voltage(result, node)[findfirst(==(time), result.axis)]
    @test at(:output, 0.25) < 0.01V
    @test at(:output, 3.0) > 4.99V
    @test at(:output, 6.0) < 0.01V
    @test at(:expout, 1.25) == 0V
    @test at(:expout, 2.25) ≈ (1-exp(-1)) * V
end
