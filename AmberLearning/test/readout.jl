@testset "Loaded readout blocks" begin
    @test_throws ArgumentError Transimpedance(0)
    b = Amber.CircuitBuilder(:Readout)
    g = Amber.ground!(b)
    vin, sense, clock = Amber.node!(b, :vin), Amber.node!(b, :sense), Amber.node!(b, :clock)
    pulse(duty) = Amber.Pulse(frequency = 1e3, duty_cycle = duty, delay = 1e-5, rise = 1e-6, fall = 1e-6)
    Amber.add!(b, Amber.voltage_source(vin, g; waveform = pulse(0.5)); name = :drive)
    Amber.add!(b, Amber.voltage_source(clock, g; waveform = pulse(0.25)); name = :sample)
    Amber.add!(b, Amber.resistor(vin, sense; value = 2e3); name = :source_resistor)
    tia = instantiate!(b, Transimpedance(1e3); name = :tia, input = sense, ground = g)
    held = instantiate!(b, SampleHold(); name = :held, input = tia.output, clock, ground = g)
    total = instantiate!(b, AnalogSum(); name = :total, left = held.output, right = tia.output, ground = g)
    Amber.add!(b, Amber.resistor(total.output, g; value = 1e3); name = :load)
    design = Amber.finish(b)
    @test isempty(Amber.check(design))
    trace = Amber.transient(design, 0.0 => 8e-4; max_step = 1e-6, adaptive = false)
    i = searchsortedfirst(trace.axis, 2e-4)
    @test Amber.observation(trace, :tia)[i] ≈ 0.5 * Amber.V
    @test Amber.observation(trace, :total)[i] ≈ Amber.V * 1.0 rtol = 1e-4
    @test abs(Amber.observation(trace, :tia)[end]) < 1e-6 * Amber.V
    @test Amber.observation(trace, :held)[end] ≈ 0.5 * Amber.V rtol = 1e-4
    @test Amber.observation(trace, :total)[end] ≈ 0.5 * Amber.V rtol = 1e-4
end
