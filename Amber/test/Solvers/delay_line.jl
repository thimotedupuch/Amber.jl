using Amber, Test

@circuit DelayLineFixture() begin
    gnd = ground()
    source = node()
    input = node()
    output = node()
    drive = voltage_source(source, gnd; ac = 1V, waveform = Step(low = 0V, high = 1V, at = 2ns))
    series = resistor(source, input; value = 50Ω)
    line = ideal_transmission_line(input, gnd, output, gnd; impedance = 50Ω, delay = 5ns)
    termination = resistor(output, gnd; value = 50Ω)
end

@testset "Ideal lossless transmission line" begin
    matched = compile(DelayLineFixture())
    grid = [0, 50e6, 100e6, 200e6]
    ac = small_signal(matched, grid)
    @test voltage(ac, :output) ./ V ≈ 0.5 .* cispi.(-2 .* grid .* 5e-9)
    @test voltage(ac, :input) ./ V ≈ fill(0.5, length(grid))
    restored = deserialize_circuit(serialize_circuit(DelayLineFixture()))
    @test voltage(small_signal(restored, grid), :output) ≈ voltage(ac, :output)

    biased = with_parameters(matched, "drive.dc" => 1V)
    @test only(voltage(operating_point(biased), :output)) ≈ 0.5V


    for (adaptive, method) in ((false, :bdf2), (true, :trapezoidal))
        tr = transient(matched, 0ns => 18ns; adaptive, method, max_step = 10ns, saveat = 1ns)
        out = voltage(tr, :output) ./ V
        @test maximum(abs, out[1:7]) < 1e-8
        @test out[8:end] ≈ fill(0.5, length(out) - 7)
        @test maximum(tr.stats[:accepted_step_sizes]) <= 5e-9 + eps(18e-9)
    end

    nearly_open = with_parameters(matched, "termination.value" => 1e9Ω)
    tr = transient(nearly_open, 0ns => 18ns; adaptive = false, max_step = 1ns, saveat = 1ns)
    input = voltage(tr, :input) ./ V
    output = voltage(tr, :output) ./ V
    @test input[12] ≈ 0.5
    @test input[13] ≈ 1.0 atol = 1e-7
    @test output[8] ≈ 1.0 atol = 1e-7

    @test_throws ArgumentError ideal_transmission_line(:input, :output, :gnd; impedance = 0, delay = 1)
    @test_throws ArgumentError ideal_transmission_line(:input, :output, :gnd; impedance = 50, delay = Inf)
end
