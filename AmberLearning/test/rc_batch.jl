function reference_rc(block, scale, amplitude, dt, steps)
    b = Amber.CircuitBuilder(:ReferenceRC)
    ground = Amber.ground!(b)
    input = Amber.node!(b, :input)
    waveform = Amber.Sine(; frequency = 250.0, amplitude)
    Amber.add!(b, Amber.voltage_source(input, ground; waveform))
    varied = BufferedRC(; stages = block.stages, resistance = block.resistance * scale,
        capacitance = block.capacitance)
    instantiate!(b, varied; name = :delay, input, ground)
    trace = Amber.transient(Amber.finish(b), 0.0 => steps * dt;
        initial = :discharged, adaptive = false, method = :trapezoidal,
        max_step = dt / 2, saveat = dt)
    return Amber.ustrip.(Amber.V, Amber.voltage(trace, :delay_delay2)[2:end])
end

@testset "Fixed-step buffered RC trajectories" begin
    block = BufferedRC()
    dt, steps = 2e-6, 1000
    amplitudes = [0.255, 0.263, 0.305]
    inputs = [a * sinpi(500 * t * dt) for a in amplitudes, t in 1:steps]
    scales = [0.85, 1.15]
    @test_throws ArgumentError rc_batch(block, 0, inputs, scales)
    @test_throws ArgumentError rc_batch(block, dt, inputs, [NaN])
    x, s = map(Reactant.to_rarray, (inputs, scales))
    predict = compile_rc_batch(block, dt, x, s)
    traces = Array(predict(x, s))
    @test size(traces) == (3, 2, steps)
    @test traces ≈ rc_batch(block, dt, inputs, scales)
    @test Array(predict(Reactant.to_rarray(-inputs), Reactant.to_rarray(reverse(scales)))) ≈
        -reverse(traces; dims = 2)
    for (i, a) in pairs(amplitudes), (j, scale) in pairs(scales)
        ref = reference_rc(block, scale, a, dt, steps)
        @test maximum(abs, traces[i, j, :] - ref) < 0.001
        @test (maximum(traces[i, j, :]) > 0.19) == (maximum(ref) > 0.19)
    end
end
