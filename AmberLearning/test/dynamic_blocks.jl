@testset "Electrical dynamic blocks" begin
    function measured_dc(block, expected_input; current_drive=false)
        builder = Amber.CircuitBuilder(:dynamic_test)
        ground = Amber.ground!(builder)
        inputs = [Amber.node!(builder, Symbol(:in, i)) for i in eachindex(expected_input)]
        outputs = [Amber.node!(builder, Symbol(:out, i)) for i in 1:block.params.noutputs]
        for (i, input) in enumerate(inputs)
            source = current_drive ? Amber.current_source(ground, input; dc=expected_input[i]) :
                Amber.voltage_source(input, ground; dc=expected_input[i])
            Amber.add!(builder, source; name=Symbol(:drive, i))
        end
        Amber.add!(builder, block; inputs, outputs, ground, name=:block)
        op = Amber.operating_point(Amber.finish(builder))
        return [Amber.ustrip(Amber.V, only(Amber.voltage(op, Symbol(:out, i)))) for i in eachindex(outputs)]
    end
    @test measured_dc(LeakyIntegrator(2, 1), [0.5]; current_drive=true) ≈ [1]
    @test measured_dc(RCBank([1, 2]), [0.5]) ≈ [0.5, 0.5]
    @test measured_dc(RCCascade([1, 2]), [0.5]) ≈ [0.5, 0.5]
    @test measured_dc(Resonator(1, 1, 1), [0.5]) ≈ [0.5]
    @test measured_dc(AnalogStateSpace([1], reshape([-2], 1, 1), reshape([1], 1, 1),
        reshape([1], 1, 1), reshape([2], 1, 1)), [1.0]) ≈ [2.5]
    @test measured_dc(GatedSSM(1, _ -> 0.5), [2.0]) ≈ [1]
    @test measured_dc(PhaseDetector(; gain=2), [π/2, 0]) ≈ [2]
    @test measured_dc(EquilibriumLayer(RCBank([1])), [2.0]) ≈ [2]
    @test measured_dc(HopfieldLayer(zeros(1, 1)), [0.3]) ≈ [tanh(0.3)]
    noise = ThermalNoise(; resistance=1000, temperature=300, bandwidth=10000)
    @test measured_dc(noise, Float64[]) ≈ [0]
    for block in (Integrator(1), ResonatorBank([(1, 1, 1)]), IntegrateAndFire(1),
        LeakyIntegrateAndFire(1, 1), AdaptiveLIF(IntegrateAndFire(1);
            adaptation=(; increment=0.1, time_constant=0.5)),
        Oscillator(; frequency=1), CoupledOscillators([Oscillator(; frequency=1)], zeros(1, 1)),
        SpikeEncoder(), SpikeDecoder(; window=1), Refractory(1))
        @test Amber.compile(compose_electrical(block)) isa Amber.AbstractCompiledCircuit
    end
end

@testset "Refractory transient" begin
    builder = Amber.CircuitBuilder(:refractory)
    ground = Amber.ground!(builder)
    input, output = Amber.node!(builder, :vin), Amber.node!(builder, :vout)
    times = [0, 0.01, 0.011, 0.03, 0.031, 0.05, 0.051, 0.07, 0.071,
        0.15, 0.151, 0.17, 0.171, 0.18]
    drive = Amber.PWL(times, [0, 0, 1, 1, 0, 0, 1, 1, 0, 0, 1, 1, 0, 0])
    Amber.add!(builder, Amber.voltage_source(input, ground; waveform=drive))
    Amber.add!(builder, Refractory(0.1); inputs=[input], outputs=[output], ground, name=:lockout)
    result = Amber.transient(Amber.finish(builder), 0.0 => 0.18; max_step=0.0002, saveat=0.001)
    voltage = map(x -> Amber.ustrip(Amber.V, x), Amber.voltage(result, :vout))
    @test voltage[21] > 0.9
    @test voltage[61] < 0.1
    @test voltage[161] > 0.9
end
