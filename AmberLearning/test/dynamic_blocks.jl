@testset "Dynamic analog blocks" begin
    @test Integrator(2; initial_voltage=1)(2; dt=0.5) == 1.5
    @test LeakyIntegrator(1, 1)(1; dt=1) == 0.5
    @test RCBank([1, 2])(1; dt=1).output ≈ [0.5, 1/3]
    @test RCCascade([1, 1])(1; dt=1).output ≈ [0.5, 0.25]
    @test RCCascade([1, 1]; buffered=false)(1; dt=1).output ≈ [0.4, 0.2]
    @test Resonator(1, 1, 1)(1; dt=1).output ≈ [1/3]
    @test ResonatorBank([(1, 1, 1), (2, 1, 1)])(1; dt=1).output ≈ [1/3, 1/4]
    @test CoupledSSM([1, 1], [-1 1; 0 -1])([0, 1]; dt=1).output ≈ [0.25, 0.5]
    @test DiagonalSSM([1])(1; dt=1).state ≈ [0.5]
    @test CascadeSSM([1, 1])(1; dt=1).output ≈ [0.5, 0.25]
    @test length(ResonantSSM([(1, 0.1)])(1; dt=0.1).state) == 2
    @test NonlinearSSM(1, identity)(2; dt=0.5).state == [1]
    @test GatedSSM(1, _ -> 0.5)(2; dt=1).state ≈ [-expm1(-1)]
    @test_throws ArgumentError Integrator(0)
    @test_throws DimensionMismatch RCBank([1])(ones(2); dt=1)
end

@testset "Equilibrium, oscillators and reservoirs" begin
    @test EquilibriumLayer(x -> 2x; readout=abs)(-1) == 2
    @test HopfieldLayer([0 1; 1 0]; activation=sign)([1, 0]) == [0, 0]
    memory = AssociativeMemory(reshape([1, -1, 1], 3, 1))
    @test memory([0, -1, 1]) == [1, -1, 1]
    @test EnergyBasedLayer(identity; energy=x -> sum(abs2, x))([2]).energy == 4
    oscillator = Oscillator(; frequency=1, amplitude=2)
    @test oscillator(0.25) ≈ 2
    pair = CoupledOscillators([oscillator, oscillator], [0 1; 1 0])
    @test pair(; dt=0.25).output ≈ [2, 2]
    @test SynchronizationLayer(pair)(; dt=0.25).output ≈ 1
    @test PhaseDetector(; gain=2)(π/2, 0) ≈ 2
    @test RCReservoir(RCBank([1, 2]); readout=sum)(1; dt=1).output ≈ 5/6
end

@testset "Spiking and noise" begin
    @test IntegrateAndFire(1)(2; dt=0.5) == (; spike=true, state=0)
    lif = LeakyIntegrateAndFire(1, 1)
    @test lif(0; dt=1, state=0.5).state ≈ 0.5exp(-1)
    adaptive = AdaptiveLIF(lif; adaptation=(; increment=0.5, time_constant=1))
    @test adaptive(4; dt=1).state.offset == 0.5
    @test ExcitatorySynapse(; conductance=2, reversal=1)(1, 0.5) == 1
    @test InhibitorySynapse(; conductance=2, reversal=0)(1, 0.5) == -1
    @test SynapticFilter(; time_constant=1)(0; dt=1, state=1) ≈ exp(-1)
    refractory = Refractory(1)
    @test refractory(true; dt=0.2, state=0.5) == (; spike=false, state=0.3)
    @test SpikeDecoder(; window=1)(SpikeEncoder()(4)) == 4
    @test SpikeDecoder(; window=1, encoding=:latency)(SpikeEncoder(; encoding=:latency)(0.25)) == 0.25
    noise = ThermalNoise(; resistance=1000, temperature=300, bandwidth=10000)
    @test noise.params.rms ≈ sqrt(4 * 1.380649e-23 * 300 * 1000 * 10000)
    @test size(noise(5)) == (5,)
end

@testset "Electrical dynamic blocks" begin
    function measured_dc(block, expected_input; current_drive=false)
        builder = Amber.CircuitBuilder(:dynamic_test)
        ground = Amber.ground!(builder)
        input = Amber.node!(builder, :input)
        outputs = [Amber.node!(builder, Symbol(:out, i)) for i in 1:block.params.noutputs]
        source = current_drive ? Amber.current_source(ground, input; dc=expected_input) :
            Amber.voltage_source(input, ground; dc=expected_input)
        Amber.add!(builder, source; name=:drive)
        block.build(builder, [input], outputs, ground, :block)
        op = Amber.operating_point(Amber.finish(builder))
        return [Amber.ustrip(Amber.V, only(Amber.voltage(op, Symbol(:out, i)))) for i in eachindex(outputs)]
    end
    @test measured_dc(LeakyIntegrator(2, 1), 0.5; current_drive=true) ≈ [1]
    @test measured_dc(RCCascade([1, 2]), 0.5) ≈ [0.5, 0.5]
    @test measured_dc(Resonator(1, 1, 1), 0.5) ≈ [0.5]
    @test measured_dc(AnalogStateSpace([1], reshape([-2], 1, 1), reshape([1], 1, 1),
        reshape([1], 1, 1), reshape([2], 1, 1)), 1.0) ≈ [2.5]
end
