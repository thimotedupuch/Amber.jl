@testset "Physical timing, memory, plasticity and noise" begin
    function physical_circuit(block, drive=(); load=nothing)
        b = Amber.CircuitBuilder(:physical_memory_test)
        ground = Amber.ground!(b)
        inputs = [Amber.node!(b, Symbol(:input_, i)) for i in eachindex(drive)]
        outputs = [Amber.node!(b, Symbol(:output_, i)) for i in 1:ports(block).output.channels]
        for (i, (node, value)) in enumerate(zip(inputs, drive))
            source = value isa Number ? Amber.voltage_source(node, ground; dc=value) :
                     Amber.voltage_source(node, ground; dc=value(0.0), waveform=value)
            Amber.add!(b, source; name=Symbol(:drive_, i))
        end
        Amber.add!(b, block; inputs, outputs, ground, name=:stage)
        if !isnothing(load)
            for (i, node) in enumerate(outputs)
                Amber.add!(b, Amber.resistor(node, ground; value=load); name=Symbol(:load_, i))
            end
        end
        return Amber.finish(b)
    end
    dc(c, i=1) = Amber.ustrip(Amber.V, only(Amber.voltage(Amber.operating_point(c), Symbol(:output_, i))))
    final_voltage(tr, i=1) = Amber.ustrip(Amber.V, last(Amber.voltage(tr, Symbol(:output_, i))))

    clock = NonOverlappingClock(10; dead_time=0.01)
    trace = Amber.transient(physical_circuit(clock), 0.0 => 0.06; adaptive=false, max_step=0.01, method=:bdf1)
    @test final_voltage(trace, 1) ≈ 0
    @test final_voltage(trace, 2) ≈ 1
    @test dc(physical_circuit(Reset(0.1; active=0, inactive=1))) ≈ 1

    cell = TrackAndHold(0.01)
    acquisition = Amber.transient(physical_circuit(cell, (2.0, 1.0)), 0.0 => 0.1;
                                  initial=:discharged, method=:bdf1, adaptive=false, max_step=0.01)
    @test final_voltage(acquisition) ≈ 2 atol=0.01
    sharing = Amber.transient(physical_circuit(ChargeSharing(0.01, 0.03; initial_voltages=(4, 0)), (1.0,)),
                              0.0 => 0.15; initial=:discharged, method=:bdf1, adaptive=false, max_step=0.01)
    @test final_voltage(sharing, 1) ≈ 1 atol=0.01
    @test final_voltage(sharing, 2) ≈ 1 atol=0.01
    controller = physical_circuit(ReadWriteController(), (1.0, 1.0))
    @test dc(controller, 1) ≈ 0
    @test dc(controller, 2) ≈ 1

    hebbian = physical_circuit(HebbianSynapse(; rate=0.5, decay=2), (2.0, 3.0))
    @test dc(hebbian, 1) ≈ 3
    @test dc(hebbian, 2) ≈ 1.5
    @test dc(physical_circuit(EligibilityTrace(0.1), (2.0, 3.0))) ≈ 6
    synapse = physical_circuit(MemristiveSynapse(1.0, 3.0), (3.0, 0.5); load=1.0)
    @test dc(synapse) ≈ 2

    noise = (; sigma=1.0, dt=0.01, duration=0.05, seed=4)
    function noise_observations()
        tr = Amber.transient(physical_circuit(NoiseSource(; noise...)), 0.0 => 0.05;
                             adaptive=false, max_step=0.01, method=:bdf1)
        return Amber.voltage(tr, :output_1)
    end
    @test noise_observations() == noise_observations()
    @test dc(physical_circuit(StochasticComparator(; width=0.1), (0.25, -0.25))) ≈ 0.5
    @test dc(physical_circuit(LangevinCell(x -> -2x), (2.0, 1.0))) ≈ 1.5
    anneal = Amber.transient(physical_circuit(AnnealingControl([0, 1], [3, 1])), 0.0 => 0.5;
                             adaptive=false, max_step=0.1, method=:bdf1)
    @test final_voltage(anneal) ≈ 2

    @testset "Circuit compilation" begin
        for (block, drives, load) in (
            (Clock(100.0), (), nothing),
            (PulseGenerator(0.01), (), nothing),
            (SwitchedCapacitor(0.01), (1.0, 0.0, 0.0), 1.0),
            (AnalogRegister(0.01), (1.0, 0.0, 0.0), nothing),
            (ShiftRegister(2, 0.01), (1.0, 0.0, 0.0), nothing),
            (MemoryBank(2, 0.01), (1.0, 0.0, 0.0), nothing),
            (EventDetector(-0.2, 0.2), (0.0,), nothing),
            (DynamicSynapse(0.01), (1.0,), nothing),
            (PlasticSynapse((pre, post, weight, t) -> pre * post - weight), (1.0, 1.0), nothing),
            (OjaSynapse(), (1.0, 1.0), nothing),
            (STDP(), (1.0, 1.0), nothing),
            (ShortTermDepression(0.01), (1.0,), nothing),
            (ShortTermFacilitation(0.01), (1.0,), nothing),
            (HomeostaticPlasticity(; target=1.0), (1.0, 1.0), nothing),
            (ShotNoise(; rate=10.0, charge=1e-6, dt=0.01, duration=0.05), (), 1.0),
            (NoiseMixer([0.3, 0.7]), (1.0, -1.0), nothing),
            (ProbabilisticBit(; dt=0.01, duration=0.05), (0.5,), nothing),
            (StochasticNeuron(0.02), (1.0, 0.0), nothing),
            (BoltzmannNetwork([0.0 0.1; 0.1 0.0]), (1.0, -1.0, 0.0, 0.0), nothing),
        )
            @test Amber.compile(physical_circuit(block, drives; load)) isa Amber.CompiledCircuit
        end
    end
end

@testset "Clocked temporal decimation" begin
    sampler = Decimator(sample_frequency=20.0,factor=2,capacitance=1e-5,
                        cutoff=500.,duty_cycle=0.2)
    b = Amber.CircuitBuilder(:acquisition)
    g = Amber.ground!(b)
    vin = Amber.node!(b,:vin)
    out = Amber.node!(b,:out)
    wave = Amber.PWL([0.,0.04,0.041,0.16],[0.,0.,1.,1.])
    Amber.add!(b,Amber.voltage_source(vin,g;waveform=wave))
    Amber.add!(b,sampler;inputs=[vin],outputs=[out],ground=g,name=:sampler)
    tr = Amber.transient(Amber.finish(b),0.0=>0.16;initial=:discharged,max_step=0.0005,saveat=0.01)
    v = Amber.ustrip.(Amber.V,Amber.voltage(tr,:out))
    @test abs(v[9]) < 0.001
    @test last(v) ≈ 1 atol=0.001
end
