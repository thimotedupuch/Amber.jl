@testset "Circuit-only block contract" begin
    rc = RCBank([1.0])
    oscillators = CoupledOscillators([Oscillator(frequency=1.0)], zeros(1,1))
    blocks = Any[
        Crossbar([1.0;;];realization=:differential), Bias(0.1), PowerRail(5.0),
        Reference(0.0), BiasNetwork([Bias(0.1),Bias(0.2)]),
        DifferentialPair(bias_current=1e-3,thermal_voltage=0.025),
        SaturatingAmplifier(gain=2,rails=(-1,1)), Threshold(0.5), DeadZone(-1,1),
        FullWaveRectifier(), VoltageFollower(), LevelShifter(1.0), Clamp(-1,1),
        CurrentSum(2), Splitter(2), SampleAndHold(1e-6),
        DiagonalSSM([1.0]), CascadeSSM([1.0]), CoupledSSM([1.0],[-1.0;;]),
        ResonantSSM([(1.0,0.1)]), NonlinearSSM(1,tanh),
        ResistiveGrid((2,2); conductance=1.0,capacitance=1.0),
        DifferenceOfGaussians(rc,RCBank([2.0])),
        AnalogGraphLayer([(1,2)];synapses=[Transconductance(0.1)],
                         states=[LeakyIntegrator(1,1),LeakyIntegrator(1,1)]),
        EnergyBasedLayer(rc;energy=:capacitive), AssociativeMemory([1.0;-1.0;;]),
        ExcitatorySynapse(conductance=0.1,reversal=1.0),
        InhibitorySynapse(conductance=0.1,reversal=-1.0), SynapticFilter(time_constant=1.0),
        SynchronizationLayer(oscillators;readout=Amplifier(1.0)), Reservoir(rc),
        RCReservoir(rc), RLCReservoir(Resonator(1,1,1)),
        NonlinearReservoir(rc;activation=Rectifier()), OscillatorReservoir(oscillators)
    ]
    for block in blocks
        @testset "$(block.kind)" begin
            @test block isa AnalogBlock && !applicable(block,1.0)
            output = ports(block).output
            circuit = output.quantity === :current ?
                Sequential(block,ArrayBlock(Transimpedance(1000.0),output.channels)) : block
            design = amber_circuit(circuit)
            @test !isempty(design.root_ir.primitives)
            @test Amber.compile(design) isa Amber.AbstractCompiledCircuit
        end
    end
end
