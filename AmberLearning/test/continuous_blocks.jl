@testset "Continuous signal-processing blocks" begin
    scalar(x) = reshape([x],1,1)
    W = scalar(1.0)
    Z = scalar(0.0)
    temporal = reshape([1.0,0.5],1,1,2)
    oscillator = QuadratureOscillator(;frequency=10)
    biquad = Biquad([1,0,0],[1,1,1])
    blocks = AnalogBlock[
        RecurrentCell(W,Z), GRUCell(), LSTMCell(), ForgetGate(), UpdateGate(), ResetGate(),
        LiquidCell(), LiquidNetwork(W,Z), ContinuousTimeRNN(W,Z), SelectiveSSM(),
        SelectiveReadout(), VariableTimeConstant(1), VariableDamping(1), TunableResonator(1),
        ComplexSSM(-W,W,W,Z), MIMOSSM([1],-W,W,W,Z),
        LowRankSSM([1],[-1],Z,Z,W,W,Z), StateMixer(W), MultiscaleSSM([1,2]),
        DelayLine(0.01), TappedDelayLine([0,0.01]), AnalogFIR([1,0.5]),
        AnalogIIR([1],[1,-0.5]), CausalConv1D(temporal), DilatedConv1D(temporal),
        DepthwiseConv([1.0 0.5]), PointwiseConv(W), SeparableConv([1.0 0.5],W),
        TemporalConv(temporal,[0,0.01]), FilterBank([biquad]), biquad, oscillator,
        IQMixer(), IQDemodulator(10), EnvelopeDetector(), PhaseShifter(10), AllPassFilter(1),
        BandPassBank([1,2]), SpectralProjection([biquad],W), SpectralMixer(W), WaveletBank(10,[1,2]),
        LockInAmplifier(10), TimeEncoding([1,2]), SinusoidalEncoding([1,2]),
        RotaryEmbedding([1,2]), PhaseEncoding(), DelayEncoding([0,0.01]), QuadratureRotation(),
    ]
    for block in blocks
        @testset "$(block.kind)" begin
            @test Amber.compile(compose_electrical(block)) isa Amber.AbstractCompiledCircuit
        end
    end

    function measure(block, input_voltages)
        builder = Amber.CircuitBuilder(:continuous)
        ground = Amber.ground!(builder)
        inputs = [Amber.node!(builder,Symbol(:in,i)) for i in eachindex(input_voltages)]
        outputs = [Amber.node!(builder,Symbol(:out,i)) for i in 1:block.params.noutputs]
        for (i,input) in enumerate(inputs)
            Amber.add!(builder,Amber.voltage_source(input,ground;dc=input_voltages[i]);
                name=Symbol(:input_,i))
        end
        Amber.add!(builder,block; inputs,outputs,ground,name=:block)
        result = Amber.operating_point(Amber.finish(builder))
        return [Amber.ustrip(Amber.V,only(Amber.voltage(result,Symbol(:out,i)))) for i in eachindex(outputs)]
    end
    @test measure(RecurrentCell(W,Z),[0.3]) ≈ [tanh(0.3)]
    @test measure(VariableTimeConstant(1),[2,0]) ≈ [2]
    @test measure(SelectiveReadout(),[2,0]) ≈ [1]
    @test measure(SelectiveSSM(),[2,0]) ≈ [4/3]
    @test measure(AnalogFIR([1,0.5]),[1]) ≈ [1.5]
    @test measure(AnalogIIR([1],[1,-0.5]),[1]) ≈ [2]
    @test measure(biquad,[2]) ≈ [2]
    @test measure(LowRankSSM([1],[-2],W,W,W,W,Z),[2]) ≈ [2]
    @test measure(IQMixer(),[2,1,0.5,0.25]) ≈ [0.75]
    @test measure(QuadratureRotation(),[1,0,π/2]) ≈ [0,1] atol=1e-10
end

@testset "Transmission line delay transient" begin
    builder = Amber.CircuitBuilder(:delays)
    ground = Amber.ground!(builder)
    input, output = Amber.node!(builder,:vin), Amber.node!(builder,:vout)
    drive = Amber.PWL([0,0.01,0.011,0.06],[0,0,1,1])
    Amber.add!(builder,Amber.voltage_source(input,ground;waveform=drive))
    Amber.add!(builder,DelayLine(0.02);inputs=[input],outputs=[output],ground,name=:delay)
    result = Amber.transient(Amber.finish(builder),0.0=>0.06;max_step=0.0005,saveat=0.001)
    values = map(x->Amber.ustrip(Amber.V,x),Amber.voltage(result,:vout))
    @test values[21] ≈ 0
    @test values[41] ≈ 1
end
