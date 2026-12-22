@testset "Physical spatial, normalization and gating blocks" begin
    function circuit(block, values; load=nothing)
        b = Amber.CircuitBuilder(:PhysicalBlock)
        g = Amber.ground!(b)
        ins = [Amber.node!(b, Symbol(:input_, i)) for i in eachindex(values)]
        outs = [Amber.node!(b, Symbol(:output_, i)) for i in 1:ports(block).output.channels]
        for (i, value) in enumerate(values)
            Amber.add!(b, Amber.voltage_source(ins[i], g; dc=value))
        end
        block.build(b, ins, outs, g, :block)
        if load !== nothing
            for node in outs
                Amber.add!(b, Amber.resistor(node, g; value=load))
            end
        end
        return Amber.finish(b)
    end
    dc(block, values; kwargs...) = begin
        op = Amber.operating_point(circuit(block, values; kwargs...))
        [Amber.ustrip(Amber.V, only(Amber.voltage(op, Symbol(:output_, i))))
            for i in 1:ports(block).output.channels]
    end

    @test dc(AnalogPooling(2; input_shape=4), [2.0, 4.0, 3.0, 7.0]) ≈ [3.0, 5.0]
    @test dc(AnalogPooling(2; input_shape=3, stride=1, mode=:max), [2.0, 1.0, 3.0]) ≈ [2.0, 3.0]
    difference = DifferenceOfGaussians(AnalogPooling(2; input_shape=2, mode=:max),
                                       AnalogPooling(2; input_shape=2))
    @test dc(difference, [4.0, 2.0]) ≈ [1.0]
    @test dc(DivisiveNormalization(2; epsilon=1.0), [2.0, 1.0]) ≈ [0.5, 0.25]
    @test dc(SoftmaxCurrent(2; total_current=0.003, thermal_voltage=1.0),
        [log(2.0), 0.0]; load=1000.0) ≈ [2.0, 1.0]
    @test dc(WinnerTakeAll(2; bias_current=0.002), [1.0, 0.0]; load=1000.0) ≈ [2.0, 0.0]
    @test dc(LateralInhibition([0.0 0.5; 1.0 0.0]), [2.0, 1.0]) ≈ [1.5, 0.0]
    @test dc(AutomaticGainControl(; target=1.0, attack=0.1, release=0.2), [-2.0]) ≈ [-1.0]

    @test dc(AnalogMultiplier(; scale=2), [2.0, 3.0]) ≈ [12.0]
    @test dc(AnalogGate(; on_conductance=1.0, off_conductance=0.0), [2.0, 1.0]; load=1.0) ≈ [1.0]
    switch = AnalogGate(on_conductance=3.0, off_conductance=1.0)
    @test dc(switch, [2.0, -1.0]; load=1.0) ≈ [1.0]
    @test dc(switch, [2.0, 1.0]; load=1.0) ≈ [1.5]
    @test dc(VoltageControlledConductance(v -> v^2), [2.0, 1.0]; load=1.0) ≈ [1.0]
    @test dc(GatedIntegrator(1e-3), [2.0, 1.0, 3.0]) ≈ [0.5]

    diffusion = DiffusionLayer([(1, 2)]; conductances=[1.0], capacitances=[1.0, 1.0],
                              initial_voltages=[1.0, 0.0])
    result = Amber.transient(circuit(diffusion, []), 0.0 => 1.0;
        initial=:discharged, method=:bdf1, adaptive=false, max_step=1.0)
    @test Amber.ustrip(Amber.V, last(Amber.voltage(result, :output_1))) ≈ 2/3
    @test Amber.ustrip(Amber.V, last(Amber.voltage(result, :output_2))) ≈ 1/3

    graph = AnalogGraphLayer([(1, 2)]; synapses=[Transconductance(1.0)],
        states=[LeakyIntegrator(1.0, 1.0; initial_voltage=1.0), LeakyIntegrator(1.0, 1.0)])
    graph_trace = Amber.transient(circuit(graph, []), 0.0 => 1.0;
        initial=:discharged, method=:bdf1, adaptive=false, max_step=1.0)
    @test Amber.ustrip(Amber.V, last(Amber.voltage(graph_trace, :output_1))) ≈ 0.5
    @test Amber.ustrip(Amber.V, last(Amber.voltage(graph_trace, :output_2))) ≈ 0.25
end
