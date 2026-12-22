@testset "Analog blocks" begin
    function dc_voltages(block, drive, outputs; load=nothing)
        b = Amber.CircuitBuilder(:block_test)
        ground = Amber.ground!(b)
        input_nodes = [Amber.node!(b, Symbol(:input_, i)) for i in eachindex(drive)]
        output_names = [Symbol(:output_, i) for i in 1:outputs]
        output_nodes = [Amber.node!(b, name) for name in output_names]
        for (node, value) in zip(input_nodes, drive)
            Amber.add!(b, Amber.voltage_source(node, ground; dc=value))
        end
        Amber.add!(b, block; inputs=input_nodes, outputs=output_nodes, ground, name=:stage)
        if !isnothing(load)
            for node in output_nodes
                Amber.add!(b, Amber.resistor(node, ground; value=load))
            end
        end
        op = Amber.operating_point(Amber.finish(b))
        return [Amber.ustrip(Amber.V, only(Amber.voltage(op, name))) for name in output_names]
    end

    @test dc_voltages(Conductance(2.0), [3.0], 1; load=1.0) ≈ [2.0]
    @test dc_voltages(DifferentialSynapse(2.0, 1.0), [-3.0], 1; load=1.0) ≈ [-3.0]
    @test dc_voltages(PassiveCrossbar([1.0 2.0]), [2.0, 3.0], 1; load=1.0) ≈ [2.0]
    sparse = SparseCrossbar(2, 1, [(1, 1, 1.0), (2, 1, 2.0)])
    @test dc_voltages(sparse, [2.0, 3.0], 1; load=1.0) ≈ [2.0]
    @test dc_voltages(ResistiveMixer([1.0, 2.0]), [1.0, 4.0], 1) ≈ [3.0]
    programmable = ProgrammableCrossbar(ones(1, 1); bounds=(0.5, 2.0),
        writer=PulseWrite(0.1, 2.0), requested=fill(3.0, 1, 1))
    @test dc_voltages(programmable, [2.1], 1; load=1.0) ≈ [1.1]
    @test dc_voltages(Rectifier(; threshold=0.5), [0.6], 1) ≈ [0.1]
    @test dc_voltages(SoftRectifier(; scale=0.1), [1000.0], 1) ≈ [1000.0]
    @test dc_voltages(SchmittTrigger(0, 1), [2.0], 1) ≈ [1.0]
    @test dc_voltages(SchmittTrigger(-1, 1; initial=true), [0.5], 1) ≈ [1.0]
    @test dc_voltages(SchmittTrigger(0, 1; initial=true), [-1.0], 1) ≈ [0.0] atol=1e-12
    @test dc_voltages(DifferentialEncoder(; common_mode=1.0), [2.0], 2) ≈ [2.0, 0.0]
    @test dc_voltages(Amplifier(2; bandwidth=10), [1.0], 1) ≈ [2.0]
    @test dc_voltages(VoltageSum([2.0, -3.0]), [3.0, 1.0], 1) ≈ [3.0]
end
