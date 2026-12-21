@testset "Analog blocks" begin
    @test Conductance(2.0)(3.0, 1.0) == 4.0
    @test DifferentialSynapse(2.0, 1.0)(-3.0) == -3.0
    @test PassiveCrossbar([1.0 2.0])([2.0, 3.0], [1.0]) == [5.0]
    @test SparseCrossbar(2, 1, [(1, 1, 1.0), (2, 1, 2.0)])([2.0, 3.0], [1.0]) == [5.0]
    @test ResistiveMixer([1.0, 2.0])([1.0, 4.0]) == 3.0
    programmable = ProgrammableCrossbar(ones(1, 1); bounds=(0.5, 2.0), writer=PulseWrite(0.1, 2.0))
    @test programmable(fill(3.0, 1, 1)).params.G ≈ fill(1.1, 1, 1)
    @test Rectifier(; threshold=0.5)([-1.0, 0.6]) ≈ [0.0, 0.1]
    @test isfinite(SoftRectifier(; scale=0.1)(1000))
    @test SchmittTrigger(0, 1; initial=true)(0.5)
    @test !SchmittTrigger(0, 1; initial=true)(0)
    @test DifferentialEncoder(; common_mode=1.0)(2.0) == (2.0, 0.0)
    @test Amplifier(2; bandwidth=10)(1; frequency=10) ≈ 1-im
    @test sum(SoftmaxCurrent(2; total_current=3.0, thermal_voltage=0.025)([1000.0, 999.0])) ≈ 3.0
    @test WinnerTakeAll(3; bias_current=2)([1, 2, 2]) == [0, 1, 1]
    @test AnalogGate(; on_conductance=2, off_conductance=0)(3, 1) == 6
    @test SampleAndHold(1; initial_voltage=0.2)(3, false) == 0.2
    @test GatedIntegrator(1)(0, 2, 1; leak_control=1) == 1
    @test DiffusionLayer([(1, 2)]; conductances=[1.0], capacitances=[1.0, 1.0])([1.0, 0.0], 1.0) ≈ [2/3, 1/3]
    @test AnalogConv1D([2, -1]; stride=2, padding=1)([3, 4, 5]) == [-3, 3]
    @test AnalogConv2D(ones(2, 2))([1 2; 3 4]) == fill(10.0, 1, 1)
    @test AnalogPooling((2, 2))([1 2; 3 4]) == fill(2.5, 1, 1)

    b = Amber.CircuitBuilder(:block_test)
    g = Amber.ground!(b)
    vin, vmid, vout = map(name -> Amber.node!(b, name), (:vin, :vmid, :vout))
    Amber.add!(b, Amber.voltage_source(vin, g; dc=2.0))
    Amplifier(3.0).build(b, [vin], [vmid], g, :amp)
    ResistiveMixer([1.0, 1.0]).build(b, [vin, vmid], [vout], g, :mixer)
    op = Amber.operating_point(Amber.finish(b))
    @test Amber.ustrip(Amber.V, only(Amber.voltage(op, :vout))) ≈ 4.0
end
