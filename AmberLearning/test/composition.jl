using AmberLearning, Test, LuxCore, Random
import Amber

@testset "Physical ports and networks" begin
    src = Port(:source; impedance=100, amplitude=2, bandwidth=100)
    dst = Port(:sink; impedance=500, amplitude=1, bandwidth=50)
    @test check_connection(src,dst) == [:amplitude,:bandwidth,:loading]
    @test AmberLearning.Buffer in adapters(src,dst)
    @test Transimpedance in adapters(Transconductance(2),Amplifier(1))
    @test isempty(check_connection(Transconductance(2),Transimpedance(3)))
    @test_throws ArgumentError Port(:bad; impedance=-1)
    @test ports(RCBank([1.,2.];resistance=1.)).output.channels == 2
    @test ports(PassiveCrossbar(ones(2,3))).input.channels == 3
    @test !applicable(Amplifier(2),1.0)
    @test_throws ArgumentError ArrayBlock(Amplifier(2),2; shared=true)
    for block in (Parallel(Amplifier(2),Amplifier(3)), ArrayBlock(Amplifier(3),(2,2)),
                  Sequential(DifferentialEncoder(common_mode=1), DifferentialDecoder()))
        @test Amber.compile(amber_circuit(block)) !== nothing
    end
    @test_throws DimensionMismatch Sequential(Splitter(2),Amplifier(3))
    @test_throws ArgumentError Sequential(Amplifier(2);mode=:functional)
    chain = Network((last=Amplifier(3),first=Amplifier(2)),
        (first=(:in,)=>(:mid,),last=(:mid,)=>(:out,)); ports=(inputs=(:in,),outputs=(:out,)))
    @test Amber.compile(compose_electrical(chain)) !== nothing
end

@testset "Electrical composition" begin
    function dc(model, x, parameter)
        layer = AmberLayer(model; trainable=(p=parameter,),
            inputs=(vin="Drive_1.dc",), outputs=(Amber.voltage(:output_1),), parallel=false)
        ps,st = LuxCore.setup(Random.Xoshiro(1),layer)
        only(first(layer(reshape([x],1,1),ps,st)))
    end
    @test dc(Sequential(Transconductance(0.002),Transimpedance(1000.)),1.,"stage_1.gm") ≈ 2.
    @test dc(Feedback(Amplifier(2),Amplifier(0.25)),3.,"stage_forward.gain") ≈ 4.
    @test dc(Residual(Amplifier(2)),2.,"stage_stage.gain") ≈ 6.
    m = DifferentialCrossbar(fill(0.002,1,1),fill(0.001,1,1))
    @test dc(m,0.5,"stage_R1.value") ≈ 0.5
    loaded = Sequential(AmberLearning.Buffer(output_impedance=1000.),
                        AmberLearning.Buffer(input_impedance=1000.))
    @test dc(loaded,1.,"stage_1_out.value") ≈ 0.5
    mirrored = Sequential(Residual(CurrentMirror(ratio=2.0);summation=:current),Transimpedance(1000.0))
    @test dc(mirrored,0.001,"stage_2.transresistance") ≈ 3.0
end

@testset "Embedding into a user circuit" begin
    b = Amber.CircuitBuilder(:Bridge)
    g = Amber.ground!(b)
    vin, out = Amber.node!(b,:vin), Amber.node!(b,:out)
    Amber.add!(b,Amber.voltage_source(vin,g;dc=3.0))
    Amber.add!(b,Conductance(0.001); inputs=(vin,), outputs=(out,), ground=g, name=:top)
    Amber.add!(b,Amber.resistor(out,g;value=500.0))
    op = Amber.operating_point(Amber.finish(b))
    @test Amber.ustrip(Amber.V,only(Amber.voltage(op,:out))) ≈ 1.0
end
