using AmberLearning, Test, LuxCore, Random
import Amber

@testset "Physical ports and functional networks" begin
    src = Port(:source; impedance=100, amplitude=2, bandwidth=100)
    dst = Port(:sink; impedance=500, amplitude=1, bandwidth=50)
    @test check_connection(src,dst) == [:amplitude,:bandwidth,:loading]
    @test AmberLearning.Buffer in adapters(src,dst)
    @test Transimpedance in adapters(Transconductance(2),Amplifier(1))
    @test isempty(check_connection(Transconductance(2),Transimpedance(3)))
    @test_throws ArgumentError Port(:bad; impedance=-1)
    @test ports(RCBank([1.,2.];resistance=1.)).output.channels == 2
    @test ports(PassiveCrossbar(ones(2,3))).input.channels == 3
    @test Sequential(Amplifier(2),Rectifier())(-3.) == 0
    @test Sequential(DifferentialEncoder(common_mode=1), DifferentialDecoder())(0.5) ≈ 0.5
    @test Parallel(Amplifier(2),Amplifier(3))(2.) == (4.,6.)
    @test Feedback(Amplifier(2),Amplifier(0.25))(3.) ≈ 4.
    @test Residual(Amplifier(2))(2.) == 6.
    @test ArrayBlock(Amplifier(3),(2,2))(ones(2,2)) == fill(3.,2,2)
    @test compose_functional((sin,cos))(1.) == cos(sin(1.))
    @test_throws DimensionMismatch Sequential(Splitter(2),Amplifier(3))
    @test_throws ArgumentError Sequential(identity;mode=:invalid)
    chain = Network((last=Amplifier(3),first=Amplifier(2)),
        (first=(:in,)=>(:mid,),last=(:mid,)=>(:out,)); ports=(inputs=(:in,),outputs=(:out,)))
    @test chain(1.) == 6.
    @test Amber.compile(compose_electrical(chain)) !== nothing
end

@testset "Electrical composition" begin
    function dc(model, x, parameter)
        layer = AmberLayer(compose_electrical(model); trainable=(p=parameter,),
            inputs=(vin="Drive_1.dc",), outputs=(Amber.voltage(:output_1),), parallel=false)
        ps,st = LuxCore.setup(Random.Xoshiro(1),layer)
        only(first(layer(reshape([x],1,1),ps,st)))
    end
    @test dc(Sequential(Transconductance(0.002),Transimpedance(1000.)),1.,"stage_1.gm") ≈ 2.
    @test dc(Feedback(Amplifier(2),Amplifier(0.25)),3.,"stage_forward.gain") ≈ 4.
    @test dc(Residual(Amplifier(2)),2.,"stage_stage.gain") ≈ 6.
    m = DifferentialCrossbar(fill(0.002,1,1),fill(0.001,1,1))
    @test dc(m,0.5,"stage_R1.value") ≈ compose_functional(m)(0.5)
    loaded = Sequential(AmberLearning.Buffer(output_impedance=1000.),
                        AmberLearning.Buffer(input_impedance=1000.))
    @test loaded(1.) == 1.
    @test dc(loaded,1.,"stage_1_out.value") ≈ 0.5
end
