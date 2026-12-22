@testset "Physical architecture blocks" begin
    function output(block, drives; load=nothing)
        b = Amber.CircuitBuilder(:ArchitectureBlock)
        g = Amber.ground!(b)
        x = [Amber.node!(b,Symbol(:input_,i)) for i in eachindex(drives)]
        y = [Amber.node!(b,Symbol(:output_,i)) for i in 1:ports(block).output.channels]
        for (i,v) in enumerate(drives)
            Amber.add!(b,Amber.voltage_source(x[i],g;dc=v))
        end
        Amber.add!(b,block; inputs=x, outputs=y, ground=g, name=:architecture)
        if !isnothing(load)
            for node in y
                Amber.add!(b,Amber.resistor(node,g;value=load))
            end
        end
        result = Amber.operating_point(Amber.finish(b))
        return [Amber.ustrip(Amber.V,only(Amber.voltage(result,Symbol(:output_,i))))
            for i in eachindex(y)]
    end

    @test output(Sigmoid(), [0.0]) ≈ [0.5]
    @test output(SiLU(), [log(3.0)]) ≈ [0.75log(3.0)]
    @test output(GLU(2), [2.0,4.0,0.0,log(3.0)]) ≈ [1.0,3.0]
    @test output(SwiGLU(), [2.0,log(3.0)]) ≈ [1.5log(3.0)]
    @test output(GEGLU(), [2.0,0.0]) ≈ [0.0]
    @test output(HadamardProduct(2), [2.0,3.0,5.0,7.0]) ≈ [10.0,21.0]
    @test output(OuterProduct(2,2), [2.0,3.0,5.0,7.0]) ≈ [10.0,15.0,14.0,21.0]
    @test output(DotProduct(2), [2.0,3.0,5.0,7.0]) ≈ [31.0]
    @test output(Bilinear([1.0 0.0;0.0 -1.0]), [2.0,3.0,5.0,7.0]) ≈ [-11.0]
    @test output(MultiplicativeMixer([1.0,-1.0]), [2.0,3.0,5.0,7.0]) ≈ [-11.0]
    @test output(RMSDetector(2), [3.0,4.0]) ≈ [sqrt(12.5)]
    @test output(RMSNorm(2), [-1.0,1.0]) ≈ [-1.0,1.0]
    @test output(LayerNorm(3), [1.0,2.0,3.0]) ≈ [-sqrt(1.5),0.0,sqrt(1.5)] atol=1e-8
    @test output(GroupNorm(4;groups=2), [2.0,4.0,8.0,4.0]) ≈ [-1.0,1.0,1.0,-1.0]
    @test output(ChannelNorm(2;samples=2), [2.0,4.0,8.0,4.0]) ≈ [-1.0,1.0,1.0,-1.0]
    @test output(MeanSubtraction(2), [2.0,4.0]) ≈ [-1.0,1.0]
    @test output(AnalogDivider(), [3.0,2.0]) ≈ [1.5]
    @test output(SquareRoot(), [9.0]) ≈ [3.0]
    @test output(Squarer(), [-3.0]) ≈ [9.0]
    @test output(CosineSimilarity(2), [3.0,4.0,0.0,2.0]) ≈ [0.8]

    @test output(WeightedResidual(Amplifier(3);weight=2), [2.0]) ≈ [14.0]
    @test output(LayerScale([2.0,3.0]), [4.0,5.0]) ≈ [8.0,15.0]
    @test output(GatedResidual(Amplifier(3)), [2.0,0.0]) ≈ [5.0]
    @test output(Highway(Amplifier(3)), [2.0,0.0]) ≈ [4.0]
    @test output(DenseConnectivity(1,Amplifier(2),VoltageSum([1.0,1.0])), [2.0]) ≈ [2.0,4.0,6.0]
    @test output(PreNorm(Amplifier(2),Rectifier(;threshold=1)), [2.0]) ≈ [3.0]
    @test output(PostNorm(Rectifier(;threshold=1),Amplifier(2)), [2.0]) ≈ [2.0]
    @test output(Concatenate(1,2), [1.0,2.0,3.0]) ≈ [1.0,2.0,3.0]

    @test output(LowRankLinear(reshape([1.0,2.0],2,1),[3.0 4.0]), [1.0,1.0]) ≈ [7.0,14.0]
    @test output(DiagonalLinear([2.0,3.0]), [4.0,5.0]) ≈ [8.0,15.0]
    @test output(DiagonalLinear([0.0,3.0]), [4.0,5.0]) ≈ [0.0,15.0]
    @test output(BandedLinear([1.0 9.0;3.0 4.0];lower=1,upper=0), [2.0,1.0]) ≈ [2.0,10.0]
    @test output(OrthogonalMixer([0.0 -1.0;1.0 0.0]), [2.0,3.0]) ≈ [-3.0,2.0]
    @test output(ButterflyTransform(2), [2.0,3.0]) ≈ [5.0,-1.0]
    @test output(HadamardTransform(4; normalized=false), [1.0,2.0,3.0,4.0]) ≈ [10.0,-2.0,-4.0,0.0] atol=1e-8
    @test output(Permutation([2,1,3]), [1.0,2.0,3.0]) ≈ [2.0,1.0,3.0]
    @test output(GivensRotation(2,1,2,π/2), [2.0,3.0]) ≈ [-3.0,2.0]
    @test output(SkewSymmetricCoupling([0.0 3.0;1.0 0.0]), [2.0,3.0]) ≈ [3.0,-2.0]

    @test output(Downsample(4), [1.0,2.0,3.0,4.0]) ≈ [1.0,3.0]
    @test output(Upsample(2), [1.0,2.0]) ≈ [1.0,1.0,2.0,2.0]
    @test output(InterpolationGrid((2,2),(3,3)), [0.0,2.0,4.0,6.0]) ≈ [0.0,1.0,2.0,2.0,3.0,4.0,4.0,5.0,6.0]
    @test output(AntiAliasingFilter(2;cutoff=10.0), [1.0,2.0]) ≈ [1.0,2.0]
    @test output(Decimator(4), [1.0,3.0,4.0,8.0]) ≈ [2.0,6.0]
    @test output(ChannelProjection([1.0 2.0]), [3.0,4.0]) ≈ [11.0]
    @test output(Bottleneck([1.0 2.0],reshape([1.0,2.0],2,1)), [3.0,4.0]) ≈ [11.0,22.0]
    @test output(SkipConnection(2), [1.0,2.0,3.0,4.0]) ≈ [4.0,6.0]
    @test output(FeatureFusion(2,[1.0,2.0]), [1.0,2.0,3.0,4.0]) ≈ [7.0,10.0]
    @test output(Pyramid(Amplifier(2),Amplifier(3)), [2.0]) ≈ [4.0,12.0]

    @test output(Router(3), [2.0]) ≈ [0.0,0.0,1.0]
    @test output(TopKCompetition(4,2), [3.0,3.0,1.0,4.0]) ≈ [1.0,0.0,0.0,1.0]
    @test output(CurrentSteering(2;total_current=0.003,thermal_voltage=1.0), [0.0,log(2.0)];load=1000.0) ≈ [1.0,2.0]
    @test output(AnalogMultiplexer(3), [3.0,4.0,5.0,1.0]) ≈ [4.0]
    @test output(AnalogDemultiplexer(3), [4.0,1.0]) ≈ [0.0,4.0,0.0]
    @test output(ExpertBank(Amplifier(2),Amplifier(4)), [3.0]) ≈ [6.0,12.0]
    @test output(MixtureOfExperts(Amplifier(2),Amplifier(4)), [3.0,0.25,0.75]) ≈ [10.5]
    @test output(BiasGating(4.0), [0.0]) ≈ [2.0]
    @test output(PowerGating(;on_conductance=1.0), [3.0,1.0];load=1.0) ≈ [1.5]
end
