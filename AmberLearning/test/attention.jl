@testset "Continuous attention and matrix storage" begin
    function experiment(block, values)
        builder = Amber.CircuitBuilder(:attention)
        g = Amber.ground!(builder)
        x = AmberLearning._nodes(builder,:in,ports(block).input.channels)
        y = AmberLearning._nodes(builder,:out,ports(block).output.channels)
        for (pin,v) in zip(x,values)
            source = v isa Number ? Amber.voltage_source(pin,g;dc=float(v)) :
                     Amber.voltage_source(pin,g;waveform=v)
            Amber.add!(builder,source)
        end
        Amber.add!(builder,block; inputs=x,outputs=y,ground=g,name=:network)
        Amber.finish(builder)
    end
    function dc(block, values)
        op = Amber.operating_point(experiment(block,values))
        [Amber.ustrip(Amber.V,only(Amber.voltage(op,Symbol(:out_,i))))
            for i in 1:ports(block).output.channels]
    end
    @test dc(Correlation(time_constant=1.0),[2.,3.]) ≈ [6.]
    for projection in (KeyProjection,ValueProjection,QueryProjection)
        @test dc(projection([1. -2.]),[3.,2.]) ≈ [-1.]
    end
    @test dc(OuterProductWriter(2,2),[1.,2.,3.,4.]) ≈ [3.,6.,4.,8.]
    @test dc(AttentionHead(2,1),[1.,0.,log(3.),2.,6.]) ≈ [5.]
    @test dc(CrossAttention(2,2,1),[1.,0.,0.,log(3.),2.,6.]) ≈ [5.,4.]
    @test dc(MultiHeadAttention(2,1,1),[1.,2.,3.,4.,5.,6.]) ≈ [3.,6.]
    @test dc(LocalAttention(1,1),[1.,2.,3.,1.,0.]) ≈ [3.]
    @test dc(CapacitorArray(2,2),[1.,2.,3.,4.,1.,0.,0.]) ≈ [1.,2.,0.,0.]
    @test dc(KVMemory(2,1),[2.,3.,0.,1.,0.]) ≈ [0.,2.,0.,3.]
    @test dc(MatrixIntegrator(1,2;gm=0.5,leak=1.),[2.,-4.]) ≈ [1.,-2.]
    @test dc(MatrixMemory(1,2),[2.,3.,1.,1.,0.,4.,5.]) ≈ [23.]
    for (model,signals,expected) in ((LinearAttention,[2.,1.,3.],6.),
            (FastWeightMemory,[2.,1.,3.,0.5],3.),(DeltaRuleMemory,[2.,1.,3.,1.],3.),
            (GatedDeltaMemory,[2.,1.,3.,1.,1.],2.))
        @test dc(model(1,1;gm=1.,leak=1.,capacitance=1.),signals) ≈ [expected]
    end
    enable = Amber.PWL([0.,0.1,0.101,0.4],[1.,1.,0.,0.])
    data = Amber.PWL([0.,0.15,0.16,0.4],[2.,2.,0.,0.])
    reset = Amber.PWL([0.,0.3,0.301,0.4],[0.,0.,1.,1.])
    design = experiment(AnalogMemoryCell(capacitance=0.005,write=1.,leak=1e-6),[data,enable,reset])
    trace = Amber.transient(design,0.0=>0.4;initial=:discharged,max_step=0.001,saveat=0.01)
    volts = Amber.ustrip.(Amber.V,Amber.voltage(trace,:out_1))
    @test volts[21] ≈ 2. atol=0.001
    @test abs(last(volts)) < 0.001
end
