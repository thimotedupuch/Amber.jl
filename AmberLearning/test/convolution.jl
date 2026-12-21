@testset "Shared convolution control buses" begin
    for (model,x) in ((AnalogConv1D([2.,-1.];input_shape=3), [1.,2.,4.]),
                      (AnalogConv2D([2. -1.];input_shape=(2,2)),[1. 2.;3. 4.]))
        n = length(x)
        names = ntuple(i->Symbol(:x,i),n)
        inputs = NamedTuple{names}(ntuple(i->"Drive_$i.dc",n))
        layer = AmberLayer(compose_electrical(model); inputs,
            outputs=(Amber.voltage(:output_1),Amber.voltage(:output_2)),
            trainable=(a="stage_weight_1.dc",b="stage_weight_2.dc"),linear=(:a,:b))
        ps,st = LuxCore.setup(Xoshiro(1),layer)
        batch = reshape(x,:,1)
        expected = vec(model(x))
        @test vec(first(layer(batch,ps,st))) ≈ expected atol=1e-8
        target = ones(2,1)
        grad = loss_gradient(layer,ps,batch,target).gradient
        @test only(grad.a) ≈ sum((expected .- 1) .* vec(x)[1:2]) atol=1e-8
        @test only(grad.b) ≈ sum((expected .- 1) .* vec(x)[end-1:end]) atol=1e-8
    end
end
