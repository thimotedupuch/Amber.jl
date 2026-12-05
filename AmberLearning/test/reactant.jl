using AmberLearning
using Reactant
using Test

Reactant.set_default_backend(isempty(ARGS) ? "cpu" : only(ARGS))

@testset "Reactant batch and Enzyme gradient" begin
    model = Sequential(
        Residual(DenseCrossbar(2, 2; bias = true)),
        DenseCrossbar(2, 1; activation = LinearActivation())
    )
    weights = (Float32[0.2 -0.3 0.1; -0.1 0.4 -0.2], Float32[0.6 -0.25])
    p = conductance_parameters(model, weights)
    x = Float32[0.5 -0.3 0.8; -0.2 0.7 0.1]
    y = Float32[0.7 -0.1 0.25]
    device_p, device_x, device_y = map(Reactant.to_rarray, (p, x, y))
    predict = compile_batch(model, device_p, device_x)
    differentiate = compile_batch_gradient(model, device_p, device_x, device_y)

    for input in (x, x .* 0.5f0)
        device_input = Reactant.to_rarray(input)
        @test Array(predict(model, device_p, device_input)) ≈ forward(model, p, input)
        compiled = differentiate(model, device_p, device_input, device_y)
        cpu = software_gradient(model, p, input, y)
        @test Float32(compiled.loss) ≈ cpu.loss
        for (device, software) in zip(compiled.gradient, cpu.gradient)
            @test Array(device.gplus) ≈ software.gplus
            @test Array(device.gminus) ≈ software.gminus
        end
    end
end
