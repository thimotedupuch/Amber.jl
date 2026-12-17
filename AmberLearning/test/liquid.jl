using AmberLearning: LiquidCell, liquid_circuit, liquid_gradient

@testset "Liquid cell forward sensitivities" begin
    x, y = [-2.0, 1.5, -0.5, 0.8], [0.2, 0.7, 0.1, 0.5]
    cell = LiquidCell(; leak = 0.7, gain = 1.6)
    duration, substeps = 0.3, 32
    function reference(l, w)
        h = duration / substeps
        v = loss = 0.0
        for (u, target) in zip(x, y)
            a = w / (1 + exp(-u))
            for _ in 1:substeps
                v = (v + h * a) / (1 + h * (l + a))
                loss += h * (v - target)^2
            end
        end
        return [v, loss]
    end
    result = liquid_gradient(cell, x, y; duration, substeps)
    l, w = cell.leak, cell.gain
    @test [result.state, result.loss] ≈ reference(l, w) atol = 1e-7
    δ = 1e-5
    for (key, dl, dw) in ((:leak, δ, 0.0), (:gain, 0.0, δ))
        fd = (reference(l + dl, w + dw) - reference(l - dl, w - dw)) / (2δ)
        @test result.sensitivity[key] ≈ fd[1] atol = 1e-7
        @test result.gradient[key] ≈ fd[2] atol = 1e-7
    end
    @test_throws ArgumentError LiquidCell(; gain = Inf)
    @test_throws DimensionMismatch liquid_circuit(cell, x, y[1:2])
    @test_throws ArgumentError liquid_circuit(cell, x, y; duration = 0)
    @test_throws ArgumentError liquid_gradient(cell, x, y; substeps = 0)
end

@testset "Nonlinear state feedback and sequence order" begin
    x, y = [1., -2., 0.5], [0.2, 0.1, 0.4]
    p = [0.6, 1.2, 0.8]
    function loss(parameters)
        l, w, k = parameters
        h = 0.5 / 64
        v = total = 0.
        for (u, t) in zip(x, y)
            a = w / (1 + exp(-u))
            for _ in 1:64
                b = 1 + h * (l + a)
                c = v + h * a
                v = 2c / (b + sqrt(b^2 + 4h * k * c))
                total += h * (v - t)^2
            end
        end
        return total
    end
    cell = LiquidCell(leak = p[1], gain = p[2], feedback = p[3])
    trial = liquid_gradient(cell, x, y; duration = 0.5)
    @test trial.loss ≈ loss(p) atol = 1e-7
    for (i, key) in enumerate((:leak, :gain, :feedback))
        d = zeros(3)
        d[i] = 1e-5
        @test trial.gradient[key] ≈ (loss(p + d) - loss(p - d)) / 2e-5 atol = 1e-7
    end
    @test abs(trial.state - liquid_gradient(cell, reverse(x), y; duration = 0.5).state) > 1e-3
    @test_throws ArgumentError LiquidCell(feedback = -1)
end
