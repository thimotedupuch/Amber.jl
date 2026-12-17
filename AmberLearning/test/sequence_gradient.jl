@testset "Physical continuous-time sequence gradients" begin
    x, y = [0.2, -0.3, 0.1], [0., 0.1, -0.1]
    dt = 0.001
    tau, w = [dt, 3dt], [0.8, -0.2]
    # Integrate the square of a constant plus a sum of exponentials exactly.
    function loss(tau, w)
        state = zeros(length(w))
        rates = [0.; 1 ./ tau]
        mean_exp(r) = iszero(r) ? 1.0 : -expm1(-dt * r) / (dt * r)
        total = 0.
        for (u, target) in zip(x, y)
            c = [u * sum(w) - target; w .* (state .- u)]
            total += sum(c[i] * c[j] * mean_exp(rates[i] + rates[j])
                         for i in eachindex(c), j in eachindex(c))
            state = u .+ (state .- u) .* exp.(-dt ./ tau)
        end
        return total / (2length(x))
    end
    m = RCStateSpace(tau, w)
    trial = sequence_gradient(m, x, y, dt; substeps = 400)
    @test trial.loss ≈ loss(tau, w) rtol = 0.005
    @test trial.output ≈ only(run_sequence(m, dt, reshape(x, 1, :)).output[:, end]) atol = 2e-4
    for i in eachindex(w)
        d = zeros(length(w))
        d[i] = 1e-5
        dw = (loss(tau, w + d) - loss(tau, w - d)) / 2e-5
        ds = (loss(tau .* exp.(d), w) - loss(tau .* exp.(-d), w)) / 2e-5
        @test trial.gradient.weights[i] ≈ dw rtol = 0.01
        @test trial.gradient.logtau[i] ≈ ds rtol = 0.01
    end
    @test_throws DimensionMismatch sequence_circuit(m, x, y[1:2], dt)
    @test_throws ArgumentError sequence_gradient(m, x, y, dt; substeps = 0)
end
