@testset "Reciprocal static DEQ adjoint" begin
    net = HopfieldCrossbar(1, (2, 2), 2; centered = true, beta = 0.02, probes = 1:16)
    net = program_memristors(net, [180, 25, 30, 120, 110, 30, 20, 70,
        90, 40, 35, 75, 120, 25, 30, 95] .* 1e-6)
    x, y = [0.4], [0.14, -0.07]
    result = AmberLearning.deq_gradient(net, x, y)
    @test result.output ≈ hopfield_predict(net, x)
    @test result.loss ≈ sum(abs2, result.output - y) / 2
    loss(n) = sum(abs2, hopfield_predict(n, x) - y) / 2
    lo, hi = net.conductance_range
    lsb = (hi - lo) / (net.levels - 1)
    reference = map(eachindex(net.conductances)) do k
        delta = zeros(length(net.conductances))
        delta[k] = lsb
        plus = program_memristors(net, net.conductances + delta)
        minus = program_memristors(net, net.conductances - delta)
        step = (plus.conductances[k] - minus.conductances[k]) / net.reference_conductance
        (loss(plus) - loss(minus)) / step
    end
    @test all(abs.(reference) .> 1e-9)
    @test all(isapprox.(result.gradient, reference; rtol = 1e-4))
    @test result.cells == collect(1:16)
    @test !hasproperty(result, :free_drop)
    debug = deq_gradient(net, x, y; diagnostics = true)
    @test debug.reconstructed ≈ result.gradient rtol = 1e-8
    subset = HopfieldCrossbar(1, (2, 2), 2; centered = true, beta = 0.02, probes = [9, 2])
    subset = program_memristors(subset, net.conductances)
    partial = deq_gradient(subset, x, y)
    @test partial.cells == [9, 2]
    @test partial.gradient ≈ result.gradient[[9, 2]]
    @test_throws ArgumentError deq_gradient(HopfieldCrossbar(1, 1, 1; centered = true), x, [0.])
    ep = equilibrium_step(net, x, y)
    @test result.gradient ≈ ep.gradient rtol = 5e-4
    @test maximum(abs, AmberLearning.deq_gradient(net, x, result.output).gradient) < 1e-12
    @test_throws DimensionMismatch AmberLearning.deq_gradient(net, x, [0.0])
    @test_throws ArgumentError AmberLearning.deq_gradient(HopfieldCrossbar(1, 1, 1), x, [0.0])
end
