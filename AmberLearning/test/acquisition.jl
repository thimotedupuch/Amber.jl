@testset "Controller measurements and diagnostics" begin
    raw = (; output = [0.3], gradient = [0.1, -0.2], trace = :private)
    saved = acquire(() -> raw, GradientReadout(); diagnostics = true)
    hidden = acquire(() -> raw, GradientReadout())
    @test hidden.diagnostics === nothing
    @test saved.diagnostics === raw
    @test propertynames(saved.observation) == (:output, :gradient)
    update(obs) = [1.0, 1.0] .- 0.05 .* obs.gradient
    @test update(saved.observation) == update(hidden.observation)
    raw.gradient[1] = NaN
    @test all(isfinite, saved.observation.gradient)
    subset = acquire(() -> (; raw..., cells = [5, 2]), GradientReadout())
    @test subset.observation.cells == [5, 2]
    @test_throws ArgumentError SpikeReadout(Inf)
    trial = spike_order_trial(Amber.compile(spike_order_circuit()), 1e-3, 1.55e-3)
    @test_throws ArgumentError acquire(() -> trial, SpikeReadout(1.0))
    a = acquire(() -> trial, SpikeReadout())
    b = acquire(() -> trial, SpikeReadout(); diagnostics = true)
    @test spike_loss(a.observation, :AB) == spike_loss(b.observation, :AB)
    @test !hasproperty(a.observation, :trace)
end

@testset "Routing and amplifier controls" begin
    m = DenseCrossbar(1, 1; activation = LinearActivation())
    p = conductance_parameters(m, [0.8;;])
    build(; kwargs...) = generate_adjoint(m, p, [0.7]; target = [0.1], kwargs...)
    @test_throws ArgumentError build(switch_resistance = 0)
    @test_throws ArgumentError build(amplifier_limit = -1)
    ideal = simulate_adjoint(build())
    limited = simulate_adjoint(build(amplifier_limit = 0.2); max_step = 2e-7)
    @test limited.receipt.valid
    @test 0 < only(limited.output) < 0.2 < only(ideal.output)
    @test only(simulate_adjoint(build(switch_resistance = 500)).output) < only(ideal.output)
end
