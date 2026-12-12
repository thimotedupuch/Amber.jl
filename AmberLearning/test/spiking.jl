@testset "Analog spike-order detector" begin
    design = spike_order_circuit()
    @test isempty(Amber.check(design))
    @test_throws ArgumentError spike_order_circuit(threshold = 0)
    circuit = Amber.compile(design)
    t0, gap = 1.0e-3, 0.55e-3
    @test_throws ArgumentError spike_order_trial(circuit, -t0, t0)
    ab = spike_order_trial(circuit, t0, t0 + gap)
    ba = spike_order_trial(circuit, t0 + gap, t0)
    @test ab.decision == :AB && ba.decision == :BA
    @test isempty(ab.spikes.BA) && isempty(ba.spikes.AB)
    @test length(ab.spikes.AB) == length(ba.spikes.BA) == 1
    @test only(ab.spikes.AB) ≈ only(ba.spikes.BA) atol = 2.0e-6

    t = only(ab.spikes.AB)
    after = findfirst(>=(t + 40.0e-6), ab.trace.axis)
    @test Amber.voltage(ab.trace, :input_B)[after] > 0.9 * Amber.V
    @test maximum(Amber.voltage(ab.trace, :hold_AB)) > 0.62 * Amber.V
    @test Amber.voltage(ab.trace, :membrane_AB)[after] < 0.15 * Amber.V
    @test Amber.voltage(ab.trace, :spike_AB)[end] < 0.5 * Amber.V
    @test spike_order_trial(circuit, t0, t0).decision == :none
    @test spike_order_trial(circuit, t0, t0 + 2.5e-3).decision == :none
end

include("../examples/passive_delay.jl")

@testset "Composable temporal blocks" begin
    @test_throws ArgumentError BufferedRC(stages = 0)
    @test_throws ArgumentError BufferedRC(capacitance = NaN)
    @test_throws ArgumentError BufferedRC(resistance = -1)
    @test_throws ArgumentError CoincidenceNeuron(delayed_conductance = Inf)
    @test_throws ArgumentError spike_order_circuit(delay_a = CoincidenceNeuron())

    b = Amber.CircuitBuilder(:IndependentDelays)
    ground = Amber.ground!(b)
    input = Amber.node!(b, :input)
    delay = BufferedRC(stages = 1)
    a = instantiate!(b, delay; name = :a, input, ground)
    c = instantiate!(b, delay; name = :c, input, ground)
    @test a.output != c.output
    @test_throws ArgumentError instantiate!(b, delay; name = :a, input, ground)

    circuit = Amber.compile(spike_order_circuit(delay_a = PassiveDelay()))
    trial = spike_order_trial(circuit, 1e-3, 1.55e-3)
    @test maximum(Amber.voltage(trial.trace, :A_passive)) > 0 * Amber.V
    @test maximum(Amber.voltage(trial.trace, :B_delay2)) > 0 * Amber.V
end
