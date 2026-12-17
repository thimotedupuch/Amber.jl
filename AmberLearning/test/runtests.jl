using AmberLearning
using Optimisers
using Test
import Amber

function reference_model()
    hidden = DenseCrossbar(2, 2; bias = true)
    readout = DenseCrossbar(2, 1; activation = LinearActivation())
    model = Sequential(Residual(hidden), readout)
    weights = ([0.2 -0.3 0.1; -0.1 0.4 -0.2], [0.6 -0.25])
    return model, conductance_parameters(model, weights; floor = 1.0e-5)
end

@testset "Software batches and training" begin
    model, p = reference_model()
    x = [0.5 -0.3 0.8; -0.2 0.7 0.1]
    y = [0.7 -0.1 0.25]
    predicted = [0.6 -0.25] * (x .+ tanh.([0.2 -0.3; -0.1 0.4] * x .+ [0.1, -0.2]))
    @test forward(model, p, x) ≈ predicted

    ad = software_gradient(model, p, x, y)
    @test ad.loss ≈ squared_error(model, p, x, y)
    p0, p1 = p
    step = 1.0e-8
    perturb = [0.0 0 step; 0 0 0]
    upper = (merge(p0, (; gplus = p0.gplus + perturb)), p1)
    lower = (merge(p0, (; gplus = p0.gplus - perturb)), p1)
    finite_difference = (squared_error(model, upper, x, y) - squared_error(model, lower, x, y)) / (2step)
    @test ad.gradient[1].gplus[1, 3] ≈ finite_difference rtol = 1.0e-6

    state = optimizer_state(Descent(1.0e-7), p)
    _, updated = ideal_update(state, p, ad.gradient)
    @test squared_error(model, updated, x, y) < ad.loss
    @test all(bank -> minimum(bank) >= 0, (updated[1]..., updated[2]...))
    @test_throws DimensionMismatch forward(model, p, ones(3, 1))
    @test_throws DimensionMismatch software_gradient(model, p, x, zeros(1, 2))
end

@testset "Switched crossbar and explicit external cotangent" begin
    model = DenseCrossbar(2, 1; bias = true)
    p = conductance_parameters(model, [0.2 -0.3 0.1])
    x = [0.8, -0.5]
    seed = [0.65]
    generated = generate_adjoint(model, p, x; cotangent = seed)
    receipt = audit(generated)
    @test receipt.valid
    @test :output_cotangent in map(control -> control.role, receipt.controls)
    @test length(receipt.zero_references) == 3
    @test length(receipt.conductance_devices[1].gplus) == 3
    @test isempty(Amber.check(generated.design))
    @test_throws ArgumentError generate_adjoint(model, p, x; cotangent = seed, target = seed)
    changed = generate_adjoint(model, p, x; cotangent = -seed)
    mismatched = AdjointCircuit(
        changed.design, generated.controls, generated.layers,
        generated.parameter_layout, generated.output_nodes, generated.cotangent_nodes,
        generated.phase_duration, generated.manifest_sha256
    )
    @test !audit(mismatched).valid
    @test_throws ArgumentError simulate_adjoint(mismatched)

    measured = simulate_adjoint(generated)
    y = only(forward(model, p, reshape(x, :, 1)))
    delta = only(seed) * (1 - y^2)
    @test_throws ArgumentError layer_info(mismatched, 1)
    @test_throws ArgumentError observe_layer(changed, measured, 1)
    info = layer_info(generated, :anonymous)
    @test device_origin(generated, info.devices.gplus[1, 3]).parameter === :bias
    signals = observe_layer(generated, measured, 1)
    @test signals.inputs ≈ [x; 1] rtol = 1e-3
    @test signals.preactivation ≈ [atanh(y)] rtol = 1e-3
    @test signals.delta ≈ [delta] rtol = 1e-3
    @test measured.output ≈ [y] rtol = 1.0e-3
    @test measured.input_cotangent ≈ delta .* [0.2, -0.3] rtol = 1.0e-3
    @test measured.gradient.gplus ≈ 1000delta .* [x[1] x[2] 1] rtol = 1.0e-3
    @test measured.gradient.gminus ≈ -measured.gradient.gplus
    @test Amber.voltage(measured.trace, :forward_clock)[end] ≈ 0 * Amber.V atol = 1.0e-12 * Amber.V
    @test Amber.voltage(measured.trace, :reverse_clock)[end] ≈ 1 * Amber.V
    @test Amber.voltage(measured.trace, :held_output_1)[end] ≈ y * Amber.V rtol = 1.0e-3
end

@testset "Circuit loss and residual network" begin
    model, p = reference_model()
    x = [0.5, -0.2]
    target = [0.7]
    inputs = reshape(x, :, 1)
    targets = reshape(target, :, 1)
    ad = software_gradient(model, p, inputs, targets)

    generated = generate_adjoint(model, p, x; target)
    measured = simulate_adjoint(generated)
    @test measured.receipt.valid
    @test :target in map(control -> control.role, measured.receipt.controls)
    @test measured.output ≈ vec(forward(model, p, inputs)) rtol = 1.0e-3
    for (device, software) in zip(measured.gradient, ad.gradient)
        @test device.gplus ≈ software.gplus rtol = 2.0e-3
        @test device.gminus ≈ software.gminus rtol = 2.0e-3
    end
    step = 1.0e-5
    basis = ([1.0; 0.0;;], [0.0; 1.0;;])
    loss(x) = squared_error(model, p, x, targets)
    input_gradient = [(loss(inputs + step * e) - loss(inputs - step * e)) / (2step) for e in basis]
    @test measured.input_cotangent ≈ input_gradient rtol = 2.0e-3

    state = optimizer_state(Descent(1.0e-7), p)
    _, updated = ideal_update(state, p, measured.gradient)
    @test loss(inputs) > squared_error(model, updated, inputs, targets)
end

include("hopfield.jl")

include("oscillatory.jl")

include("spiking.jl")

include("lux.jl")
include("reactant.jl")
include("readout.jl")
include("programming.jl")
include("adjoint_depth.jl")
include("spike_training.jl")
include("rc_batch.jl")
include("temporal_memory.jl")
include("phase.jl")
include("acquisition.jl")
include("signal_codes.jl")
include("loaded_rc.jl")
include("deep_equilibrium.jl")
include("accumulator.jl")
include("block_components.jl")
include("phase_learning.jl")
include("spike_assignment.jl")
include("local_learning.jl")
include("calibration.jl")
include("rc_step.jl")
include("navigation.jl")
include("state_space.jl")
include("sequence_gradient.jl")
include("deq.jl")
include("liquid.jl")
