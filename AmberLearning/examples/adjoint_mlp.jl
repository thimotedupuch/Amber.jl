using AmberLearning
using Optimisers

model = Sequential(
    DenseCrossbar(2, 2; bias = true),
    DenseCrossbar(2, 1; activation = LinearActivation()),
)
weights = ([0.2 -0.3 0.1; -0.1 0.4 -0.2], [0.6 -0.25])
parameters = conductance_parameters(model, weights; floor = 1.0e-5)
input = [0.5, -0.2]
target = [0.7]

circuit = generate_adjoint(model, parameters, input; target)
result = simulate_adjoint(circuit)
@show result.output result.input_cotangent result.receipt.valid

state = optimizer_state(Descent(1.0e-7), parameters)
_, reprogrammed = ideal_update(state, parameters, result.gradient)
after = simulate_adjoint(generate_adjoint(model, reprogrammed, input; target))
@show after.output
@assert abs(only(after.output) - only(target)) < abs(only(result.output) - only(target))
