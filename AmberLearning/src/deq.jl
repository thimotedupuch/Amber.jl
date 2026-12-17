"""
    deq_gradient(network::HopfieldCrossbar, inputs, target; diagnostics=false)

Measure the static incremental adjoint of a reciprocal, centered crossbar.
Return the free output, half squared error and local loss gradients in probe order
with respect to conductance / reference_conductance. Divide by the reference
conductance for derivatives per siemens. With `diagnostics=true`, also reconstruct the full gradient from internal
node drops for comparison. No programming or updates occur.
"""
function deq_gradient(network::HopfieldCrossbar, inputs::AbstractVector, target::AbstractVector; diagnostics::Bool = false)
    network.ports.negative_nudge === nothing &&
        throw(ArgumentError("the incremental adjoint requires a signed nudge port (centered=true)"))
    isempty(network.probes) && !diagnostics && throw(ArgumentError("select cell probes or enable diagnostics"))
    cc = _hopfield_targets(network, _hopfield_inputs(network, inputs), target)
    free = _hopfield_dc(cc, Amber.SimulationWorkspace(cc))
    output = [_measure(free, node, 1) for node in network.output_nodes]
    loss = sum(abs2, output - target) / 2


    # At zero clock the multiplier injects beta * Gref * (target - output)
    # per volt of clock excitation. Reciprocity makes this the adjoint drive.
    excited = Amber.with_parameters(cc, "NudgeClock.ac" => 1.0)
    response = Amber.small_signal(excited, [0.0]; source = :NudgeClock)
    # At zero frequency d(drop²) = 2 drop d(drop). The local multiplier
    # supplies both factors without exporting any internal neuron voltages.
    cells = copy(network.probes)
    gradient = [real(_measure(response, Symbol(:cell_square_, k), 1)) /
        (2 * network.beta) for k in cells]
    readings = (; output, loss, cells, gradient)
    diagnostics || return readings
    free_drop = _cell_drops(network, [_measure(free, node, 1) for node in network.state_nodes])
    slope = [real(_measure(response, node, 1)) / network.beta for node in network.state_nodes]
    incremental_drop = _cell_drops(network, slope)
    reconstructed = free_drop .* incremental_drop
    return (; readings..., free_drop, incremental_drop, reconstructed)
end
