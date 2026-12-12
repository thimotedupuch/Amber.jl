"""Read the output and local gradient from an equilibrium or adjoint trial."""
struct GradientReadout end

"""Measure the two membrane peaks through `stop` seconds and the full trial decision."""
struct SpikeReadout
    stop::Float64
    function SpikeReadout(stop::Real = 2e-3)
        _positive(Float64(stop)) || throw(ArgumentError("the peak window must be finite and positive"))
        return new(stop)
    end
end

function measure(::GradientReadout, trial)
    data = (; output = copy(trial.output), gradient = deepcopy(trial.gradient))
    return hasproperty(trial, :cells) ? (; data..., cells = copy(trial.cells)) : data
end

function measure(readout::SpikeReadout, trial)
    trace = trial.trace
    readout.stop <= last(trace.axis) || throw(ArgumentError("peak window exceeds trial duration"))
    endpoint = searchsortedlast(trace.axis, readout.stop)
    peak(node) = Amber.ustrip(Amber.V, maximum(view(Amber.voltage(trace, node), 1:endpoint)))
    return (; peaks = (peak(:membrane_AB), peak(:membrane_BA)), trial.decision)
end

"""
    acquire(run, readout; diagnostics=false)

Run one experiment and extract only the declared measurements. Pass
`result.observation` to a learning rule. The optional raw trial lives in
`result.diagnostics` and is never part of the controller's observations.
Extend `AmberLearning.measure(readout, trial)` for custom instruments.
"""
function acquire(run, readout; diagnostics::Bool = false)
    trial = run()
    return (; observation = measure(readout, trial), diagnostics = diagnostics ? trial : nothing)
end
