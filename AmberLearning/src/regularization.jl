"""
    EnergyPenalty(; supplies, interval)

Return a penalty `(times, voltages, currents) -> joules`. Voltages and currents are
named tuples of vectors indexed by the symbols in `supplies`, and positive current flows
out of the supply. Integrate drawn power using linear interpolation between samples over
`interval = (start, stop)` in seconds.
"""
function EnergyPenalty(; supplies, interval)
    selected = supplies isa Symbol ? (supplies,) : Tuple(supplies)
    start, stop = interval
    isfinite(start) && isfinite(stop) && start <= stop ||
        throw(ArgumentError("expected a finite ordered integration interval"))
    return function (times::AbstractVector, voltages::NamedTuple, currents::NamedTuple)
        _check_sample_times(times)
        first(times) <= start <= stop <= last(times) ||
            throw(ArgumentError("integration interval must lie within the samples"))
        energy = 0.0
        for key in selected
            voltage, current = voltages[key], currents[key]
            axes(voltage) == axes(times) == axes(current) ||
                throw(DimensionMismatch("supply traces must match sample times"))
            for k in firstindex(times):(lastindex(times) - 1)
                left, right = max(start, times[k]), min(stop, times[k + 1])
                left < right || continue
                p0 = max(0, voltage[k] * current[k])
                p1 = max(0, voltage[k + 1] * current[k + 1])
                dt = times[k + 1] - times[k]
                left_power = p0 + (p1 - p0) * (left - times[k]) / dt
                right_power = p0 + (p1 - p0) * (right - times[k]) / dt
                energy += (left_power + right_power) * (right - left) / 2
            end
        end
        return energy
    end
end

function _check_sample_times(times)
    !isempty(times) && all(isfinite, times) && all(>(0), diff(times)) ||
        throw(ArgumentError("expected finite and strictly increasing sample times"))
end

"""
    SettlingTimePenalty(; tolerance, target)

Return `(times, response) -> elapsed`. Measure time from the first sample until the first
sample after which all remaining samples stay within the absolute tolerance of the
target. Return `Inf` when the response has yet to settle by the last sample.
"""
function SettlingTimePenalty(; tolerance, target)
    isfinite(tolerance) && tolerance >= 0 && isfinite(target) ||
        throw(ArgumentError("expected a finite target and nonnegative finite tolerance"))
    return function (times::AbstractVector, response::AbstractVector)
        _check_sample_times(times)
        axes(times) == axes(response) || throw(DimensionMismatch("response must match sample times"))
        outside = findlast(value -> !(abs(value - target) <= tolerance), response)
        isnothing(outside) && return zero(first(times))
        outside == lastindex(times) && return Inf
        return times[outside + 1] - first(times)
    end
end

"""
    AreaPenalty(cost_model)

Return `(sizes, counts) -> area` for named tuples keyed by device group. The cost model
`cost_model(key, sizes[key])` returns the area of each device. Counts may be scalar
replication factors or arrays of counts for the corresponding devices.
"""
function AreaPenalty(cost_model)
    return function (sizes::NamedTuple, counts::NamedTuple)
        all(key -> haskey(counts, key), keys(sizes)) && length(sizes) == length(counts) ||
            throw(ArgumentError("sizes and counts must describe the same device groups"))
        return sum(keys(sizes); init=0) do key
            count = counts[key]
            all(n -> isfinite(n) && n >= 0, count) ||
                throw(ArgumentError("expected nonnegative finite device counts"))
            sum(cost_model(key, sizes[key]) .* count)
        end
    end
end

"""
    SensitivityPenalty(variations; observables)

Return `(measure, nominal) -> penalty`. Each variation is a function that maps nominal
parameters to perturbed parameters. `measure(parameters)` returns a named tuple. Compute
the mean squared change over perturbations and scalar entries of the selected observables.
"""
function SensitivityPenalty(variations; observables)
    perturbations = Tuple(variations)
    selected = observables isa Symbol ? (observables,) : Tuple(observables)
    !isempty(perturbations) && !isempty(selected) ||
        throw(ArgumentError("expected at least one perturbation and observable"))
    return function (measure, nominal)
        baseline = measure(nominal)
        entries = sum(key -> length(baseline[key]), selected)
        entries > 0 || throw(ArgumentError("expected nonempty observables"))
        squared_change = sum(perturbations) do perturb
            perturbed = measure(perturb(nominal))
            sum(selected) do key
                axes(perturbed[key]) == axes(baseline[key]) ||
                    throw(DimensionMismatch("observable $key changed shape"))
                sum(abs2, perturbed[key] .- baseline[key])
            end
        end
        return squared_change / (length(perturbations) * entries)
    end
end
