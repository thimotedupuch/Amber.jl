"""
    LogUniformTimeConstants(low, high)

Return an initializer `(rng, dims...) -> times` that samples uniformly in log space
between positive bounds in seconds.
"""
function LogUniformTimeConstants(low, high)
    isfinite(low) && isfinite(high) && 0 < low <= high ||
        throw(ArgumentError("expected ordered positive time bounds"))
    low, high = promote(float(low), float(high))
    lo, hi = log(low), log(high)
    return function (rng, dims...)
        samples = Random.rand(rng, typeof(lo), dims...)
        return clamp.(exp.(lo .+ (hi - lo) .* samples), low, high)
    end
end

"""
    BalancedConductances(; common_mode)

Return a function that encodes signed conductance differences as `(; positive, negative)`
with the specified arithmetic mean. Differences must lie within ±2 common_mode.
"""
function BalancedConductances(; common_mode)
    isfinite(common_mode) && common_mode > 0 ||
        throw(ArgumentError("expected a positive common-mode conductance"))
    return function (difference)
        all(x -> isfinite(x) && abs(x / 2) <= common_mode, difference) ||
            throw(ArgumentError("conductance difference exceeds the available range"))
        half = difference ./ 2
        return (; positive=common_mode .+ half, negative=common_mode .- half)
    end
end

"""
    ConstantTotalConductance(total; axis=1)

Return a function that rescales nonnegative conductance arrays to the specified sum along
each slice of `axis`. Zero slices receive a uniform allocation.
"""
function ConstantTotalConductance(total; axis::Integer=1)
    isfinite(total) && total >= 0 || throw(ArgumentError("expected a nonnegative total"))
    axis >= 1 || throw(ArgumentError("expected a positive axis"))
    return function (values::AbstractArray)
        axis <= ndims(values) && size(values, axis) > 0 ||
            throw(ArgumentError("axis must select a nonempty dimension"))
        all(x -> isfinite(x) && x >= 0, values) ||
            throw(ArgumentError("expected nonnegative finite conductances"))
        sums = sum(values; dims=axis)
        nonzero = sums .> 0
        return total .* ifelse.(nonzero, values ./ ifelse.(nonzero, sums, 1),
                               inv(size(values, axis)))
    end
end

"""
    UnityGain(; load)

Return a function that normalizes a stage's nominal settings by its loaded gain.
Call it as `init(settings, loaded_gain)`, where `loaded_gain(settings, load)` returns
a nonzero scalar gain and gain scales linearly with the settings.
"""
function UnityGain(; load)
    return function (settings, loaded_gain)
        gain = loaded_gain(settings, load)
        isfinite(gain) && !iszero(gain) || throw(ArgumentError("expected a nonzero finite gain"))
        return settings ./ gain
    end
end

"""
    CriticalDamping(; topology)

Return `(inductance, capacitance) -> resistance` in SI units for a series or parallel RLC
circuit. Use `:series` or `:parallel` for `topology`.
"""
function CriticalDamping(; topology)
    topology in (:series, :parallel) || throw(ArgumentError("expected :series or :parallel"))
    return function (inductance, capacitance)
        all(x -> isfinite(x) && x > 0, (inductance, capacitance)) ||
            throw(ArgumentError("expected positive finite inductance and capacitance"))
        impedance = sqrt(inductance) / sqrt(capacitance)
        return topology === :series ? 2 * impedance : impedance / 2
    end
end

"""
    FrequencySpacing(low, high; spacing=:log)

Return `count -> frequencies` with linearly or logarithmically spaced frequencies in
hertz, using `:linear` or `:log`. A single frequency uses the lower endpoint.
"""
function FrequencySpacing(low, high; spacing=:log)
    isfinite(low) && isfinite(high) && 0 < low <= high ||
        throw(ArgumentError("expected ordered positive frequency bounds"))
    spacing in (:linear, :log) || throw(ArgumentError("expected :linear or :log"))
    return function (count::Integer)
        count > 0 || throw(ArgumentError("expected a positive frequency count"))
        count == 1 && return [float(low)]
        spacing === :linear && return collect(range(float(low), float(high); length=count))
        frequencies = exp.(range(log(float(low)), log(float(high)); length=count))
        frequencies[1], frequencies[end] = low, high
        return frequencies
    end
end

"""
    OperatingPointInit(; targets)

Return a bias initializer `(solve_bias, args...) -> solve_bias(targets, args...)`.
The circuit-specific solver translates desired DC measurements into bias parameters.
"""
OperatingPointInit(; targets) = (solve_bias, args...) -> solve_bias(targets, args...)

"""
    StableRecurrentInit(; margin)

Return a function that rescales a square discrete-time recurrent matrix to have maximum
absolute row sum at most `1 - margin`, a sufficient bound on the spectral radius.
The margin must be in `(0, 1]`.
"""
function StableRecurrentInit(; margin)
    0 < margin <= 1 || throw(ArgumentError("expected a stability margin in (0, 1]"))
    return function (weights::AbstractMatrix)
        size(weights, 1) == size(weights, 2) || throw(DimensionMismatch("expected a square matrix"))
        all(isfinite, weights) || throw(ArgumentError("expected finite recurrent weights"))
        norm_bound = maximum(sum(abs, weights; dims=2); init=0)
        return norm_bound > 1 - margin ? weights .* ((1 - margin) / norm_bound) : copy(weights)
    end
end
