"""
    PositiveValues(parameters)

Return a projection on named tuples that floors the selected scalar or array-valued
floating-point fields at the smallest positive normal value of their type.
"""
function PositiveValues(parameters)
    selected = parameters isa Symbol ? (parameters,) : Tuple(parameters)
    return function (values::NamedTuple)
        return merge(values, NamedTuple{selected}(map(selected) do key
            value = values[key]
            max.(value, floatmin(eltype(value)))
        end))
    end
end

function _bounded_values(low, high)
    isfinite(low) && isfinite(high) && low <= high ||
        throw(ArgumentError("expected finite ordered bounds"))
    return values -> clamp.(values, low, high)
end

"""
    ConductanceBounds(low, high)

Return a projection that clamps scalar or array-valued conductances to a nonnegative
device range in siemens.
"""
function ConductanceBounds(low, high)
    low >= 0 || throw(ArgumentError("expected nonnegative conductance bounds"))
    return _bounded_values(low, high)
end

function _discrete_projection(values)
    levels = sort!(unique(collect(values)))
    !isempty(levels) && all(isfinite, levels) ||
        throw(ArgumentError("expected a nonempty collection of finite levels"))
    return values -> _nearest_level.(values, Ref(levels))
end

function _nearest_level(value, levels)
    upper = searchsortedfirst(levels, value)
    upper <= 1 && return first(levels)
    upper > length(levels) && return last(levels)
    lower = upper - 1
    return value - levels[lower] <= levels[upper] - value ? levels[lower] : levels[upper]
end

"""
    PreferredValues(series)

Return a projection that rounds scalar or array-valued components to the nearest
member of a collection of nominal values. Ties use the lower value.
"""
PreferredValues(series) = _discrete_projection(series)

"""
    ProgrammingLevels(levels)

Return a projection that rounds scalar or array-valued settings to the nearest
programmable state. Ties use the lower state.
"""
ProgrammingLevels(levels) = _discrete_projection(levels)

"""
    CurrentBudget(limit)

Return a projection that proportionally scales nonnegative supply currents in amperes
when their sum exceeds `limit`.
"""
function CurrentBudget(limit)
    isfinite(limit) && limit >= 0 || throw(ArgumentError("expected a nonnegative finite current limit"))
    return function (currents)
        all(x -> isfinite(x) && x >= 0, currents) ||
            throw(ArgumentError("expected nonnegative finite supply currents"))
        total = sum(currents)
        return total > limit ? (currents .* (limit / total)) : copy(currents)
    end
end

"""
    SupplyLimits(low, high)

Return a projection that clamps scalar or array-valued operating voltages to supply rails.
"""
SupplyLimits(low, high) = _bounded_values(low, high)

"""
    SymmetricCouplings(parameters)

Return a projection on named tuples that averages each selected square matrix with
its transpose to tie reciprocal connections.
"""
function SymmetricCouplings(parameters)
    selected = parameters isa Symbol ? (parameters,) : Tuple(parameters)
    return function (values::NamedTuple)
        return merge(values, NamedTuple{selected}(map(selected) do key
            matrix = values[key]
            matrix isa AbstractMatrix && size(matrix, 1) == size(matrix, 2) ||
                throw(DimensionMismatch("expected a square coupling matrix for $key"))
            matrix ./ 2 .+ transpose(matrix) ./ 2
        end))
    end
end

"""
    ProgrammingLimits(; step, rate)

Return `(previous, proposed, elapsed) -> updated`. Bound each change by both `step`
and `rate * elapsed`, where elapsed time is measured in seconds.
"""
function ProgrammingLimits(; step, rate)
    all(x -> isfinite(x) && x >= 0, (step, rate)) ||
        throw(ArgumentError("expected nonnegative finite programming limits"))
    return function (previous, proposed, elapsed)
        isfinite(elapsed) && elapsed >= 0 || throw(ArgumentError("expected nonnegative finite elapsed time"))
        limit = min(step, rate * elapsed)
        return previous .+ clamp.(proposed .- previous, -limit, limit)
    end
end
