"""
    calibration_step!(program!, measure, rng, levels, lower, upper;
                      step=1, method=:spsa, perturbation=1, gain=1, cost=identity, readback=nothing)

Run two matched measurements on a programmable device. `program!(phase, levels)`
receives tuples in the caller's units. `measure()` reads the programmed device.
Use `cost(observation)` to reduce a readout to a finite scalar. Both probes
use the same stimulus. The caller owns the RNG and resumes with the returned
levels and the next step number. SPSA reserves one perturbation of headroom
and uses gain / √step. The random baseline compares a uniform draw to the
current setting. Optional `readback(receipt)` extracts measured levels from
the programmer's return value. SPSA then uses the measured probe separation
and returns the measured commit. Restoration is attempted on probe or commit failure.
"""
function calibration_step!(program!, measure, rng::Random.AbstractRNG, levels, lower, upper;
        step::Integer = 1, method::Symbol = :spsa, perturbation::Real = 1,
        gain::Real = 1, cost = identity, readback = nothing)
    step > 0 || throw(ArgumentError("step must be positive"))
    method in (:spsa, :random) || throw(ArgumentError("unknown calibration method"))
    n = length(levels)
    n == length(lower) == length(upper) || throw(DimensionMismatch("one interval per level required"))
    n > 0 || throw(ArgumentError("empty calibration"))
    x, lo, hi = map(v -> Tuple(Float64.(v)), (levels, lower, upper))
    all(isfinite, (x..., lo..., hi...)) && all(lo .<= x) && all(x .<= hi) ||
        throw(ArgumentError("levels must be finite and inside their bounds"))
    if method === :spsa
        _positive(gain) && _positive(perturbation) || throw(ArgumentError("invalid gain or perturbation"))
        direction = ntuple(_ -> rand(rng, (-1, 1)), n)
        plus, minus = x .+ perturbation .* direction, x .- perturbation .* direction
        all(plus .!= minus) && all(min.(plus, minus) .>= lo) && all(max.(plus, minus) .<= hi) ||
            throw(ArgumentError("probes need distinct, in-range levels"))
    else
        plus = lo .+ ntuple(_ -> rand(rng), n) .* (hi .- lo)
        minus = x
    end
    function apply_levels(phase, values)
        receipt = program!(phase, values)
        isnothing(readback) && return values
        measured = Tuple(Float64.(readback(receipt)))
        length(measured) == n || throw(DimensionMismatch("one reading per programmed level required"))
        all(isfinite, measured) && all(lo .<= measured) && all(measured .<= hi) ||
            throw(ArgumentError("invalid programming readback during $phase"))
        return measured
    end
    function probe(phase, values)
        measured = apply_levels(phase, values)
        observation = measure()
        value = cost(observation)
        value isa Real && isfinite(value) || throw(ArgumentError("invalid measurement cost"))
        return (; observation, value, measured)
    end
    a, b = try
        (probe(:plus, plus), probe(:minus, minus))
    finally
        apply_levels(:restore, x)
    end
    if method === :spsa
        separation = a.measured .- b.measured
        all(!iszero, separation) || throw(ArgumentError("probe levels coincide after programming"))
        gradient = (a.value - b.value) ./ separation
        all(isfinite, gradient) || throw(ArgumentError("nonfinite gradient"))
        next = clamp.(x .- (gain / sqrt(step)) .* gradient, lo .+ perturbation, hi .- perturbation)
    else
        next = a.value < b.value ? a.measured : x
    end
    committed = try
        apply_levels(:commit, next)
    catch
        apply_levels(:restore, x)
        rethrow()
    end
    return (; levels = committed, requested = next, a = a.observation, b = b.observation,
        probes = (plus = a.measured, minus = b.measured), step, cell_writes = 4n)
end

"""
    calibration_step!(device::Ref, writer::PulseWriter, measure, rng, levels;
                      cells, gains, perturbation, gain, ...)

Calibrate selected Hopfield cells in siemens using bounded write-and-verify
commands. Pass a `Ref(network)` and a zero-argument acquisition callback.
The caller supplies the initial readings in the order of `cells`. Fixed
`gains` cover the entire array. Each command updates the reference, including
partial writes. Unverified commands abort the step. On failure check the
device before continuing, since restoration also has a finite pulse budget.
The receipt counts actual pulses and reads separately from requested writes.
"""
function calibration_step!(device::Ref{<:HopfieldCrossbar}, writer::PulseWriter, measure,
        rng::Random.AbstractRNG, levels; cells = eachindex(device[].conductances),
        gains = ones(length(device[].conductances)), perturbation::Real, gain::Real,
        step::Integer = 1, method::Symbol = :spsa, cost = identity)
    indices = collect(cells)
    indices isa AbstractVector || throw(ArgumentError("expected a list of cell indices"))
    n = length(indices)
    n == length(levels) || throw(DimensionMismatch("one initial level per selected cell required"))
    allunique(indices) && all(i -> i isa Integer && !(i isa Bool) &&
        checkbounds(Bool, device[].conductances, i), indices) ||
        throw(ArgumentError("expected unique cell indices in the array"))
    indices = Int.(indices)
    selected = falses(length(device[].conductances))
    selected[indices] .= true
    lo, hi = device[].conductance_range
    commands = NamedTuple[]
    function program!(phase, values)
        targets = fill(lo, length(selected))
        targets[indices] .= values
        receipt = write_verify(writer, device[], targets; rng, gains, selected)
        device[] = receipt.network
        all(receipt.verified[indices]) || throw(ArgumentError("unverified pulse command during $phase"))
        measured = Tuple(Float64.(receipt.measured[indices]))
        push!(commands, (; phase, measured, pulses = sum(receipt.pulses), reads = sum(receipt.reads)))
        return measured
    end
    result = calibration_step!(program!, measure, rng, levels, fill(lo, n), fill(hi, n);
        perturbation, gain, step, method, cost, readback = identity)
    return (; result..., commands, pulses = sum(c.pulses for c in commands),
        reads = sum(c.reads for c in commands))
end
