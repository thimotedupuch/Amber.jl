"""
    PulseWriter(; up=8, down=6, budget=64, read_noise=0, write_noise=0)

Behavioral nonvolatile writer. One nominal pulse changes at most `up` or `down`
levels. Shorten the final pulse to land on an integer level. The pulse
budget applies independently to each cell in each programming request.
Read noise is Gaussian in level units, write noise is a fractional Gaussian
standard deviation on each step. A pulse never reverses its commanded sign.
"""
struct PulseWriter
    up::Int
    down::Int
    budget::Int
    read_noise::Float64
    write_noise::Float64
    function PulseWriter(; up::Integer = 8, down::Integer = 6, budget::Integer = 64,
            read_noise::Real = 0, write_noise::Real = 0)
        up > 0 && down > 0 && budget >= 0 || throw(ArgumentError("invalid pulse sizes or budget"))
        all(x -> isfinite(Float64(x)) && x >= 0, (read_noise, write_noise)) ||
            throw(ArgumentError("noise scales must be nonnegative and finite"))
        return new(up, down, budget, read_noise, write_noise)
    end
end

"""
    write_verify(writer, network, requested; rng, gains, selected)

Apply bounded pulses to selected Hopfield cells, with targets in siemens.
Pass the same vector of positive per-cell `gains` across calls to model fixed
fabrication variation. `selected` is a Boolean mask. An unselected cell is
neither read nor written. The controller sees only rounded noisy readings.
`verified` reports its stopping decision, while `converged` compares the true
state against the quantized target for diagnostics. Durations are signed
fractions of a nominal full pulse. No device kinetics or energy are implied.
"""
function write_verify(writer::PulseWriter, network::HopfieldCrossbar, requested::AbstractVector;
        rng::Random.AbstractRNG = Random.default_rng(),
        gains = ones(length(network.conductances)), selected = trues(length(network.conductances)))
    axes(requested) == axes(gains) == axes(selected) == axes(network.conductances) ||
        throw(DimensionMismatch("one target, gain and selection flag per cell required"))
    eltype(selected) <: Bool || throw(ArgumentError("expected a Boolean selection mask"))
    all(isfinite, requested) || throw(ArgumentError("targets must be finite"))
    all(_positive, gains) || throw(ArgumentError("cell gains must be finite and positive"))
    lo, hi = network.conductance_range
    last = network.levels - 1
    lsb = (hi - lo) / last
    level(g) = round(Int, (clamp(g, lo, hi) - lo) / lsb)
    targets = level.(requested)
    current = level.(network.conductances)
    durations = [Float64[] for _ in current]
    measured = Vector{Union{Missing, Float64}}(missing, length(current))
    verified = falses(length(current))
    noise(scale) = iszero(scale) ? 0.0 : scale * randn(rng)
    quantize(x) = round(Int, clamp(x, 0, last))
    for i in eachindex(current)
        selected[i] || continue
        for attempt in 0:writer.budget
            reading = quantize(current[i] + noise(writer.read_noise))
            measured[i] = clamp(lo + reading * lsb, lo, hi)
            remaining = targets[i] - reading
            verified[i] = iszero(remaining)
            (verified[i] || attempt == writer.budget) && break
            step = clamp(remaining, -writer.down, writer.up)
            push!(durations[i], step / (step > 0 ? writer.up : writer.down))
            response = gains[i] * max(0.0, 1 + noise(writer.write_noise))
            current[i] = quantize(current[i] + step * response)
        end
    end
    updated = program_memristors(network, lo .+ current .* lsb)
    pulses = length.(durations)
    return (; network = updated, pulses, reads = pulses .+ selected, durations, measured, verified,
        clipped = (requested .< lo) .| (requested .> hi),
        converged = level.(updated.conductances) .== targets)
end
