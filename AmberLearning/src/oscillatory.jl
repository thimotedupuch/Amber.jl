using LinearAlgebra: Symmetric, cholesky, issuccess

"""
    oscillatory_conductances(patterns; coupling = 24e-6)

Program a projection-rule associative memory. Each column of `patterns`
is a binary pattern in {-1, +1}. The returned symmetric conductance banks
(in siemens) include an extra first oscillator, the phase reference.
"""
function oscillatory_conductances(
        patterns::AbstractMatrix;
        coupling::Real = 24.0e-6
    )
    size(patterns, 1) > 0 && size(patterns, 2) > 0 ||
        throw(ArgumentError("provide at least one nonempty pattern"))
    all(x -> x == -1 || x == 1, patterns) ||
        throw(ArgumentError("patterns must contain only -1 and +1"))
    scale = Float64(coupling)
    isfinite(scale) && scale > 0 || throw(ArgumentError("coupling must be finite and positive"))

    encoded = vcat(ones(1, size(patterns, 2)), Float64.(patterns))
    gram = cholesky(Symmetric(encoded' * encoded); check = false)
    issuccess(gram) || throw(ArgumentError("pattern columns must be linearly independent with the reference bit"))
    weights = scale .* (encoded * (gram \ encoded'))
    weights = (weights + weights') ./ 2
    for i in axes(weights, 1)
        weights[i, i] = 0.0
    end
    return (gplus = max.(weights, 0.0), gminus = max.(-weights, 0.0))
end

function _validate_oscillatory_banks(parameters, count)
    for bank in (parameters.gplus, parameters.gminus)
        size(bank) == (count, count) ||
            throw(DimensionMismatch("each conductance bank needs one row and column per oscillator, including the reference"))
        all(v -> v isa Real && isfinite(Float64(v)) && v >= 0, bank) ||
            throw(ArgumentError("conductances must be finite and nonnegative"))
        bank == transpose(bank) && all(i -> iszero(bank[i, i]), 1:count) ||
            throw(ArgumentError("conductance banks must be symmetric with zero diagonal"))
    end
    return nothing
end

function _quadrature_oscillator!(b, g, unity, x, y, angle, capacitance, rotation, radial)
    add!(b, capacitor(x, g; value = capacitance, initial_voltage = cos(angle)))
    add!(b, capacitor(y, g; value = capacitance, initial_voltage = sin(angle)))
    # Bias paths provide a DC reference even for an isolated oscillator.
    add!(b, conductance(x, g; value = 10.0e-9))
    add!(b, conductance(y, g; value = 10.0e-9))

    # The radial current implements gᵣ (1 − x² − y²) times each quadrature.
    xx, radius, gain = node!(b), node!(b), node!(b)
    add!(b, analog_multiplier(x, g, x, g, xx, g))
    add!(b, analog_multiplier(y, g, y, g, radius, xx))
    add!(b, voltage_controlled_voltage_source(radius, g, gain, unity; gain = -1.0))
    for voltage in (x, y)
        feedback = node!(b)
        add!(b, analog_multiplier(gain, g, voltage, g, feedback, g))
        add!(b, Amber.transconductance(feedback, g, g, voltage; gm = radial))
    end

    # Quadrature currents rotate (x, y) at the natural frequency.
    add!(b, Amber.transconductance(y, g, x, g; gm = rotation))
    add!(b, Amber.transconductance(x, g, g, y; gm = rotation))
    return nothing
end

function _conductance_quadrature!(b, g, nodes, parameters, prefix)
    inverted = Dict{Int, eltype(nodes)}()
    n = length(nodes)
    for i in 1:n, j in (i + 1):n
        plus, minus = parameters.gplus[i, j], parameters.gminus[i, j]
        if plus > 0
            name = Symbol(:Gplus_, prefix, :_, i, :_, j)
            add!(b, conductance(nodes[i], nodes[j]; value = Float64(plus)); name)
        end
        if minus > 0
            counterpart = get!(inverted, j) do
                port = node!(b)
                # Reversed secondary preserves reciprocity while inverting the voltage.
                add!(b, Amber.ideal_transformer(nodes[j], g, g, port))
                port
            end
            name = Symbol(:Gminus_, prefix, :_, i, :_, j)
            add!(b, conductance(nodes[i], counterpart; value = Float64(minus)); name)
        end
    end
    return nothing
end

"""
    oscillatory_circuit(parameters, phases; frequency=1e3, capacitance=10e-9, radial=240e-6)

Build a reciprocal Amber circuit of self-sustaining quadrature oscillators.
`phases` contains one initial phase in radians per pixel. The reference
oscillator starts at zero phase. Inputs set capacitor initial voltages.
"""
function oscillatory_circuit(
        parameters, phases::AbstractVector;
        frequency::Real = 1.0e3, capacitance::Real = 10.0e-9, radial::Real = 240.0e-6
    )
    !isempty(phases) && all(x -> x isa Real && isfinite(Float64(x)), phases) ||
        throw(ArgumentError("provide finite initial phases"))
    f, c, r = Float64(frequency), Float64(capacitance), Float64(radial)
    rotation = c * (2π * f)
    all(x -> x > 0 && isfinite(x), (f, c, r, rotation)) ||
        throw(ArgumentError("oscillator parameters must be finite and positive"))

    count = length(phases) + 1
    _validate_oscillatory_banks(parameters, count)
    b = CircuitBuilder(:OscillatoryMemory)
    g = ground!(b, :gnd)
    unity = node!(b, :radial_reference)
    add!(b, voltage_source(unity, g; dc = 1.0); name = :RadialReference)
    x = _nodes!(b, :oscillator_x, count)
    y = _nodes!(b, :oscillator_y, count)
    for (i, phase) in enumerate(vcat(0.0, Float64.(phases)))
        _quadrature_oscillator!(b, g, unity, x[i], y[i], phase, c, rotation, r)
    end
    _conductance_quadrature!(b, g, x, parameters, :x)
    _conductance_quadrature!(b, g, y, parameters, :y)
    return finish(b)
end

"""
    oscillatory_recall(parameters, phases; cycles=15, steps_per_cycle=96, kwargs...)

Simulate the circuit and decode pixels from their phase relative to the
reference oscillator. The stored patterns enter the circuit via its
conductances. Returns the transient and relative-phase cosines for all samples.
The circuit uses at least 96 integration steps per cycle, independently
of the readout grid.
"""
function oscillatory_recall(
        parameters, phases::AbstractVector;
        cycles::Int = 15, steps_per_cycle::Int = 96, frequency::Real = 1.0e3, kwargs...
    )
    cycles >= 1 && steps_per_cycle >= 16 ||
        throw(ArgumentError("provide at least one cycle and sixteen steps per cycle"))
    design = oscillatory_circuit(parameters, phases; frequency, kwargs...)
    period = inv(Float64(frequency))
    samples = period / steps_per_cycle
    subdivisions = cld(96, steps_per_cycle)
    trace = Amber.transient(
        design, 0.0 => cycles * period;
        initial = :discharged, adaptive = false, method = :trapezoidal,
        max_step = samples / subdivisions, saveat = samples,
    )

    count = length(phases) + 1
    quadrature(axis) = stack(
        (Amber.ustrip.(Amber.V, Amber.voltage(trace, Symbol(:oscillator_, axis, :_, i))) for i in 1:count);
        dims = 1,
    )
    x, y = quadrature(:x), quadrature(:y)
    amplitude = hypot.(x, y)
    in_phase = x[2:end, :] .* x[1:1, :] .+ y[2:end, :] .* y[1:1, :]
    # An oscillator at the origin has no defined phase.
    norm = amplitude[2:end, :] .* amplitude[1:1, :]
    similarity = in_phase ./ norm
    pixels = vec(ifelse.(similarity[:, end] .>= 0, 1, -1))
    all(isfinite, similarity[:, end]) || error("phase readout failed because at least one oscillator stopped")
    return (; design, trace, similarity, amplitude, pixels)
end
