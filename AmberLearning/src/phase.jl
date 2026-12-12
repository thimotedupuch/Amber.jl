"""Quadrature oscillator with frequency in Hz, capacitance in F and radial gain in S."""
struct QuadratureOscillator
    frequency::Float64
    capacitance::Float64
    radial::Float64
    function QuadratureOscillator(; frequency::Real = 1e3, capacitance::Real = 10e-9, radial::Real = 240e-6)
        f, c, r = Float64.((frequency, capacitance, radial))
        all(_positive, (f, c, r, c * (2π * f))) || throw(ArgumentError("invalid oscillator parameters"))
        return new(f, c, r)
    end
end

ports(::QuadratureOscillator) = (inputs = (), references = (:ground, :unity), outputs = (:x, :y))

function instantiate!(b::CircuitBuilder, block::QuadratureOscillator;
        name::Symbol, ground, unity, phase::Real = 0)
    angle = Float64(phase)
    isfinite(angle) || throw(ArgumentError("phase must be finite"))
    x, y = node!(b, Symbol(name, :_x)), node!(b, Symbol(name, :_y))
    Amber.observe!(b, Amber.voltage(x); name = Symbol(name, :_x))
    Amber.observe!(b, Amber.voltage(y); name = Symbol(name, :_y))
    _quadrature_oscillator!(b, ground, unity, x, y, angle, block.capacitance,
        block.capacitance * (2π * block.frequency), block.radial)
    return (; x, y)
end

"""Signed coupling in S. Negative couplings use reversed ideal transformers."""
struct ReciprocalCoupler
    value::Float64
    function ReciprocalCoupler(value::Real)
        isfinite(Float64(value)) || throw(ArgumentError("coupling must be finite"))
        return new(value)
    end
end

ports(::ReciprocalCoupler) = (bidirectional = (:left, :right), references = (:ground,), outputs = ())

function instantiate!(b::CircuitBuilder, block::ReciprocalCoupler; name::Symbol, ground, left, right)
    iszero(block.value) && return (;)
    for axis in (:x, :y)
        terminal = right[axis]
        if block.value < 0
            inverted = node!(b, Symbol(name, :_inv_, axis))
            add!(b, Amber.ideal_transformer(terminal, ground, ground, inverted);
                name = Symbol(name, :_transformer_, axis))
            terminal = inverted
        end
        add!(b, conductance(left[axis], terminal; value = abs(block.value)); name = Symbol(name, :_, axis))
    end
    return (;)
end

"""Analog dot product of two quadrature pairs, scaled by both amplitudes."""
struct PhaseReadout end
ports(::PhaseReadout) = (inputs = (:signal, :reference), references = (:ground,), outputs = (:output,))

function instantiate!(b::CircuitBuilder, ::PhaseReadout; name::Symbol, ground, signal, reference)
    output = _block_output!(b, name)
    product = node!(b, Symbol(name, :_xx))
    add!(b, analog_multiplier(signal.x, ground, reference.x, ground, product, ground);
        name = Symbol(name, :_x))
    add!(b, analog_multiplier(signal.y, ground, reference.y, ground, output, product);
        name = Symbol(name, :_y))
    return (; output)
end
