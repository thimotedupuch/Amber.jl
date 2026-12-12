"""A passive crossbar. Entry (i, j) is the conductance from left[i] to right[j] in S."""
struct ReciprocalArray
    values::Matrix{Float64}
    function ReciprocalArray(values::AbstractMatrix{<:Real})
        g = Matrix{Float64}(values)
        !isempty(g) && all(_positive, g) || throw(ArgumentError("provide a nonempty positive conductance matrix"))
        return new(g)
    end
end

ports(::ReciprocalArray) = (bidirectional = (:left, :right), references = (), outputs = ())

function instantiate!(b::CircuitBuilder, block::ReciprocalArray; name::Symbol, left, right)
    size(block.values) == (length(left), length(right)) ||
        throw(DimensionMismatch("crossbar terminal count must match the conductance matrix"))
    names = Matrix{Symbol}(undef, size(block.values))
    for i in axes(names, 1), j in axes(names, 2)
        names[i, j] = Symbol(name, :_, i, :_, j)
        instantiate!(b, ProgrammableSynapse(block.values[i, j]); name = names[i, j], left = left[i], right = right[j])
    end
    return (; names)
end

"""Output nudge of strength beta × reference_conductance. Centered operation uses a signed clock."""
struct NudgePort
    strength::Float64
    centered::Bool
    function NudgePort(; beta::Real = 0.1, reference_conductance::Real = 100e-6, centered::Bool = false)
        strength = Float64(beta) * Float64(reference_conductance)
        _positive(beta) && _positive(strength) && _positive(inv(strength) - HOPFIELD_SWITCH.ron) ||
            throw(ArgumentError("invalid nudging conductance"))
        centered && beta >= 1 && throw(ArgumentError("centered nudging requires beta < 1"))
        return new(strength, centered)
    end
end

ports(::NudgePort) = (bidirectional = (:output,), inputs = (:target, :clock), references = (:ground,), outputs = ())

function instantiate!(b::CircuitBuilder, block::NudgePort; name::Symbol, output, target, clock, ground)
    load = node!(b, Symbol(name, :_load))
    if block.centered
        add!(b, analog_multiplier(output, target, clock, ground, load, ground); name = Symbol(name, :_error))
        add!(b, Amber.transconductance(load, ground, output, ground; gm = block.strength); name)
    else
        add!(b, Amber.resistor(output, load; value = inv(block.strength) - HOPFIELD_SWITCH.ron);
            name = Symbol(name, :_R))
        add!(b, analog_switch(load, target, clock, ground; model = HOPFIELD_SWITCH); name)
    end
    return (; load)
end
