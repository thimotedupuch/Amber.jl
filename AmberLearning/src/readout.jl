@subcircuit LearningSampleHold(input, output, clock, reference) begin
    memory = node()
    Sampler = analog_switch(
        input, memory, clock, reference;
        model = SmoothSwitch(ron = 100.0, roff = 1.0e12, transition = 0.02)
    )
    Hold = capacitor(memory, reference; value = 10.0e-9)
    Buffer = voltage_controlled_voltage_source(memory, reference, output, reference)
end

"""Zero-volt input clamp and ideal current-to-voltage gain in ohms."""
struct Transimpedance
    resistance::Float64
    function Transimpedance(resistance::Real = 1e3)
        r = Float64(resistance)
        _positive(r) || throw(ArgumentError("transresistance must be finite and positive"))
        return new(r)
    end
end

"""Clocked 10 nF storage capacitor behind a finite-resistance switch and ideal buffer."""
struct SampleHold end

"""Series voltage adder. The first input carries the output load current."""
struct AnalogSum end

ports(::Transimpedance) = (inputs = (:input,), references = (:ground,), outputs = (:output,))
ports(::SampleHold) = (inputs = (:input, :clock), references = (:ground,), outputs = (:output,))
ports(::AnalogSum) = (inputs = (:left, :right), references = (:ground,), outputs = (:output,))

# Use the same stamps in standalone blocks and in the audited adjoint, where
# output nodes and device names are allocated by the routing controller.
function _stamp!(b, block::Transimpedance, input, output, g, reference, name)
    probe = add!(b, voltage_source(input, g); name = reference)
    add!(b, current_controlled_voltage_source(probe, output, g;
        transresistance = block.resistance); name)
    return probe
end

_stamp!(b, ::SampleHold, input, output, clock, g, name) =
    instance!(b, LearningSampleHold(input, output, clock, g); instance_name = name)

_stamp!(b, ::AnalogSum, left, right, output, g; kwargs...) =
    add!(b, voltage_controlled_voltage_source(right, g, output, left); kwargs...)

function _block_output!(b, name)
    output = node!(b, Symbol(name, :_out))
    Amber.observe!(b, Amber.voltage(output); name)
    return output
end

function instantiate!(b::CircuitBuilder, block::Transimpedance; name::Symbol, input, ground)
    output = _block_output!(b, name)
    probe = _stamp!(b, block, input, output, ground, Symbol(name, :_zero), name)
    return (; output, probe)
end

function instantiate!(b::CircuitBuilder, block::SampleHold; name::Symbol, input, clock, ground)
    output = _block_output!(b, name)
    _stamp!(b, block, input, output, clock, ground, name)
    return (; output)
end

function instantiate!(b::CircuitBuilder, block::AnalogSum; name::Symbol, left, right, ground)
    output = _block_output!(b, name)
    _stamp!(b, block, left, right, output, ground; name)
    return (; output)
end

"""
Gated local integrator. A multiplier gates the input with a 0/1 V clock,
a transconductor charges a capacitor, and an ideal buffer isolates its load.
A 1 pS shunt fixes the DC reference. The integrated voltage is proportional
to the signed input area with gain gm/C in inverse seconds.
"""
struct LocalAccumulator
    gm::Float64
    capacitance::Float64
    function LocalAccumulator(; gm::Real = 10e-6, capacitance::Real = 10e-9)
        all(_positive, Float64.((gm, capacitance))) || throw(ArgumentError("invalid accumulator gm or C"))
        return new(gm, capacitance)
    end
end

ports(::LocalAccumulator) = (inputs = (:input, :clock), references = (:ground,), outputs = (:output,))

function instantiate!(b::CircuitBuilder, block::LocalAccumulator; name::Symbol, input, clock, ground)
    output = _block_output!(b, name)
    gated = node!(b, Symbol(name, :_gated))
    memory = node!(b, Symbol(name, :_memory))
    add!(b, analog_multiplier(input, ground, clock, ground, gated, ground); name = Symbol(name, :_gate))
    add!(b, Amber.transconductance(gated, ground, ground, memory; gm = block.gm); name = Symbol(name, :_gm))
    add!(b, capacitor(memory, ground; value = block.capacitance); name = Symbol(name, :_C))
    add!(b, conductance(memory, ground; value = 1e-12); name = Symbol(name, :_leak))
    _gain!(b, ground, memory, output)
    return (; output, memory)
end
