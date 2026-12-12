"""
    LoadedRC(; resistance=100e3, capacitance=5e-9, load=200e3)

Two identical passive RC sections in series. Each series resistor (Ω) feeds
a capacitor (F) to ground. A load resistor (Ω) shunts the second capacitor.
The second section draws current from the first. For an ideal voltage input
the DC gain is `load / (load + 2 * resistance)`.
"""
struct LoadedRC
    resistance::Float64
    capacitance::Float64
    load::Float64

    function LoadedRC(; resistance::Real = 100e3, capacitance::Real = 5e-9, load::Real = 200e3)
        r, c, l = Float64.((resistance, capacitance, load))
        all(_positive, (r, c, l)) ||
            throw(ArgumentError("resistance, capacitance and load must be finite and positive"))
        return new(r, c, l)
    end
end

ports(::LoadedRC) = (inputs = (:input,), references = (:ground,), outputs = (:output,))

function instantiate!(b::CircuitBuilder, block::LoadedRC; name::Symbol, input, ground)
    for i in 1:2
        filtered = node!(b, Symbol(name, :_rc, i))
        add!(b, Amber.resistor(input, filtered; value = block.resistance); name = Symbol(name, :_R, i))
        add!(b, capacitor(filtered, ground; value = block.capacitance); name = Symbol(name, :_C, i))
        input = filtered
    end
    add!(b, Amber.resistor(input, ground; value = block.load); name = Symbol(name, :_load))
    Amber.observe!(b, Amber.voltage(input); name)
    return (; output = input)
end

function _loaded_batch(simulate, step, loading, inputs, scales)
    # Backward Euler nodal equations divided by C/dt, with h = dt/(RC).
    # [1+2h  -h; -h  1+h(1+R/load)] v_new = v_old + [h*input; 0].
    h = step ./ reshape(scales, 1, :)
    a = 1 .+ 2 .* h
    d = 1 .+ (1 + loading) .* h
    det = a .* d .- h .* h
    return simulate(inputs, h, d ./ det, h ./ det, a ./ det)
end

function _loaded_step(v1, v2, stimulus, h, m11, m12, m22)
    rhs = v1 .+ h .* stimulus
    return m11 .* rhs .+ m12 .* v2, m12 .* rhs .+ m22 .* v2
end

function _loaded_loop(inputs, h, m11, m12, m22)
    output = similar(inputs, size(inputs, 1), length(h), size(inputs, 2))
    v1 = zero(output[:, :, 1])
    v2 = zero(v1)
    for t in axes(inputs, 2)
        v1, v2 = _loaded_step(v1, v2, inputs[:, t], h, m11, m12, m22)
        output[:, :, t] = v2
    end
    return output
end

"""
    rc_batch(block::LoadedRC, dt, inputs, scales)

Simulate both coupled nodes from zero volts by backward Euler. Positive scales
multiply both capacitances. Each input row specifies end-of-step voltages of
an ideal source. Output volts are indexed by sample, variation and step.
The only output load modeled here is the block's own shunt resistor.
"""
function rc_batch(block::LoadedRC, dt::Real, inputs, scales)
    step = _check_rc_batch(block, dt, inputs, scales)
    all(_positive, scales) || throw(ArgumentError("RC scales must be finite and positive"))
    T = eltype(inputs)
    return _loaded_batch(_loaded_loop, T(step), T(block.resistance / block.load), inputs, scales)
end
