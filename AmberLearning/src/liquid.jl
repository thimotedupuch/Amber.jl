"""Input-gated cell with unit capacitance, unit reversal voltage and conductances in S."""
struct LiquidCell
    leak::Float64
    gain::Float64
    feedback::Float64
    function LiquidCell(; leak::Real = 0.5, gain::Real = 2.0, feedback::Real = 0.0)
        l, w = Float64(leak), Float64(gain)
        all(_positive, (l, w)) || throw(ArgumentError("expected finite positive conductances"))
        isfinite(Float64(feedback)) && feedback >= 0 || throw(ArgumentError("invalid feedback"))
        new(l, w, feedback)
    end
end

"""
    liquid_circuit(cell, inputs, targets; duration=1.0)

Build an Amber design for equal-duration holds (seconds), starting at zero.
The source encodes sigmoid(input). Capacitor voltages store the state, its
forward derivatives, integrated squared error and three loss derivatives.
Feedback supplies a nonlinear shunt current proportional to squared voltage.
"""
function liquid_circuit(cell::LiquidCell, inputs::AbstractVector, targets::AbstractVector;
        duration::Real = 1.0)
    length(inputs) == length(targets) || throw(DimensionMismatch("one target per input"))
    x, y = collect(Float64, inputs), collect(Float64, targets)
    period = Float64(duration)
    !isempty(x) && all(isfinite, x) && all(isfinite, y) && _positive(period) ||
        throw(ArgumentError("expected finite nonempty sequences and positive duration"))
    b = CircuitBuilder(:LiquidCell)
    g = ground!(b)
    function drive(name, values)
        pin = node!(b, name)
        # Right endpoints belong to the completed hold, including roundoff at a knot.
        waveform = t -> values[clamp(ceil(Int, t / period - 32eps(Float64) * length(x)), 1, length(x))]
        add!(b, voltage_source(pin, g; dc = first(values), waveform))
        return pin
    end
    gate = drive(:gate, 1 ./ (1 .+ exp.(-x)))
    target = drive(:target, y)
    supply = node!(b, :supply)
    add!(b, voltage_source(supply, g; dc = 1.0))

    function integrator(name)
        pin = node!(b, name)
        add!(b, capacitor(pin, g; value = 1.0))
        return pin
    end
    function product(a, ref, c, other)
        out = node!(b)
        add!(b, analog_multiplier(a, ref, c, other, out, g))
        return out
    end
    inject(pin, plus, minus, scale) =
        add!(b, Amber.transconductance(plus, minus, g, pin; gm = scale))

    function accumulator(name)
        pin = integrator(name)
        # Provide a DC path for validation and cancel its current during integration.
        add!(b, conductance(pin, g; value = 1e-9))
        inject(pin, pin, g, 1e-9)
        return pin
    end

    v = integrator(:membrane)
    sl = integrator(:s_leak)
    sw = integrator(:s_gain)
    sf = integrator(:s_feedback)
    for pin in (v, sl, sw, sf)
        add!(b, conductance(pin, g; value = cell.leak))
        ref = pin == v ? supply : g
        inject(pin, product(gate, g, ref, pin), g, cell.gain)
        if cell.feedback > 0
            # The derivative of the shunt κv² contributes 2κv to every tangent.
            inject(pin, g, product(v, g, pin, g), (pin == v ? 1 : 2) * cell.feedback)
        end
    end
    inject(sf, g, product(v, g, v, g), 1.0)
    inject(sl, g, v, 1.0)
    inject(sw, product(gate, g, supply, v), g, 1.0)
    inject(accumulator(:loss), product(v, target, v, target), g, 1.0)
    for (name, s) in ((:grad_leak, sl), (:grad_gain, sw), (:grad_feedback, sf))
        inject(accumulator(name), product(v, target, s, g), g, 2.0)
    end
    return finish(b)
end

"""Run the liquid circuit with fixed backward Euler steps and read final capacitor values."""
function liquid_gradient(cell::LiquidCell, inputs, targets; duration::Real = 1.0,
        substeps::Integer = 64)
    substeps > 0 || throw(ArgumentError("substeps must be positive"))
    design = liquid_circuit(cell, inputs, targets; duration)
    trace = Amber.transient(design, 0.0 => length(inputs) * Float64(duration);
        initial = :discharged, adaptive = false, method = :bdf1,
        max_step = Float64(duration) / substeps)
    readout(name) = Amber.ustrip(Amber.V, last(Amber.voltage(trace, name)))
    return (; state = readout(:membrane), loss = readout(:loss),
        sensitivity = (leak = readout(:s_leak), gain = readout(:s_gain), feedback = readout(:s_feedback)),
        gradient = (leak = readout(:grad_leak), gain = readout(:grad_gain), feedback = readout(:grad_feedback)), trace)
end
