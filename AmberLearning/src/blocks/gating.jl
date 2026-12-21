"""
    AnalogMultiplier(; scale)

Produce a scaled product of two input signals, for example with a Gilbert cell.
"""
function AnalogMultiplier(; scale=1)
    return AnalogBlock(:AnalogMultiplier, (; scale), (x, y) -> scale .* x .* y;
        build=(b, inputs, outputs, gnd, name) -> begin
            _static_arity(inputs, outputs, 2, 1)
            Amber.add!(b, Amber.analog_multiplier(inputs[1], gnd, inputs[2], gnd,
                only(outputs), gnd; gain=scale); name)
        end)
end

"""
    VoltageControlledConductance(response)

Set branch conductance from the control voltage using the specified response. Call
`block(voltage_drop, control_voltage)` for the resulting branch current.
"""
function VoltageControlledConductance(response)
    function evaluate(drop, control)
        G = response(control)
        _static_nonnegative((G,))
        return G * drop
    end
    return AnalogBlock(:VoltageControlledConductance, (; response), evaluate;
        build=(b, inputs, outputs, gnd, name) -> begin
            _static_arity(inputs, outputs, 2, 1)
            input, control = inputs
            out = only(outputs)
            _static_gate!(b, input, out, control, gnd, response, v -> begin
                delta = cbrt(eps(float(one(v)))) * max(abs(v), one(v))
                (response(v + delta) - response(v - delta)) / (2delta)
            end, name)
        end)
end

"""
    GatedIntegrator(C; input_gate, leak_gate)

Control charging and leakage independently to vary memory retention. One backward
Euler step is `block(previous_voltage, current, dt; input_control=1, leak_control=0)`.
"""
function GatedIntegrator(C; input_gate=identity, leak_gate=identity)
    _static_positive((C,))
    return AnalogBlock(:GatedIntegrator, (; C, input_gate, leak_gate),
        (v, current, dt; input_control=1, leak_control=0) -> begin
            leak = leak_gate(leak_control)
            _static_nonnegative((dt, leak))
            (v + dt * input_gate(input_control) * current / C) / (1 + dt * leak / C)
        end)
end

"""
    SampleAndHold(C; initial_voltage)

Track the input while a sampling switch conducts and retain charge while open. The
ideal update is `block(input_voltage, sample, previous_voltage=initial_voltage)`.
"""
function SampleAndHold(C; initial_voltage=0)
    _static_positive((C,))
    return AnalogBlock(:SampleAndHold, (; C, initial_voltage),
        (x, sample, previous=initial_voltage) -> ifelse.(sample .> 0, x, previous);
        build=(b, inputs, outputs, gnd, name) -> begin
            _static_arity(inputs, outputs, 2, 1)
            out = only(outputs)
            Amber.add!(b, Amber.capacitor(out, gnd; value=C, initial_voltage); name=Symbol(name, :_C))
            _static_gate!(b, inputs[1], out, inputs[2], gnd, v -> v > 0 ? 1e3 : 1e-12,
                zero, Symbol(name, :_switch))
        end)
end

"""
    AnalogGate(; on_conductance, off_conductance)

Control signal transmission between two terminals using a separate gate input.
`block(voltage_drop, control_voltage)` returns branch current. Positive control
voltage selects the on conductance.
"""
function AnalogGate(; on_conductance, off_conductance)
    _static_nonnegative((on_conductance, off_conductance))
    _static_ordered(off_conductance, on_conductance)
    response(v) = v > 0 ? on_conductance : off_conductance
    return AnalogBlock(:AnalogGate, (; on_conductance, off_conductance),
        (drop, control) -> drop .* response.(control);
        build=(b, inputs, outputs, gnd, name) -> begin
            _static_arity(inputs, outputs, 2, 1)
            _static_gate!(b, inputs[1], only(outputs), inputs[2], gnd, response, zero, name)
        end)
end

function _static_gate!(b, input, out, control, gnd, response, slope, name)
    source = Amber.behavioral_current_source(((input, out), (control, gnd)), input, out;
        current=(v, t) -> v[1] * response(v[2]),
        gradient=(v, t) -> (response(v[2]), v[1] * slope(v[2]), zero(v[3]), zero(v[4])))
    Amber.add!(b, source; name)
end
