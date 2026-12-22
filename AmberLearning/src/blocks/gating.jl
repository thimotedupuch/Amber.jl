"""
    AnalogMultiplier(; scale)

Produce a scaled product of two input signals, for example with a Gilbert cell.
"""
function AnalogMultiplier(; scale=1)
    return AnalogBlock(:AnalogMultiplier, (; scale, ninputs=2, noutputs=1);
        build=(b, inputs, outputs, gnd, name) -> begin
            _static_arity(inputs, outputs, 2, 1)
            Amber.add!(b, Amber.analog_multiplier(inputs[1], gnd, inputs[2], gnd,
                only(outputs), gnd; gain=scale); name)
        end)
end

"""
    VoltageControlledConductance(response)

Set branch conductance from the control voltage using the specified response. The
branch current is the product of the conductance and terminal voltage drop.
Connect the output to a load with a finite DC path.
"""
function VoltageControlledConductance(response)
    return AnalogBlock(:VoltageControlledConductance, (; response, ninputs=2, noutputs=1);
        build=(b, inputs, outputs, gnd, name) -> begin
            _static_arity(inputs, outputs, 2, 1)
            input, control = inputs
            out = only(outputs)
            _static_gate!(b, input, out, control, gnd, response,
                v -> _static_gate_slope(response, v), name)
        end)
end

"""
    GatedIntegrator(C; input_gate, leak_gate)

The first input drives a capacitor through an input conductance. The second
and third inputs control the charging and leakage conductances respectively.
The supplied responses map control voltages to conductance in siemens. A
1 pS shunt establishes the DC reference when both gates are off.
"""
function GatedIntegrator(C; input_gate=v -> max(v, 0), leak_gate=v -> max(v, 0))
    _static_positive((C,))
    return AnalogBlock(:GatedIntegrator, (; C, input_gate, leak_gate, ninputs=3, noutputs=1);
        build=(b, inputs, outputs, gnd, name) -> begin
            _static_arity(inputs, outputs, 3, 1)
            drive, charge, leak = inputs
            out = only(outputs)
            Amber.add!(b, Amber.capacitor(out, gnd; value=C); name=Symbol(name, :_C))
            _static_branch!(b, out, gnd, 1e-12, Symbol(name, :_shunt))
            _static_gate!(b, drive, out, charge, gnd, input_gate,
                control -> _static_gate_slope(input_gate, control), Symbol(name, :_charge))
            _static_gate!(b, out, gnd, leak, gnd, leak_gate,
                control -> _static_gate_slope(leak_gate, control), Symbol(name, :_leak))
        end)
end

"""
    SampleAndHold(C; initial_voltage)

Track the input while positive sample control closes the switch. The storage
capacitor has the specified initial voltage and leaks toward the input voltage
through the switch's finite off conductance.
"""
function SampleAndHold(C; initial_voltage=0)
    _static_positive((C,))
    return AnalogBlock(:SampleAndHold, (; C, initial_voltage, ninputs=2, noutputs=1);
        build=(b, inputs, outputs, gnd, name) -> begin
            _static_arity(inputs, outputs, 2, 1)
            out = only(outputs)
            Amber.add!(b, Amber.capacitor(out, gnd; value=C, initial_voltage); name=Symbol(name, :_C))
            _static_branch!(b, inputs[1], out, 1e-12, Symbol(name, :_off))
            _static_gate!(b, inputs[1], out, inputs[2], gnd, v -> v > 0 ? 1e3 - 1e-12 : 0.0,
                zero, Symbol(name, :_switch))
        end)
end

"""
    AnalogGate(; on_conductance, off_conductance)

Control signal transmission between two terminals using a separate gate input.
Positive control voltage selects the on conductance. With zero off
conductance, the receiving circuit supplies its own DC reference.
"""
function AnalogGate(; on_conductance, off_conductance)
    _static_nonnegative((on_conductance, off_conductance))
    _static_ordered(off_conductance, on_conductance)
    response(v) = v > 0 ? on_conductance - off_conductance : zero(off_conductance)
    return AnalogBlock(:AnalogGate, (; on_conductance, off_conductance, ninputs=2, noutputs=1);
        build=(b, inputs, outputs, gnd, name) -> begin
            _static_arity(inputs, outputs, 2, 1)
            _static_branch!(b, inputs[1], only(outputs), off_conductance, Symbol(name, :_off))
            _static_gate!(b, inputs[1], only(outputs), inputs[2], gnd, response, zero, name)
        end)
end

function _static_gate_slope(response, v)
    delta = cbrt(eps(float(one(v)))) * max(abs(v), one(v))
    return (response(v + delta) - response(v - delta)) / (2delta)
end

function _static_gate!(b, input, out, control, gnd, response, slope, name)
    source = Amber.behavioral_current_source(((input, out), (control, gnd)), input, out;
        current=(v, t) -> v[1] * response(v[2]),
        gradient=(v, t) -> (response(v[2]), v[1] * slope(v[2]), zero(v[3]), zero(v[4])))
    Amber.add!(b, source; name)
end
