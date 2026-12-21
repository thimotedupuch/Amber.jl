"""
    AnalogMultiplier(; scale)

Produce a scaled product of two input signals, for example with a Gilbert cell.
"""
function AnalogMultiplier end

"""
    VoltageControlledConductance(response)

Set branch conductance from the control voltage using the specified response.
"""
function VoltageControlledConductance end

"""
    GatedIntegrator(C; input_gate, leak_gate)

Control charging and leakage independently to vary memory retention.
"""
function GatedIntegrator end

"""
    SampleAndHold(C; initial_voltage)

Track the input while a sampling switch conducts and retain charge while open.
"""
function SampleAndHold end

"""
    AnalogGate(; on_conductance, off_conductance)

Control signal transmission between two terminals using a separate gate input.
"""
function AnalogGate end
