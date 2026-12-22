function _memory_switch!(b, a, z, control, ground, ron, roff, threshold, name)
    model = Amber.EventSwitch(; threshold, ron, roff)
    Amber.add!(b, Amber.analog_switch(a, z, control, ground; model); name)
end

function _memory_cell!(b, drive, clock, store, ground, C, initial, ron, roff, threshold, name)
    Amber.add!(b, Amber.capacitor(store, ground; value=C, initial_voltage=initial);
        name=Symbol(name, :_capacitor))
    _memory_switch!(b, drive, store, clock, ground, ron, roff, threshold, Symbol(name, :_switch))
end

function _memory_parameters(C, ron, roff, threshold, initial_voltage)
    _static_positive((C, ron, roff))
    ron < roff && all(isfinite, (threshold, initial_voltage)) ||
        throw(ArgumentError("invalid switch or storage parameters"))
end

"""
    TrackAndHold(C; initial_voltage=0, ron=1, roff=1e12, threshold=0.5)

Connect data to a storage capacitor while the clock exceeds the threshold.
Inputs are data and clock. The output is the loaded storage voltage.
"""
function TrackAndHold(C; initial_voltage=0, ron=1, roff=1e12, threshold=0.5)
    _memory_parameters(C, ron, roff, threshold, initial_voltage)
    return AnalogBlock(:TrackAndHold, (; C, initial_voltage, ron, roff, threshold, ninputs=2, noutputs=1);
        build=(b, inputs, outputs, gnd, name) ->
            _memory_cell!(b, inputs[1], inputs[2], only(outputs), gnd, C, initial_voltage,
                          ron, roff, threshold, name))
end

"""
    SwitchedCapacitor(C; initial_voltage=0, ron=1, roff=1e12, threshold=0.5)

Switch a capacitor between data and output under separate acquisition and
transfer clocks. Inputs are data, acquisition clock and transfer clock. The
output requires a load with a finite DC path.
"""
function SwitchedCapacitor(C; initial_voltage=0, ron=1, roff=1e12, threshold=0.5)
    _memory_parameters(C, ron, roff, threshold, initial_voltage)
    return AnalogBlock(:SwitchedCapacitor, (; C, initial_voltage, ron, roff, threshold, ninputs=3, noutputs=1);
        build=(b, inputs, outputs, gnd, name) -> begin
            cell = Amber.node!(b, Symbol(name, :_storage))
            _memory_cell!(b, inputs[1], inputs[2], cell, gnd, C, initial_voltage,
                          ron, roff, threshold, name)
            _memory_switch!(b, cell, only(outputs), inputs[3], gnd, ron, roff, threshold,
                            Symbol(name, :_transfer))
        end)
end

"""
    ChargeSharing(C1, C2; initial_voltages=(0, 0), ron=1, roff=1e12, threshold=0.5)

Connect two precharged capacitors when the input clock crosses its threshold.
Both capacitor voltages are outputs. A shunt with conductance `1/roff`
on each capacitor sets the common-mode DC reference.
"""
function ChargeSharing(C1, C2; initial_voltages=(0, 0), ron=1, roff=1e12, threshold=0.5)
    _memory_parameters(C1, ron, roff, threshold, initial_voltages[1])
    _memory_parameters(C2, ron, roff, threshold, initial_voltages[2])
    return AnalogBlock(:ChargeSharing, (; C1, C2, initial_voltages, ron, roff, threshold, ninputs=1, noutputs=2);
        build=(b, inputs, outputs, gnd, name) -> begin
            for (i, C) in enumerate((C1, C2))
                Amber.add!(b, Amber.capacitor(outputs[i], gnd; value=C, initial_voltage=initial_voltages[i]);
                    name=Symbol(name, :_C, i))
                _static_branch!(b, outputs[i], gnd, inv(roff), Symbol(name, :_leak, i))
            end
            _memory_switch!(b, outputs[1], outputs[2], only(inputs), gnd, ron, roff, threshold, name)
        end)
end

"""
    AnalogRegister(C; kwargs...)

Two-phase master–slave analog register with data, acquisition clock and
transfer clock inputs. Pass switch and storage settings to `TrackAndHold`.
Clock phases must not overlap.
"""
function AnalogRegister(C; kwargs...)
    hold = TrackAndHold(C; kwargs...)
    return AnalogBlock(:AnalogRegister, (; hold, ninputs=3, noutputs=1);
        build=(b, inputs, outputs, gnd, name) -> begin
            master = Amber.node!(b, Symbol(name, :_master))
            driver = Amber.node!(b, Symbol(name, :_driver))
            _wire!(hold, b, inputs[1:2], [master], gnd, Symbol(name, :_acquire))
            _static_vcvs!(b, master, gnd, driver, gnd, 1, Symbol(name, :_buffer))
            _wire!(hold, b, [driver, inputs[3]], outputs, gnd, Symbol(name, :_transfer))
        end)
end

"""
    ShiftRegister(stages, C; kwargs...)

Cascade master–slave cells with common clock phases. Inputs are data and both
clock phases. Outputs are buffered stage taps.
"""
function ShiftRegister(stages::Integer, C; kwargs...)
    stages > 0 || throw(ArgumentError("expected at least one stage"))
    cell = AnalogRegister(C; kwargs...)
    return AnalogBlock(:ShiftRegister, (; stages, cell, ninputs=3, noutputs=stages);
        build=(b, inputs, outputs, gnd, name) -> begin
            drive = inputs[1]
            for (i, output) in enumerate(outputs)
                store = Amber.node!(b, Symbol(name, :_cell, i))
                _wire!(cell, b, [drive, inputs[2], inputs[3]], [store], gnd, Symbol(name, :_stage, i))
                _static_vcvs!(b, store, gnd, output, gnd, 1, Symbol(name, :_tap, i))
                drive = output
            end
        end)
end

"""
    MemoryBank(cells, C; kwargs...)

Store a shared input voltage in independently enabled capacitor cells. Inputs
are data followed by one write enable per cell. Outputs are buffered read taps.
"""
function MemoryBank(cells::Integer, C; kwargs...)
    cells > 0 || throw(ArgumentError("expected at least one cell"))
    hold = TrackAndHold(C; kwargs...)
    return AnalogBlock(:MemoryBank, (; cells, hold, ninputs=1+cells, noutputs=cells);
        build=(b, inputs, outputs, gnd, name) -> begin
            for (i, output) in enumerate(outputs)
                store = Amber.node!(b, Symbol(name, :_cell, i))
                _wire!(hold, b, [inputs[1], inputs[i + 1]], [store], gnd, Symbol(name, :_write, i))
                _static_vcvs!(b, store, gnd, output, gnd, 1, Symbol(name, :_read, i))
            end
        end)
end

"""
    ReadWriteController(; threshold=0.5)

Convert read and write requests into two enables. Write takes priority when
both requests exceed the threshold.
"""
function ReadWriteController(; threshold=0.5)
    return AnalogBlock(:ReadWriteController, (; threshold, ninputs=2, noutputs=2);
        build=(b, inputs, outputs, gnd, name) -> begin
            controls = ((inputs[1], gnd), (inputs[2], gnd))
            Amber.add!(b, Amber.behavioral_voltage_source(controls, outputs[1], gnd;
                voltage=(v, t) -> v[1] >= threshold && v[2] < threshold ? 1.0 : 0.0,
                gradient=_memory_zero_gradient); name=Symbol(name, :_read))
            _wire!(Threshold(threshold), b, [inputs[2]], [outputs[2]], gnd, Symbol(name, :_write))
        end)
end

_memory_zero_gradient(v, t) = map(zero, v)

"""
    EventDetector(low, high; tau=1e-6)

Produce a voltage flag for threshold crossings with hysteresis and finite
response time. The flag clears on crossing the lower threshold.
"""
function EventDetector(low, high; tau=1e-6)
    detector = SchmittTrigger(low, high; tau)
    return AnalogBlock(:EventDetector, (; low, high, tau, ninputs=1, noutputs=1); build=detector.build)
end
