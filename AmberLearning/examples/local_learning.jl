using AmberLearning
import Amber

# Both rails see the same output, clocks and teacher. The local terminal
# drop is the only cell-specific signal used to charge each state capacitor.
function local_cell!(b, name, rail, output, ground, clocks)
    square = Amber.node!(b, Symbol(name, :_square))
    Amber.add!(b, Amber.analog_multiplier(rail, output, rail, output, square, ground))
    free = instantiate!(b, SampleHold(); name = Symbol(name, :_free), input = square,
        clock = clocks.free, ground)
    nudged = instantiate!(b, SampleHold(); name = Symbol(name, :_nudged), input = square,
        clock = clocks.nudged, ground)
    correction = Amber.node!(b, Symbol(name, :_correction))
    Amber.add!(b, Amber.voltage_controlled_voltage_source(free.output, nudged.output, correction, ground))
    state = instantiate!(b, LocalAccumulator(gm = 100e-6); name, ground,
        input = correction, clock = clocks.write)
    Amber.add!(b, Amber.voltage_controlled_resistor(rail, output, state.output, ground;
        rmin = 5e3, rmax = 35e3, transition = 0.25); name = Symbol(name, :_cell))
end

"""Run repeated free, nudged and write phases in a single Amber transient."""
function local_learning(; target = 0.1, cycles = 6, enabled = true, steps = 400)
    cycles > 0 && steps >= 200 || throw(ArgumentError("provide positive cycles and at least 200 steps per cycle"))
    isfinite(target) || throw(ArgumentError("target must be finite"))
    b = Amber.CircuitBuilder(:LocalLearning)
    ground = Amber.ground!(b)
    period = 4e-3
    function source(name, value; waveform = nothing)
        net = Amber.node!(b, name)
        Amber.add!(b, Amber.voltage_source(net, ground; dc = value, waveform); name)
        return net
    end
    function gate(name, start, duration; high = 1.0)
        waveform = Amber.Pulse(; high, frequency = inv(period), delay = start,
            duty_cycle = duration / period, rise = 20e-6, fall = 20e-6)
        return source(name, 0.0; waveform)
    end
    clocks = (free = gate(:sample_free, 1e-3, 0.5e-3),
        nudged = gate(:sample_nudged, 2.5e-3, 0.2e-3),
        write = gate(:write, 3.1e-3, 0.5e-3; high = enabled ? 1.0 : 0.0))
    output = Amber.node!(b, :output)
    Amber.add!(b, Amber.capacitor(output, ground; value = 5e-9))
    Amber.add!(b, Amber.conductance(output, ground; value = 50e-6))
    instantiate!(b, NudgePort(); name = :teacher, output, ground,
        target = source(:target, target), clock = gate(:nudge, 2e-3, 0.9e-3))
    local_cell!(b, :positive, source(:plus, 0.4), output, ground, clocks)
    local_cell!(b, :negative, source(:minus, -0.4), output, ground, clocks)
    trace = Amber.transient(Amber.finish(b), 0.0 => (cycles + 0.5) * period;
        initial = :discharged, adaptive = false, method = :bdf1, max_step = period / steps)
    # The host reads only after the transient has finished. The extra half
    # cycle measures a settled free output following the last write.
    samples = [searchsortedfirst(trace.axis, k * period + 1.6e-3) for k in 0:cycles]
    volts(node) = Amber.ustrip.(Amber.V, Amber.voltage(trace, node)[samples])
    predictions = volts(:output)
    return (; predictions, loss = (predictions .- target) .^ 2 ./ 2,
        positive = volts(:positive_memory), negative = volts(:negative_memory), trace)
end

if abspath(PROGRAM_FILE) == @__FILE__
    for target in (-0.1, 0.1), enabled in (false, true)
        result = local_learning(; target, enabled)
        @show target enabled result.predictions result.loss
    end
end
