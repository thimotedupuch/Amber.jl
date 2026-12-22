function _timing_source!(b, out, ground, waveform, name)
    Amber.add!(b, Amber.voltage_source(out, ground; dc=waveform(0.0), waveform); name)
end

"""
    Clock(frequency; duty_cycle=0.5, low=0, high=1, rise=0, fall=0, delay=0)

Drive one timing output with a periodic pulse. Frequency is in hertz and
edge times and delay are in seconds.
"""
function Clock(frequency; duty_cycle=0.5, low=0, high=1, rise=0, fall=0, delay=0)
    _static_positive((frequency,))
    _static_nonnegative((rise, fall, delay))
    0 < duty_cycle < 1 && rise * frequency <= duty_cycle &&
        fall * frequency <= 1 - duty_cycle || throw(ArgumentError("invalid clock pulse shape"))
    waveform = Amber.Pulse(; frequency, duty_cycle, low, high, rise, fall, delay)
    return AnalogBlock(:Clock, (; waveform, ninputs=0, noutputs=1);
        build=(b, inputs, outputs, gnd, name) ->
            _timing_source!(b, only(outputs), gnd, waveform, name))
end

"""
    PulseGenerator(width; delay=0, edge=width/100, low=0, high=1)

Provide a single voltage pulse. The falling edge starts `width` seconds
after the rising edge starts.
"""
function PulseGenerator(width; delay=0, edge=width / 100, low=0, high=1)
    _static_positive((width, edge))
    _static_nonnegative((delay,))
    edge < width || throw(ArgumentError("pulse edge must be shorter than its width"))
    waveform = Amber.PWL([delay, delay + edge, delay + width, delay + width + edge],
                         [low, high, high, low])
    return AnalogBlock(:PulseGenerator, (; waveform, ninputs=0, noutputs=1);
        build=(b, inputs, outputs, gnd, name) ->
            _timing_source!(b, only(outputs), gnd, waveform, name))
end

"""
    NonOverlappingClock(frequency; dead_time, low=0, high=1)

Produce two phases separated by `dead_time` seconds in each half-period.
"""
function NonOverlappingClock(frequency; dead_time, low=0, high=1)
    _static_positive((frequency, dead_time))
    dead_time * frequency < 0.5 || throw(ArgumentError("dead time exceeds a half-period"))
    duty_cycle = 0.5 - dead_time * frequency
    phases = (Clock(frequency; duty_cycle, low, high),
              Clock(frequency; duty_cycle, low, high, delay=0.5 / frequency))
    return AnalogBlock(:NonOverlappingClock, (; frequency, dead_time, low, high, ninputs=0, noutputs=2);
        build=(b, inputs, outputs, gnd, name) -> begin
            for (i, phase) in enumerate(phases)
                _wire!(phase, b, inputs, [outputs[i]], gnd, Symbol(name, :_, i))
            end
        end)
end

"""
    Reset(width; delay=0, edge=width/100, active=1, inactive=0)

Drive a single timed reset output. Select active-low reset with
`active=0, inactive=1`.
"""
function Reset(width; delay=0, edge=width / 100, active=1, inactive=0)
    pulse = PulseGenerator(width; delay, edge, low=inactive, high=active)
    return AnalogBlock(:Reset, pulse.params; build=pulse.build)
end
