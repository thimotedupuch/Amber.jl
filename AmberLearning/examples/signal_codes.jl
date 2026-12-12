import Amber

const TONE_BANK = (1e3, 2e3, 3e3, 4e3)

"""Identify a mixture of two distinct tones using series RLC filters and a digital DFT."""
function tone_experiment(tones = (1e3, 3e3))
    length(tones) == 2 && all(in(TONE_BANK), tones) && tones[1] != tones[2] ||
        throw(ArgumentError("choose two distinct frequencies from TONE_BANK"))
    b = Amber.CircuitBuilder(:ToneBank)
    g = Amber.ground!(b, :ground)
    mid, input = Amber.node!(b, :mid), Amber.node!(b, :input)
    # Series sources sum the tones. Every branch senses the same voltage.
    for (p, n, f) in ((mid, g, tones[1]), (input, mid, tones[2]))
        Amber.add!(b, Amber.voltage_source(p, n; waveform = Amber.Sine(frequency = f)))
    end
    quality, resistance = 6., 100.
    outputs = map(TONE_BANK) do f
        name = Symbol(:band_, Int(f))
        x, y = Amber.node!(b), Amber.node!(b, name)
        omega = 2π * f
        inductance = quality * resistance / omega
        Amber.add!(b, Amber.inductor(input, x; value = inductance))
        Amber.add!(b, Amber.capacitor(x, y; value = inv(omega^2 * inductance)))
        Amber.add!(b, Amber.resistor(y, g; value = resistance))
        name
    end

    # Allow three slowest envelope time constants (~95%), rounded to a full ms.
    settling = ceil(1e3 * 3quality / (π * minimum(TONE_BANK))) * 1e-3
    duration = settling + 2e-3
    trace = Amber.transient(Amber.compile(Amber.finish(b)), 0. => duration;
        adaptive = false, method = :trapezoidal, max_step = 5e-6)
    t = trace.axis
    volts(name) = Amber.ustrip.(Amber.V, Amber.voltage(trace, name))
    # Time-weight both estimates on the actual solver grid.
    function average(values, first)
        area = sum((values[i] + values[i-1]) * (t[i] - t[i-1]) / 2 for i in first+1:length(t))
        return area / (t[end] - t[first])
    end
    # Julia reads an RMS envelope on each branch after settling. The digital
    # reference can use the entire acquisition including the settling interval.
    start = searchsortedfirst(t, settling - eps(duration))
    envelope = map(name -> sqrt(2average(volts(name) .^ 2, start)), outputs)
    x = volts(:input)
    digital = map(f -> 2abs(average(x .* cis.((-2π * f) .* t), 1)), TONE_BANK)
    identify(scores) = sort(collect(TONE_BANK)[partialsortperm(collect(scores), 1:2; rev = true)])
    return (; tones, settling, duration, envelope, digital,
        analog_tones = identify(envelope), digital_tones = identify(digital))
end

"""Compare one long and four short current pulses at identical total injected charge."""
function pulse_code_experiment()
    duration, duty, current = 1e-3, 0.4, 2e-6
    function measure(count)
        # Equal rise and fall preserve the area of each rectangular pulse.
        waveform = Amber.Pulse(high = current, frequency = count / duration,
            duty_cycle = duty, delay = 20e-6, rise = 10e-6, fall = 10e-6)
        b = Amber.CircuitBuilder(:PulseCodes)
        g = Amber.ground!(b, :ground)
        # Replicas of a 1 nF integrator isolate leakage and diode limiting.
        for (name, resistance) in ((:reference, 1e12), (:leaky, 500e3), (:limited, 1e12))
            x = Amber.node!(b, name)
            Amber.add!(b, Amber.current_source(g, x; waveform))
            Amber.add!(b, Amber.capacitor(x, g; value = 1e-9))
            Amber.add!(b, Amber.resistor(x, g; value = resistance))
            if name === :limited
                Amber.add!(b, Amber.diode(x, g; model = Amber.JunctionDiode(saturation_current = 1e-12)))
            end
        end
        trace = Amber.transient(Amber.compile(Amber.finish(b)), 0. => duration;
            adaptive = false, max_step = 2e-6, method = :trapezoidal)
        t = trace.axis
        charge = sum((waveform(t[i]) + waveform(t[i-1])) * (t[i] - t[i-1]) / 2 for i in 2:length(t))
        final(name) = Amber.ustrip(Amber.V, Amber.voltage(trace, name)[end])
        return (; count, charge, reference = final(:reference), leaky = final(:leaky), limited = final(:limited))
    end
    long, dense = measure(1), measure(4)
    return (; duration, long, dense)
end

if abspath(PROGRAM_FILE) == @__FILE__
    @show tone_experiment()
    @show pulse_code_experiment()
end
