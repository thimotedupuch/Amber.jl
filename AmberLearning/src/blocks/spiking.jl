function _lif(kind, C, R, rest, threshold, reset; pulse_time, adaptation=nothing)
    C = _dynamic_positive(C, "capacitance")
    pulse_time = _dynamic_positive(pulse_time, "pulse time")
    all(isfinite, (rest, threshold, reset)) && reset < threshold ||
        throw(ArgumentError("expected finite voltages and reset below threshold"))
    function build(b, inputs, outputs, gnd, name)
        _dynamic_ports(inputs, outputs, 1, 1)
        spike = only(outputs)
        membrane = Amber.node!(b, Symbol(name, :_membrane))
        reset_node = Amber.node!(b, Symbol(name, :_reset))
        Amber.add!(b, Amber.voltage_source(only(inputs), membrane; dc=0); name=Symbol(name, :_sense))
        Amber.add!(b, Amber.capacitor(membrane, gnd; value=C, initial_voltage=rest);
            name=Symbol(name, :_C))
        Amber.add!(b, Amber.voltage_source(reset_node, gnd; dc=reset); name=Symbol(name, :_reference))
        if isfinite(R)
            rest_node = Amber.node!(b, Symbol(name, :_rest))
            Amber.add!(b, Amber.voltage_source(rest_node, gnd; dc=rest); name=Symbol(name, :_bias))
            Amber.add!(b, Amber.resistor(membrane, rest_node; value=R); name=Symbol(name, :_leak))
        end
        reference = gnd
        if !isnothing(adaptation)
            reference = Amber.node!(b, Symbol(name, :_adaptation))
            Amber.add!(b, Amber.capacitor(reference, gnd; value=adaptation.time_constant);
                name=Symbol(name, :_adapt_C))
            Amber.add!(b, Amber.resistor(reference, gnd; value=1); name=Symbol(name, :_adapt_R))
            Amber.add!(b, Amber.transconductance(spike, gnd, gnd, reference; gm=adaptation.increment);
                name=Symbol(name, :_adapt_drive))
        end
        lower = (reset + threshold)/2
        Amber.add!(b, Amber.hysteretic_comparator(membrane, reference, spike, gnd;
            lower, upper=threshold, low=0, high=1, tau=pulse_time); name=Symbol(name, :_threshold))
        reset_r = pulse_time/(100C)
        switch = Amber.EventSwitch(threshold=0.5, ron=reset_r, roff=1e12 * max(1, reset_r))
        Amber.add!(b, Amber.analog_switch(membrane, reset_node, spike, gnd; model=switch);
            name=Symbol(name, :_discharge))
        return nothing
    end
    return AnalogBlock(kind, (; C, R, rest, threshold, reset, pulse_time, adaptation,
        ninputs=1, noutputs=1); build)
end

"""
    IntegrateAndFire(C; threshold=1, reset=0, pulse_time=1e-6)

Wire a current-driven membrane, hysteretic comparator and switched reset.
The comparator's response time sets the scale of the output spike width.
"""
IntegrateAndFire(C; threshold=1, reset=0, pulse_time=1e-6) =
    _lif(:IntegrateAndFire, C, Inf, reset, threshold, reset; pulse_time)

"""Add a resistance between the membrane and the resting potential."""
LeakyIntegrateAndFire(R, C; rest=0, threshold=1, reset=rest, pulse_time=1e-6) =
    _lif(:LeakyIntegrateAndFire, C, _dynamic_positive(R, "resistance"), rest, threshold, reset; pulse_time)

"""
    AdaptiveLIF(neuron; adaptation)

Feed back a filtered version of the spike voltage to raise the firing
threshold. Set the feedback gain with `adaptation.increment` and the RC
time constant with `adaptation.time_constant`.
"""
function AdaptiveLIF(neuron; adaptation)
    neuron isa AnalogBlock && neuron.kind in (:IntegrateAndFire, :LeakyIntegrateAndFire) ||
        throw(ArgumentError("expected an integrate-and-fire neuron"))
    increment = adaptation.increment
    isfinite(increment) && increment >= 0 || throw(ArgumentError("invalid threshold increment"))
    time_constant = _dynamic_positive(adaptation.time_constant, "time constant")
    p = neuron.params
    return _lif(:AdaptiveLIF, p.C, p.R, p.rest, p.threshold, p.reset;
        pulse_time=p.pulse_time, adaptation=(; increment, time_constant))
end

function _synapse(kind, conductance, reversal)
    isfinite(conductance) && conductance >= 0 && isfinite(reversal) ||
        throw(ArgumentError("invalid conductance or reversal potential"))
    function build(b, inputs, outputs, gnd, name)
        _dynamic_ports(inputs, outputs, 2, 1)
        activation, postsynaptic = inputs
        controls = ((activation, gnd), (postsynaptic, gnd))
        current(v, _) = v[1] * conductance * (reversal - v[2])
        gradient(v, _) = (conductance * (reversal - v[2]), -conductance * v[1], 0, 0)
        Amber.add!(b, Amber.behavioral_current_source(controls, gnd, only(outputs); current, gradient);
            name=Symbol(name, :_synapse))
        return nothing
    end
    return AnalogBlock(kind, (; conductance, reversal, ninputs=2, noutputs=1, quantity=:current); build)
end

"""Return inward current `activation*conductance*(reversal-voltage)`."""
ExcitatorySynapse(; conductance, reversal) = _synapse(:ExcitatorySynapse, conductance, reversal)

"""Return current toward the inhibitory reversal potential."""
InhibitorySynapse(; conductance, reversal) = _synapse(:InhibitorySynapse, conductance, reversal)

"""
    SynapticFilter(; time_constant)

Wire a unit-resistance RC filter to convert brief voltage pulses into
exponential synaptic responses.
"""
function SynapticFilter(; time_constant)
    network = RCBank([time_constant])
    return _dynamic_wrapper(:SynapticFilter, network; params=(; time_constant))
end

"""
    Refractory(duration)

Gate unit-amplitude voltage pulses with an RC lockout. An accepted pulse
charges a timing capacitor. The gate rejects new pulses until this capacitor
decays to half its charged voltage, approximately `duration` seconds after
the accepted pulse ends. Use pulses wider than the gate response time and
shorter than the lockout interval.
"""
function Refractory(duration)
    duration = _dynamic_positive(duration, "duration")
    function build(b, inputs, outputs, gnd, name)
        _dynamic_ports(inputs, outputs, 1, 1)
        spike = only(outputs)
        timer = Amber.node!(b, Symbol(name, :_timer))
        supply = Amber.node!(b, Symbol(name, :_supply))
        Amber.add!(b, Amber.voltage_source(supply, gnd; dc=1); name=Symbol(name, :_supply))
        Amber.add!(b, Amber.resistor(timer, gnd; value=1); name=Symbol(name, :_timer_R))
        Amber.add!(b, Amber.capacitor(timer, gnd; value=duration/log(2)); name=Symbol(name, :_timer_C))
        switch = Amber.EventSwitch(threshold=0.5, ron=0.001, roff=1e12)
        Amber.add!(b, Amber.analog_switch(supply, timer, spike, gnd; model=switch);
            name=Symbol(name, :_charge))
        Amber.add!(b, Amber.resistor(spike, gnd; value=1); name=Symbol(name, :_gate_R))
        Amber.add!(b, Amber.capacitor(spike, gnd; value=duration/1000); name=Symbol(name, :_gate_C))
        controls = ((only(inputs), gnd), (timer, gnd), (spike, gnd))
        smooth(x) = (1 + tanh(20 * (x - 0.5)))/2
        slope(x) = 40 * smooth(x) * (1 - smooth(x))
        current(v, _) = smooth(v[1]) * (1 - smooth(v[2]) * (1 - smooth(v[3])))
        function gradient(v, _)
            input = slope(v[1]) * (1 - smooth(v[2]) * (1 - smooth(v[3])))
            timing = -smooth(v[1]) * slope(v[2]) * (1 - smooth(v[3]))
            hold = smooth(v[1]) * smooth(v[2]) * slope(v[3])
            return (input, timing, hold, 0.0)
        end
        Amber.add!(b, Amber.behavioral_current_source(controls, gnd, spike; current, gradient);
            name=Symbol(name, :_gate))
        return nothing
    end
    return AnalogBlock(:Refractory, (; duration, ninputs=1, noutputs=1); build)
end

"""
    SpikeEncoder(; encoding=:rate)

Wire an integrate-and-fire rate encoder. Input voltage drives the membrane
through unit transconductance. Latency encoding requires an external trigger
and is unsupported by this two-terminal interface.
"""
function SpikeEncoder(; encoding=:rate, C=1, pulse_time=1e-6)
    encoding === :rate || throw(ArgumentError("only rate encoding is supported"))
    neuron = IntegrateAndFire(C; pulse_time)
    function build(b, inputs, outputs, gnd, name)
        _dynamic_ports(inputs, outputs, 1, 1)
        drive = Amber.node!(b, Symbol(name, :_drive))
        Amber.add!(b, Amber.transconductance(only(inputs), gnd, gnd, drive; gm=1);
            name=Symbol(name, :_gm))
        return neuron.build(b, [drive], outputs, gnd, Symbol(name, :_neuron))
    end
    return AnalogBlock(:SpikeEncoder, (; encoding, C, pulse_time, ninputs=1, noutputs=1); build)
end

"""
    SpikeDecoder(; window, encoding=:rate)

Wire a rate decoder using an RC exponential averaging window. Its output
measures pulse duty cycle. Latency decoding requires a timing reference.
"""
function SpikeDecoder(; window, encoding=:rate)
    encoding === :rate || throw(ArgumentError("only rate decoding is supported"))
    return _dynamic_wrapper(:SpikeDecoder, RCBank([window]); params=(; window, encoding))
end
