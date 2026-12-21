function _fet_leads(drain_resistance, gate_resistance, source_resistance)
    drain_resistance = _nonnegative(:drain_resistance, _si_value(drain_resistance, Unitful.Ω))
    gate_resistance = _nonnegative(:gate_resistance, _si_value(gate_resistance, Unitful.Ω))
    source_resistance = _nonnegative(:source_resistance, _si_value(source_resistance, Unitful.Ω))
    return (; drain_resistance, gate_resistance, source_resistance)
end

"""N-channel square-law JFET with gate–source and gate–drain junction models."""
njfet(d, g, s; kw...) = _physical_jfet(:njfet, d, g, s; kw...)

"""P-channel square-law JFET with a negative polarity-normalized pinch-off voltage."""
pjfet(d, g, s; kw...) = _physical_jfet(:pjfet, d, g, s; kw...)

function _physical_jfet(
        kind, d, g, s; idss = 1e-3, pinch_off = -2.0, channel_length_modulation = 0.0,
        flicker_coefficient = 0.0, drain_resistance = 0.0, gate_resistance = 0.0, source_resistance = 0.0,
        gate_source::JunctionDiode = JunctionDiode(junction_capacitance = 2e-12),
        gate_drain::JunctionDiode = JunctionDiode(junction_capacitance = 1e-12),
    )
    polarity = kind === :njfet ? 1.0 : -1.0
    channel = _jfet(d, g, s, idss, pinch_off, channel_length_modulation, polarity, flicker_coefficient)
    leads = _fet_leads(drain_resistance, gate_resistance, source_resistance)
    return _component(kind, d, g, s; channel, gate_source, gate_drain, leads...)
end

"""Three-terminal N-channel power MOSFET with a body diode and terminal resistances."""
power_nmos(d, g, s; kw...) = _power_mosfet(:power_nmos, d, g, s; kw...)

"""Three-terminal P-channel power MOSFET with a body diode and terminal resistances."""
power_pmos(d, g, s; kw...) = _power_mosfet(:power_pmos, d, g, s; kw...)

function _power_mosfet(
        kind, d, g, s;
        model::Union{Level1MOSFET,ChargeBasedMOSFET} = Level1MOSFET(threshold_voltage = 3.0, transconductance = 2.0,
            gate_source_capacitance = 1e-9, gate_drain_capacitance = 100e-12),
        body_diode::JunctionDiode = JunctionDiode(junction_capacitance = 300e-12, transit_time = 20e-9),
        miller::Union{Nothing,MillerCapacitance} = nothing,
        drain_resistance = 20e-3, gate_resistance = 2.0, source_resistance = 0.0,
    )
    leads = _fet_leads(drain_resistance, gate_resistance, source_resistance)
    return _component(kind, d, g, s; model, body_diode, leads..., miller)
end

function _add_power_semiconductor(kind, terminals, parameters, add, hidden)
    d, g, s = terminals
    function intrinsic(terminal, resistance, name)
        iszero(resistance) && return terminal
        internal = hidden("__" * name)
        add(resistor(terminal, internal; value = resistance), name * "_resistance")
        return internal
    end
    d = intrinsic(d, parameters.drain_resistance, "drain")
    g = intrinsic(g, parameters.gate_resistance, "gate")
    s = intrinsic(s, parameters.source_resistance, "source")
    if kind in (:njfet, :pjfet)
        law = parameters.channel.parameters.current
        main = add(_catalog_source(:jfet, ((d,s),(g,s)), d,s, law.parameters), "")
        for (terminal, model, name) in ((s, parameters.gate_source, "gate_source"), (d, parameters.gate_drain, "gate_drain"))
            anode, cathode = kind === :njfet ? (g, terminal) : (terminal, g)
            add(diode(anode, cathode; model), name)
        end
        return main
    end
    nchannel = kind === :power_nmos
    channel = nchannel ? nmos : pmos
    main = add(channel(d, g, s, s; model = parameters.model), "")
    if parameters.miller !== nothing
        # The Miller law uses normalized Vgd, including for P-channel parts.
        a, b = nchannel ? (g, d) : (d, g)
        add(charge_capacitor(a, b; law = _miller_law(parameters.miller)), "miller")
    end
    anode, cathode = nchannel ? (s, d) : (d, s)
    add(diode(anode, cathode; model = parameters.body_diode), "body_diode")
    return main
end
