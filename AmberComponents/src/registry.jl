_model(id, technology, fidelity, capabilities...; keyword = nothing, constructor = nothing) =
    ComponentModel(id, technology, fidelity,
        (:operating_point, :transient, :small_signal, capabilities...), keyword, constructor)

_spec(kind, pins, models::ComponentModel...) = ComponentSpec(kind, pins, first(models).id, models)

_default(kind, pins, id, technology, fidelity, capabilities...) =
    _spec(kind, pins, _model(id, technology, fidelity, capabilities...))

_resistor_models() = Tuple(_model(:excess_noise, id, :detailed, :noise, :excess_noise;
    keyword = :material, constructor) for (id, constructor) in (
    (:thin_film, Amber.ThinFilm), (:thick_film, Amber.ThickFilm), (:metal_film, Amber.MetalFilm),
    (:carbon_film, Amber.CarbonFilm), (:carbon_composition, Amber.CarbonComposition),
    (:metal_foil, Amber.MetalFoil), (:wirewound, Amber.Wirewound),
))

_capacitor_models() = Tuple(_model(:dielectric_loss, id, :detailed, :dielectric_loss;
    keyword = :dielectric, constructor) for (id, constructor) in (
    (:c0g, Amber.C0G), (:x7r, Amber.X7R), (:x5r, Amber.X5R), (:polypropylene, Amber.Polypropylene),
    (:polyester, Amber.Polyester), (:pps, Amber.PPS), (:mica, Amber.Mica),
    (:aluminum_electrolytic, Amber.AluminumElectrolytic), (:tantalum, Amber.Tantalum),
))

const TWO_TERMINAL = (:a, :b)
const DIODE_PINS = (:anode, :cathode)
const OUTPUT_PINS = (:output_p, :output_n)
const CONTROL_PINS = (:control_p, :control_n)
const MOS_PINS = (:drain, :gate, :source, :body)
const JFET_PINS = (:drain, :gate, :source)

_mos_models(technology) = (
    _model(:level1, technology, :basic, :noise; keyword = :model, constructor = Amber.Level1MOSFET),
    _model(:charge_based, technology, :detailed, :terminal_charge, :geometry, :high_field, :noise;
        keyword = :model, constructor = Amber.ChargeBasedMOSFET),
)

_junction(technology) = _model(:junction, technology, :basic; keyword = :model, constructor = Amber.JunctionDiode)

const WINDING_PINS = (:primary_p, :primary_n, :secondary_p, :secondary_n)
const SPECS = (
    _default(:logic_and, (:a, :b, :output, :reference), :logic, :generic, :basic),
    _default(:logic_or, (:a, :b, :output, :reference), :logic, :generic, :basic),
    _default(:logic_nand, (:a, :b, :output, :reference), :logic, :generic, :basic),
    _default(:logic_nor, (:a, :b, :output, :reference), :logic, :generic, :basic),
    _default(:logic_xor, (:a, :b, :output, :reference), :logic, :generic, :basic),
    _default(:logic_xnor, (:a, :b, :output, :reference), :logic, :generic, :basic),
    _default(:logic_buffer, (:input, :output, :reference), :behavioral, :generic, :basic),
    _default(:logic_inverter, (:input, :output, :reference), :behavioral, :generic, :basic),
    _default(:precision_rectifier, (:input, :output, :reference), :behavioral, :generic, :basic),
    _default(:analog_mux, (:a, :b, :select, :output, :reference), :behavioral, :generic, :basic),
    _default(:constant_power_load, (:a, :b), :behavioral, :generic, :basic),
    _default(:current_limiter, (:a, :b), :behavioral, :generic, :basic),
    _default(:varicap, (:anode, :cathode), :junction, :generic, :basic),
    _default(:npn_darlington, (:collector, :base, :emitter), :bipolar, :generic, :basic),
    _default(:pnp_darlington, (:collector, :base, :emitter), :bipolar, :generic, :basic),
    _default(:npn_mirror, (:reference, :output, :common), :mirror, :generic, :basic),
    _default(:pnp_mirror, (:reference, :output, :common), :mirror, :generic, :basic),
    _default(:nmos_mirror, (:reference, :output, :common), :mirror, :generic, :basic),
    _default(:pmos_mirror, (:reference, :output, :common), :mirror, :generic, :basic),
    _default(:npn_differential_pair, (:input_p, :input_n, :left, :right, :tail), :differential, :generic, :basic),
    _default(:pnp_differential_pair, (:input_p, :input_n, :left, :right, :tail), :differential, :generic, :basic),
    _default(:nmos_differential_pair, (:input_p, :input_n, :left, :right, :tail), :differential, :generic, :basic),
    _default(:pmos_differential_pair, (:input_p, :input_n, :left, :right, :tail), :differential, :generic, :basic),
    _default(:cmos_inverter, (:input, :output, :vdd, :vss), :cmos, :generic, :basic),
    _default(:transmission_gate, (:a, :b, :enable, :enable_bar, :vdd, :vss), :cmos, :generic, :basic),
    _default(:wheatstone_bridge, (:top, :bottom, :left, :right), :resistive, :generic, :basic),
    _default(:pi_attenuator, (:input, :output, :reference), :resistive, :generic, :basic),
    _default(:t_attenuator, (:input, :output, :reference), :resistive, :generic, :basic),
    _default(:ferrite_bead, (:a, :b), :equivalent, :generic, :basic),
    _default(:supercapacitor, (:a, :b), :equivalent, :generic, :basic),
    _default(:battery, (:a, :b), :equivalent, :generic, :basic),
    _default(:bidirectional_tvs, (:a, :b), :equivalent, :generic, :basic),
    _spec(:three_phase_bridge, (:a, :b, :c, :dc_p, :dc_n), _junction(:diode_bridge)),
    _spec(:pnp, (:collector, :base, :emitter),
        _model(:gummel_poon, :pnp_bjt, :basic; keyword = :model, constructor = Amber.GummelPoonBJT)),
    _spec(:power_nmos, JFET_PINS, _model(:level1, :power_nmos, :detailed, :body_diode, :parasitics, :noise, :miller;
        keyword = :model, constructor = Amber.Level1MOSFET),
        _model(:charge_based, :power_nmos, :detailed, :body_diode, :parasitics, :noise, :miller, :terminal_charge, :high_field;
            keyword = :model, constructor = Amber.ChargeBasedMOSFET)),
    _spec(:power_pmos, JFET_PINS, _model(:level1, :power_pmos, :detailed, :body_diode, :parasitics, :noise, :miller;
        keyword = :model, constructor = Amber.Level1MOSFET),
        _model(:charge_based, :power_pmos, :detailed, :body_diode, :parasitics, :noise, :miller, :terminal_charge, :high_field;
            keyword = :model, constructor = Amber.ChargeBasedMOSFET)),
    _default(:charge_capacitor, TWO_TERMINAL, :storage_law, :generic, :detailed, :charge),
    _default(:flux_inductor, TWO_TERMINAL, :storage_law, :generic, :detailed, :flux),
    _default(:saturable_inductor, TWO_TERMINAL, :tanh, :magnetic, :detailed, :flux, :saturation),
    _default(:coupled_inductors, WINDING_PINS, :mutual, :magnetic, :basic, :mutual_inductance),
    _default(:ideal_transmission_line, (:input_p, :input_n, OUTPUT_PINS...), :lossless, :generic, :basic, :delay),
    _default(:current_controlled_switch, TWO_TERMINAL, :threshold, :generic, :basic, :current_control),
    _default(:hysteretic_comparator, (CONTROL_PINS..., OUTPUT_PINS...), :schmitt, :generic, :detailed, :hysteresis),
    _spec(:resistor, TWO_TERMINAL, _model(:ideal, :generic, :basic, :noise), _resistor_models()...),
    _spec(:capacitor, TWO_TERMINAL, _model(:ideal, :generic, :basic), _capacitor_models()...),
    _default(:inductor, TWO_TERMINAL, :lumped, :generic, :basic, :parasitics),
    _default(:conductance, TWO_TERMINAL, :ideal, :generic, :basic),
    _default(:voltage_source, TWO_TERMINAL, :independent, :generic, :basic, :waveforms),
    _default(:current_source, TWO_TERMINAL, :independent, :generic, :basic, :waveforms),
    _spec(:diode, DIODE_PINS, _junction(:pn_junction)),
    _spec(:npn, (:collector, :base, :emitter),
        _model(:gummel_poon, :npn_bjt, :basic; keyword = :model, constructor = Amber.GummelPoonBJT)),
    _spec(:nmos, MOS_PINS, _mos_models(:nmos)...),
    _spec(:pmos, MOS_PINS, _mos_models(:pmos)...),
    _spec(:opamp, (:input_p, :input_n, :output, :supply_p, :supply_n),
        _model(:behavioral, :generic, :basic; keyword = :model, constructor = Amber.BehavioralOpAmp)),
    _spec(:analog_switch, (TWO_TERMINAL..., CONTROL_PINS...),
        _model(:voltage_controlled, :generic, :basic; keyword = :model, constructor = Amber.VoltageControlledSwitch),
        _model(:smooth, :generic, :detailed, :charge_injection, :clock_feedthrough;
            keyword = :model, constructor = Amber.SmoothSwitch),
        _model(:event, :generic, :detailed, :charge_injection, :clock_feedthrough, :events;
            keyword = :model, constructor = Amber.EventSwitch)),
    _default(:zener, DIODE_PINS, :junction, :zener, :basic, :reverse_breakdown),
    _default(:schottky, DIODE_PINS, :junction, :schottky, :basic),
    _default(:led, DIODE_PINS, :junction, :led, :basic),
    _spec(:photodiode, DIODE_PINS, _junction(:photodiode)),
    _spec(:solar_cell, DIODE_PINS, _junction(:photovoltaic)),
    _default(:njfet, JFET_PINS, :square_law, :njfet, :detailed, :gate_junctions, :noise),
    _default(:pjfet, JFET_PINS, :square_law, :pjfet, :detailed, :gate_junctions, :noise),
    _default(:analog_multiplier, (:x_p, :x_n, :y_p, :y_n, OUTPUT_PINS...), :behavioral, :generic, :basic),
    _default(:voltage_limiter, (CONTROL_PINS..., OUTPUT_PINS...), :smooth, :generic, :basic),
    _default(:comparator, (CONTROL_PINS..., OUTPUT_PINS...), :smooth, :generic, :basic),
    _default(:voltage_controlled_resistor, (TWO_TERMINAL..., CONTROL_PINS...), :smooth, :generic, :basic),
    _default(:varistor, TWO_TERMINAL, :power_law, :generic, :basic),
    _default(:potentiometer, (:top, :wiper, :bottom), :resistor_divider, :generic, :basic),
    _default(:ideal_transformer, (:primary_p, :primary_n, :secondary_p, :secondary_n), :ideal, :generic, :basic),
    _spec(:bridge_rectifier, (:ac1, :ac2, :dc_p, :dc_n), _junction(:diode_bridge)),
    _default(:crystal, TWO_TERMINAL, :motional_rlc, :quartz, :basic),
    _default(:transmission_line, (:input, :output, :reference), :lumped_rlgc, :generic, :basic),
    _default(:behavioral_current_source, OUTPUT_PINS, :callback, :generic, :basic),
    _default(:behavioral_voltage_source, OUTPUT_PINS, :callback, :generic, :basic),
    _default(:transconductance, (CONTROL_PINS..., OUTPUT_PINS...), :ideal, :generic, :basic),
    _default(:voltage_controlled_voltage_source, (CONTROL_PINS..., OUTPUT_PINS...), :ideal, :generic, :basic),
    _default(:current_controlled_current_source, OUTPUT_PINS, :ideal, :generic, :basic),
    _default(:current_controlled_voltage_source, OUTPUT_PINS, :ideal, :generic, :basic),
)

const SPECS_BY_KIND = Dict(spec.kind => spec for spec in SPECS)
