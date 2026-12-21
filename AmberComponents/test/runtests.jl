using Amber, AmberComponents, Test

const NETWORK_KINDS = (
    :logic_and, :logic_or, :logic_nand, :logic_nor,
    :logic_xor, :logic_xnor, :logic_buffer, :logic_inverter,
    :precision_rectifier, :analog_mux, :constant_power_load, :current_limiter,
    :varicap, :npn_darlington, :pnp_darlington, :npn_mirror,
    :pnp_mirror, :nmos_mirror, :pmos_mirror, :npn_differential_pair,
    :pnp_differential_pair, :nmos_differential_pair, :pmos_differential_pair, :cmos_inverter,
    :transmission_gate, :wheatstone_bridge, :pi_attenuator, :t_attenuator,
    :ferrite_bead, :supercapacitor, :battery, :bidirectional_tvs,
    :three_phase_bridge,
)
const EXPECTED_KINDS = (
    NETWORK_KINDS...,
    :pnp, :power_nmos, :power_pmos, :charge_capacitor, :flux_inductor, :saturable_inductor,
    :coupled_inductors, :ideal_transmission_line, :current_controlled_switch, :hysteretic_comparator,
    :resistor, :capacitor, :inductor, :conductance, :voltage_source, :current_source,
    :diode, :npn, :nmos, :pmos, :opamp, :analog_switch, :zener, :schottky, :led,
    :photodiode, :solar_cell, :njfet, :pjfet, :analog_multiplier, :voltage_limiter,
    :comparator, :voltage_controlled_resistor, :varistor, :potentiometer,
    :ideal_transformer, :bridge_rectifier, :crystal, :transmission_line,
    :behavioral_current_source, :behavioral_voltage_source, :transconductance,
    :voltage_controlled_voltage_source, :current_controlled_current_source,
    :current_controlled_voltage_source,
)

law(v, t) = v[1]
gradient(v, t) = (1.0, 0.0, 0.0, 0.0)

@testset "Registry and Amber constructors" begin
    @test length(component_specs()) == 78
    @test Set(spec.kind for spec in component_specs()) == Set(EXPECTED_KINDS)
    for spec in component_specs()
        @testset "$(spec.kind)" begin
            builder = CircuitBuilder()
            terminals = map(pin -> node!(builder, pin), spec.pins)
            pins = NamedTuple{reverse(spec.pins)}(reverse(terminals))
            @test component_spec(spec.kind) === spec
            @test select_model(spec.kind).id === spec.default_model
            ctor = getproperty(Amber, spec.kind)
            if spec.kind === :behavioral_current_source
                parameters = (controls = ((terminals[1], terminals[2]),), current = law, gradient = gradient)
                direct = ctor(parameters.controls, terminals...; current = law, gradient)
            elseif spec.kind === :behavioral_voltage_source
                parameters = (controls = (), voltage = law, gradient = gradient)
                direct = ctor((), terminals...; voltage = law, gradient)
            elseif spec.kind in (:current_controlled_switch, :current_controlled_current_source, :current_controlled_voltage_source)
                control = add!(builder, voltage_source(terminals...); name = :sense)
                parameters = (; control)
                direct = ctor(control, terminals...)
            else
                parameters = if spec.kind in (:charge_capacitor, :flux_inductor)
                    (law = StorageLaw((x,t) -> x, (x,t) -> 1.0, (x,t) -> 0.0),)
                elseif spec.kind == :coupled_inductors
                    (primary = 1e-3, secondary = 2e-3, coupling = 0.8)
                elseif spec.kind == :saturable_inductor
                    (inductance = 1e-3, saturated_inductance = 1e-4, saturation_current = 1.0)
                elseif spec.kind == :ideal_transmission_line
                    (impedance = 50.0, delay = 1e-9)
                else
                    (;)
                end
                direct = ctor(terminals...; parameters...)
            end
            draft = component(spec.kind; pins, parameters)
            @test typeof(draft) === typeof(direct)
            @test draft.terminals == direct.terminals
            @test draft.parameters == direct.parameters
            @test add!(builder, draft; name = :part) !== nothing
        end
    end
end

@testset "Selection and requests" begin
    @test select_model(:resistor; technology = :thin_film).id === :excess_noise
    @test select_model(:nmos; fidelity = :detailed, capabilities = (:terminal_charge,)).id === :charge_based
    @test select_model(:analog_switch; capabilities = (:events,)).id === :event
    @test_throws ComponentSelectionError component_spec(:thermistor)
    @test_throws ComponentSelectionError select_model(:resistor; fidelity = :detailed)
    @test_throws ComponentSelectionError select_model(:nmos; model = :level1, capabilities = (:terminal_charge,))
    @test_throws ComponentSelectionError select_model(:capacitor; technology = :wirewound)
    @test_throws ComponentSelectionError select_model(:varistor; fidelity = :detailed)
    @test_throws ArgumentError ComponentRequest(:resistor; pins = (a = :in, c = :ref))
    @test_throws ArgumentError component(:current_controlled_current_source; pins = (output_p = :a, output_n = :b))

    request = ComponentRequest(:resistor; pins = (b = :ref, a = :in),
        parameters = (value = 1kΩ,), technology = :thin_film, model = ThinFilm(),
        fidelity = :detailed, capabilities = (:excess_noise,))
    encoded = serialize_component(request)
    decoded = deserialize_component(encoded)
    @test serialize_component(decoded) == encoded
    builder = CircuitBuilder()
    input = node!(builder, :in)
    reference = ground!(builder)
    bindings = Dict(:in => input, :ref => reference)
    draft = component(decoded; resolve_pin = key -> bindings[key])
    @test draft.terminals == (input, reference)
    @test draft.parameters.value == 1000
    @test draft.parameters.material isa ThinFilm
    @test add!(builder, draft; name = :R1) !== nothing
    @test_throws ArgumentError deserialize_component(replace(encoded, "version = 1" => "version = 2"))
    callback = ComponentRequest(:behavioral_current_source; pins = (output_p = :in, output_n = :ref),
        parameters = (controls = (), current = law, gradient = gradient))
    @test_throws ArgumentError serialize_component(callback)
end

@testset "Analysis capabilities" begin
    @test select_model(:ideal_transmission_line; capabilities = (:transient, :small_signal)).id == :lossless
    @test_throws ComponentSelectionError select_model(:ideal_transmission_line; capabilities = (:noise,))
    @test select_model(:resistor; capabilities = (:noise,)).id == :ideal
    @test select_model(:power_nmos; capabilities = (:body_diode,)).id == :level1
end

@testset "Field-effect device catalogue" begin
    pins = (gate=:g, drain=:d, source=:s)
    draft = component(:power_nmos; pins, capabilities=(:terminal_charge, :miller))
    @test draft.parameters.model isa ChargeBasedMOSFET
    @test component(:power_nmos; pins).parameters.model.threshold_voltage == 3.0
    req = ComponentRequest(:power_pmos; pins, model=ChargeBasedMOSFET(dibl=0.01),
        parameters=(miller=MillerCapacitance(minimum=1pF,maximum=10pF),))
    part = component(deserialize_component(serialize_component(req)))
    @test part.parameters.miller.maximum ≈ 1e-11
    @test part.parameters.model.dibl == 0.01
end

@testset "Additional circuits at quiescent bias" begin
    for spec in map(component_spec, NETWORK_KINDS)
        @testset "$(spec.kind)" begin
            builder = CircuitBuilder()
            g = ground!(builder)
            pins = NamedTuple{spec.pins}(map(pin -> node!(builder,pin), spec.pins))
            for (i,pin) in enumerate(values(pins))
                add!(builder,resistor(pin,g;value=1000.0);name=Symbol("R",i))
            end
            add!(builder,component(spec.kind; pins); name=:X)
            circuit = finish(builder)
            saved = serialize_circuit(circuit)
            restored = deserialize_circuit(saved)
            @test serialize_circuit(restored) == saved
            op = operating_point(restored)
            @test isfinite(only(voltage(op,first(spec.pins))))
        end
    end
end
