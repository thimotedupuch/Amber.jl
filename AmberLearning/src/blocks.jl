"""Insert a block into an Amber builder and return its named node handles."""
function instantiate! end

"""Describe required connections and returned signal ports of a circuit block."""
function ports end

_positive(x) = isfinite(x) && x > 0

"""A cascade of RC low-pass stages with ideal unity buffers. Values are in Ω and F."""
struct BufferedRC
    stages::Int
    resistance::Float64
    capacitance::Float64

    function BufferedRC(; stages::Integer = 2, resistance::Real = 100e3, capacitance::Real = 5e-9)
        r, c = Float64(resistance), Float64(capacitance)
        stages > 0 && _positive(r) && _positive(c) ||
            throw(ArgumentError("stages, resistance and capacitance must be finite and positive"))
        return new(stages, r, c)
    end
end

ports(::BufferedRC) = (inputs = (:input,), references = (:ground,), outputs = (:output,))

function instantiate!(b::CircuitBuilder, block::BufferedRC; name::Symbol, input, ground)
    for stage in 1:block.stages
        filtered = node!(b, Symbol(name, :_rc, stage))
        buffer = node!(b, Symbol(name, :_delay, stage))
        add!(b, Amber.resistor(input, filtered; value = block.resistance); name = Symbol(name, :_R, stage))
        add!(b, capacitor(filtered, ground; value = block.capacitance); name = Symbol(name, :_C, stage))
        add!(
            b, voltage_controlled_voltage_source(filtered, ground, buffer, ground);
            name = Symbol(name, :_Buffer, stage)
        )
        input = buffer
    end
    Amber.observe!(b, Amber.voltage(input); name)
    return (; output = input)
end

"""Two-terminal reciprocal conductance in siemens, programmable through its Amber value handle."""
struct ProgrammableSynapse
    value::Float64
    function ProgrammableSynapse(value::Real)
        _positive(Float64(value)) || throw(ArgumentError("synaptic conductance must be finite and positive"))
        return new(value)
    end
end

ports(::ProgrammableSynapse) = (bidirectional = (:left, :right), references = (), outputs = ())

function instantiate!(b::CircuitBuilder, block::ProgrammableSynapse; name::Symbol, left, right)
    device = add!(b, conductance(left, right; value = block.value); name)
    return (; device, path = string(name, ".value"))
end

"""Parallel leakage conductance (S) and capacitance (F) on a shared membrane node."""
struct LeakyIntegrator
    leak::Float64
    capacitance::Float64
    function LeakyIntegrator(; leak::Real = 40e-6, capacitance::Real = 3.3e-9)
        all(_positive, Float64.((leak, capacitance))) || throw(ArgumentError("invalid leak or capacitance"))
        return new(leak, capacitance)
    end
end

ports(::LeakyIntegrator) = (bidirectional = (:membrane,), references = (:ground,), outputs = ())

function instantiate!(b::CircuitBuilder, block::LeakyIntegrator; name::Symbol, membrane, ground)
    add!(b, conductance(membrane, ground; value = block.leak); name = Symbol(name, :_Leak))
    add!(b, capacitor(membrane, ground; value = block.capacitance); name = Symbol(name, :_Membrane))
    return (; membrane)
end

"""A smooth comparator charges a hold capacitor and resets the shared membrane."""
struct ThresholdReset end

ports(::ThresholdReset) = (bidirectional = (:membrane,), references = (:ground, :threshold, :supply),
    outputs = (:output,))

function instantiate!(b::CircuitBuilder, ::ThresholdReset; name::Symbol, membrane, ground, threshold, supply)
    g = ground
    trigger = node!(b, Symbol(:trigger_, name))
    hold = node!(b, Symbol(:hold_, name))
    output = node!(b, Symbol(:spike_, name))
    parts = (
        :Comparator => Amber.comparator(membrane, threshold, trigger, g; high = 1.0, gain = 45.0),
        :Charge => analog_switch(
            supply, hold, trigger, g;
            model = SmoothSwitch(threshold = 0.55, transition = 0.04, ron = 800.0, roff = 1.0e11)
        ),
        :Hold => capacitor(hold, g; value = 1.0e-9),
        :Discharge => Amber.resistor(hold, g; value = 600.0e3),
        :Reset => analog_switch(
            membrane, g, hold, g;
            model = SmoothSwitch(threshold = 0.62, transition = 0.05, ron = 2.0e3, roff = 1.0e10)
        ),
        :Output => Amber.comparator(hold, g, output, g; high = 1.0, gain = 20.0, offset = 0.25),
    )
    for (part, device) in parts
        add!(b, device; name = Symbol(name, :_, part))
    end
    Amber.observe!(b, Amber.voltage(output); name)
    return (; output, membrane, hold, trigger)
end

"""Two programmable conductance inputs drive a leaky membrane with switched reset."""
struct CoincidenceNeuron
    direct_conductance::Float64
    delayed_conductance::Float64
    integrator::LeakyIntegrator
    function CoincidenceNeuron(; direct_conductance::Real = 40e-6, delayed_conductance::Real = 200e-6,
            integrator::LeakyIntegrator = LeakyIntegrator())
        return new(ProgrammableSynapse(direct_conductance).value,
            ProgrammableSynapse(delayed_conductance).value, integrator)
    end
end

ports(::CoincidenceNeuron) = (
    inputs = (:direct, :delayed), references = (:ground, :threshold, :supply), outputs = (:output,),
)

function instantiate!(b::CircuitBuilder, block::CoincidenceNeuron;
        name::Symbol, ground, direct, delayed, threshold, supply)
    membrane = node!(b, Symbol(:membrane_, name))
    a = instantiate!(b, ProgrammableSynapse(block.direct_conductance);
        name = Symbol(name, :_Direct), left = direct, right = membrane)
    bpath = instantiate!(b, ProgrammableSynapse(block.delayed_conductance);
        name = Symbol(name, :_Delayed), left = delayed, right = membrane)
    instantiate!(b, block.integrator; name, membrane, ground)
    reset = instantiate!(b, ThresholdReset(); name, membrane, ground, threshold, supply)
    return (; reset..., parameters = (direct = a.path, delayed = bpath.path))
end
