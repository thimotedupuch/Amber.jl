"""
    AmberLayer(circuit; trainable, outputs, inputs=(;), analysis=Amber.OperatingPoint(),
               linear=(), parallel=true)

Wrap an Amber design or compiled circuit. Select fields by path, for example
`trainable=(r="R1.value", c="C1.value")`, `inputs=(vin="V1.dc",)`,
`outputs=(Amber.voltage(:out),)`. Each column of x sets the input fields for
one independent simulation. Use zeros(0, 1) for one autonomous experiment.
With parallel=true (default) each column is an independent simulation on
the Julia thread pool. Start Julia with --threads=auto or an explicit count.
Use parallel=false for serial execution, for example when a custom device
uses mutable shared state. The loss is evaluated once over the entire batch.
Parameter gradients are summed in column order before the optimiser step.

The output axes are observable × sample, with a final time axis for
Amber.Transient (including the initial state). Set saveat for a common grid.
Amber.SmallSignal returns observable × sample × frequency × 2, with
real and imaginary parts on the last axis. Outputs can be named observations
or the voltage, state, current, power and charge probes of Amber.trace.
Existing waveform sources retain their time dependence. Updating
their dc field changes the operating point, not the waveform.

Use loss_gradient(layer, ps, x, target) or differentiate a scalar function
of first(layer(x, ps, st)) with Enzyme reverse mode. Pass the layer as Const
and use Duplicated for the parameters and/or input matrix. The reverse pass
stores all accepted states, including internal steps between saved samples.

Lux parameters are log ratios for positive fields. Use linear=(:gain,) for
additive SI offsets, also used automatically for nonpositive nominal values.
Gradients hold the adaptive controller fixed. A single transversal switch
crossing is differentiated through its time and charge injection. Simultaneous
crossings and tangencies can lack a derivative. The sparse solves run on CPU.
"""
struct AmberLayer{C,A,I,P,O,N,L} <: LuxCore.AbstractLuxLayer
    circuit::C
    analysis::A
    inputs::I
    trainable::P
    outputs::O
    nominal::N
    linear::L
    parallel::Bool
end

function AmberLayer(circuit; trainable::NamedTuple, outputs, inputs::NamedTuple=(;),
                    analysis::Union{Amber.OperatingPoint,Amber.Transient,Amber.SmallSignal}=Amber.OperatingPoint(),
                    linear=(), parallel::Bool=true)
    cc = Amber.compile(circuit)
    if analysis isa Amber.Transient
        overrides = Amber._override_pairs(analysis.overrides)
        cc = Amber.with_parameters(cc, (String(k) => v for (k,v) in overrides)...)
    end
    isempty(outputs) && throw(ArgumentError("select at least one observable"))
    isempty(trainable) && throw(ArgumentError("select at least one parameter"))
    all(k -> haskey(trainable, k), linear) || throw(ArgumentError("unknown linear field"))
    occupied = Set{Amber.ParameterLocation}()
    for path in (values(inputs)..., values(trainable)...)
        handle = Amber.parameter_handle(cc, path)
        for (i, devices) in handle.locations, j in devices
            loc = Amber.ParameterLocation(i, j, handle.selector[4])
            loc in occupied && throw(ArgumentError("overlapping selectors at $path"))
            push!(occupied, loc)
        end
    end
    nominal = map(trainable) do path
        Amber._sensitivity_parameter_direction(cc, path)
        h = Amber.parameter_handle(cc, path)
        i, devices = first(h.locations)
        loc = Amber.ParameterLocation(i, first(devices), h.selector[4])
        Float64(Amber._parameter_at(cc.parameters.batches, loc))
    end
    additive = Tuple(k for k in keys(nominal) if k in linear || nominal[k] <= 0)
    return AmberLayer(cc, analysis, inputs, trainable, Tuple(outputs), nominal, additive, parallel)
end

LuxCore.initialparameters(::Random.AbstractRNG, m::AmberLayer) = map(_ -> zeros(1), m.nominal)
LuxCore.initialstates(::Random.AbstractRNG, ::AmberLayer) = (;)

function components(m::AmberLayer, ps)
    keys(ps) == keys(m.trainable) || throw(ArgumentError("unexpected Amber parameters"))
    return NamedTuple{keys(ps)}(map(keys(ps)) do k
        v = m.nominal[k]
        k in m.linear ? v + only(ps[k]) : v * exp(only(ps[k]))
    end)
end

function amber_circuit(m::AmberLayer, ps)
    p = components(m, ps)
    return Amber.with_parameters(m.circuit, (m.trainable[k] => p[k] for k in keys(p))...)
end

# Columns have independent workspaces. Keep a single-threaded path for
# small batches, nested parallelism and non-thread-safe device callbacks.
function _batch_foreach(f, m, n)
    if m.parallel && n > 1 && Threads.nthreads() > 1
        Threads.@threads :dynamic for b in 1:n
            f(b)
        end
    else
        foreach(f, 1:n)
    end
    return nothing
end

function _predict(m::AmberLayer, ps, x)
    y, _ = _simulate_batch(m, ps, x, false)
    m.analysis isa Amber.SmallSignal && return y::Array{Float64,4}
    return m.analysis isa Amber.Transient ? y::Array{Float64,3} : y::Matrix{Float64}
end

(m::AmberLayer)(x, ps, st) = _predict(m, ps, x), st

"""Assemble a block with independent drives before selecting Amber parameters and probes."""
AmberLayer(block::AnalogBlock; kwargs...) = AmberLayer(compose_electrical(block); kwargs...)
