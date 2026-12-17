"""
    RCStateSpace(tau, weights)

Independent low-pass modes driven by one voltage, with a signed linear readout.
Time constants are in seconds. Each mode obeys τ dx/dt = u - x.
"""
struct RCStateSpace
    tau::Vector{Float64}
    weights::Vector{Float64}
    function RCStateSpace(tau, weights)
        t, w = collect(Float64, tau), collect(Float64, weights)
        length(t) == length(w) || throw(DimensionMismatch("one weight per mode required"))
        !isempty(t) && all(_positive, t) && all(isfinite, w) ||
            throw(ArgumentError("expected positive finite time constants and finite weights"))
        return new(t, w)
    end
end

function _check_sequence(m, dt, x, state)
    _positive(dt) || throw(ArgumentError("sample duration must be finite and positive"))
    ndims(x) == 2 && !isempty(x) && eltype(x) <: AbstractFloat ||
        throw(ArgumentError("expected a nonempty floating-point batch × time matrix"))
    size(state) == (length(m.tau), size(x, 1)) && eltype(state) == eltype(x) ||
        throw(DimensionMismatch("expected a modes × batch state with the input element type"))
end

function _ssm_loop(x, state, decay, weights)
    output = similar(x)
    for k in axes(x, 2)
        state = state .+ decay .* (reshape(x[:, k], 1, :) .- state)
        output[:, k] = vec(sum(weights .* state; dims = 1))
    end
    return (; output, state)
end

"""
    run_sequence(model, dt, x; state)

Exact zero-order hold recurrence. Each row is an independent sequence.
Outputs are sampled at interval ends. Pass the returned modes × batch state
to continue a sequence across chunks. Default initial state is discharged.
"""
function run_sequence(m::RCStateSpace, dt::Real, x::AbstractMatrix;
        state = zeros(eltype(x), length(m.tau), size(x, 1)))
    _check_sequence(m, dt, x, state)
    T = eltype(x)
    return _ssm_loop(x, state, T.(-expm1.(-dt ./ m.tau)), T.(m.weights))
end

"""Compile a Reactant sequence callable accepting device arrays (input, initial_state)."""
function compile_sequence end

"""
    sequence_circuit(model, input, target, dt)

Build a continuous-time RC bank with electrical sensitivity replicas. The
readout, half squared error and its gradients with respect to weights and
log time constants are voltages. All integrators start discharged.
"""
function sequence_circuit(m::RCStateSpace, input::AbstractVector, target::AbstractVector, dt::Real)
    length(input) == length(target) || throw(DimensionMismatch("one target per interval required"))
    !isempty(input) && all(isfinite, input) && all(isfinite, target) &&
        _positive(dt * length(input)) || throw(ArgumentError("invalid sequence or duration"))
    b = CircuitBuilder(:SequenceGradient)
    g = ground!(b, :gnd)
    duration = dt * length(input)
    function stimulus(name, values)
        v = collect(Float64, values)
        # At a discontinuity use the left limit for the preceding interval.
        wave(t) = v[clamp(ceil(Int, t / dt - 32eps(Float64) * length(v)), 1, length(v))]
        port = node!(b, name)
        add!(b, voltage_source(port, g; waveform = wave); name)
        return port
    end
    u, teacher = stimulus(:stimulus, input), stimulus(:teacher, target)
    y = node!(b, :prediction)
    err = node!(b, :error)
    add!(b, voltage_controlled_voltage_source(y, teacher, err, g))
    function integrate(name, a, other, gain)
        product = node!(b)
        add!(b, analog_multiplier(a, g, other, g, product, g; gain))
        memory = node!(b, name)
        cap = 1e-8
        add!(b, Amber.transconductance(product, g, g, memory; gm = cap / duration))
        add!(b, capacitor(memory, g; value = cap))
        add!(b, conductance(memory, g; value = 1e-12))
    end
    integrate(:loss, err, err, 0.5)
    previous = g
    for i in eachindex(m.tau)
        x = node!(b, Symbol(:mode_, i))
        s = node!(b, Symbol(:sensitivity_, i))
        gm = 1e-4
        add!(b, conductance(u, x; value = gm))
        add!(b, capacitor(x, g; value = gm * m.tau[i]))
        # s = ∂x/∂log(τ), so τ ds/dt = x - u - s.
        add!(b, Amber.transconductance(x, u, g, s; gm))
        add!(b, conductance(s, g; value = gm))
        add!(b, capacitor(s, g; value = gm * m.tau[i]))
        total = i == length(m.tau) ? y : node!(b)
        add!(b, voltage_controlled_voltage_source(x, g, total, previous; gain = m.weights[i]))
        previous = total
        integrate(Symbol(:weight_gradient_, i), err, x, 1.0)
        integrate(Symbol(:logtau_gradient_, i), err, s, m.weights[i])
    end
    return finish(b)
end

"""
    sequence_gradient(model, input, target, dt; substeps=100)

Read gradients of the time average of half squared voltage error in one Amber
transient. No numerical differentiation or optimizer. Accumulators have a
10⁴ s leakage time constant. Use durations much shorter than this scale.
"""
function sequence_gradient(m::RCStateSpace, input, target, dt; substeps::Integer = 100)
    substeps > 0 || throw(ArgumentError("substeps must be positive"))
    circuit = sequence_circuit(m, input, target, dt)
    trace = Amber.transient(circuit, 0.0 => length(input) * dt;
        initial = :discharged, adaptive = false, method = :bdf1, max_step = dt / substeps)
    last_voltage(node) = _measure(trace, node, length(trace.axis))
    bank(prefix) = [last_voltage(Symbol(prefix, i)) for i in eachindex(m.tau)]
    gradient = (weights = bank(:weight_gradient_), logtau = bank(:logtau_gradient_))
    return (; loss = last_voltage(:loss), gradient, output = last_voltage(:prediction), trace)
end
