function _check_rc_batch(block, dt, inputs, scales)
    step = dt / (block.resistance * block.capacitance)
    _positive(step) || throw(ArgumentError("dt / RC must be finite and positive"))
    ndims(inputs) == 2 && ndims(scales) == 1 && !isempty(inputs) && !isempty(scales) ||
        throw(ArgumentError("expected a nonempty stimulus matrix and time constant vector"))
    eltype(inputs) === eltype(scales) && eltype(inputs) <: AbstractFloat ||
        throw(ArgumentError("stimuli and scales must share a floating-point type"))
    return step
end

function _rc_stage(inputs, weight)
    output = similar(inputs)
    state = zero(inputs[:, :, 1])
    for t in axes(inputs, 3)
        state = state .+ weight .* (inputs[:, :, t] .- state)
        output[:, :, t] = state
    end
    return output
end

function _rc_batch(stage, stages, step, inputs, scales)
    weight = step ./ (step .+ reshape(scales, 1, :))
    signal = repeat(reshape(inputs, size(inputs, 1), 1, :), 1, length(scales), 1)
    for _ in 1:stages
        signal = stage(signal, weight)
    end
    return signal
end

"""
    rc_batch(block::BufferedRC, dt, inputs, scales)

Simulate independent zero-initialized cascades with backward Euler steps of
`dt` seconds. Each row of `inputs` gives one stimulus in volts at step ends.
Each positive scale multiplies the nominal RC time constant in every stage.
Return output volts indexed by sample, variation and time step.
"""
function rc_batch(block::BufferedRC, dt::Real, inputs, scales)
    step = _check_rc_batch(block, dt, inputs, scales)
    all(_positive, scales) || throw(ArgumentError("RC scales must be finite and positive"))
    return _rc_batch(_rc_stage, block.stages, eltype(inputs)(step), inputs, scales)
end

"""
    compile_rc_batch(block::BufferedRC, dt, device_inputs, device_scales)

Compile a Reactant callable accepting `(device_inputs, device_scales)` with
the same shapes and types. Ensure positive finite scales before device transfer.
"""
function compile_rc_batch end

"""
    RCStep(block::BufferedRC, dt; T=Float32)

A LuxCore layer for one backward Euler step of an independent buffered RC
cascade per feature and batch member. Pass a feature × batch voltage matrix.
Carry the returned state between samples of a sequence. Reuse the initial
state to discharge all stages before a new sequence or a batch size change.
The component values are fixed. State stores capacitor voltages in volts.
"""
struct RCStep{N,T} <: LuxCore.AbstractLuxLayer
    block::BufferedRC
    weight::T
    function RCStep(block::BufferedRC, dt::Real; T::Type{<:AbstractFloat} = Float32)
        h = dt / (block.resistance * block.capacitance)
        _positive(h) || throw(ArgumentError("dt / RC must be finite and positive"))
        weight = T(h / (1 + h))
        _positive(weight) || throw(ArgumentError("step underflows the chosen precision"))
        return new{block.stages,T}(block, weight)
    end
end

LuxCore.initialparameters(::Random.AbstractRNG, ::RCStep) = (;)
LuxCore.initialstates(::Random.AbstractRNG, ::RCStep{N,T}) where {N,T} =
    (; voltages = ntuple(_ -> zeros(T, 1, 1), N), initialized = Val(false))

function (layer::RCStep{N})(x::AbstractMatrix, ps, st) where N
    if st.initialized isa Val{true} && size(first(st.voltages)) != size(x)
        throw(DimensionMismatch("reset capacitor state before changing batch or feature dimensions"))
    end
    signal = x
    voltages = ()
    for i in 1:N
        previous = st.voltages[i]
        signal = previous .+ layer.weight .* (signal .- previous)
        voltages = (voltages..., signal)
    end
    return signal, (; voltages, initialized = Val(true))
end
