abstract type LearningBlock end
abstract type Activation end

struct LinearActivation <: Activation end
struct TanhActivation <: Activation end

"""
    DenseCrossbar(inputs, outputs; activation=TanhActivation(), bias=false,
                  transresistance=1e3)

Differential conductance layer with effective weights `transresistance * (G⁺ - G⁻)`.
An optional last column is driven by a 1 V reference. The transresistance is in Ω.
"""
struct DenseCrossbar{A <: Activation} <: LearningBlock
    inputs::Int
    outputs::Int
    activation::A
    bias::Bool
    transresistance::Float64
    path::Symbol

    function DenseCrossbar(
            inputs::Integer, outputs::Integer;
            activation::Activation = TanhActivation(), bias::Bool = false,
            transresistance::Real = 1.0e3, path::Symbol = :anonymous
        )
        inputs > 0 && outputs > 0 || throw(ArgumentError("channel counts must be positive"))
        r = Float64(transresistance)
        isfinite(r) && r > 0 || throw(ArgumentError("transresistance must be finite and positive"))
        return new{typeof(activation)}(inputs, outputs, activation, bias, r, path)
    end
end

"""Connect compatible blocks in order."""
struct Sequential{B <: Tuple} <: LearningBlock
    blocks::B

    function Sequential(blocks::LearningBlock...)
        isempty(blocks) && throw(ArgumentError("a network needs at least one block"))
        for (left, right) in zip(blocks, Base.tail(blocks))
            _outputs(left) == _inputs(right) || throw(DimensionMismatch("adjacent channel counts must match"))
        end
        return new{typeof(blocks)}(blocks)
    end
end

"""Add a dimension-preserving block's output to its input in the software model."""
struct Residual{B <: LearningBlock} <: LearningBlock
    block::B

    function Residual(block::LearningBlock)
        _inputs(block) == _outputs(block) || throw(DimensionMismatch("residual channel counts must match"))
        return new{typeof(block)}(block)
    end
end

_inputs(block::DenseCrossbar) = block.inputs
_outputs(block::DenseCrossbar) = block.outputs
_inputs(block::Sequential) = _inputs(first(block.blocks))
_outputs(block::Sequential) = _outputs(last(block.blocks))
_inputs(block::Residual) = _inputs(block.block)
_outputs(block::Residual) = _outputs(block.block)
_columns(block::DenseCrossbar) = block.inputs + Int(block.bias)

"""
    conductance_parameters(block, weights; floor=0)

Encode dimensionless weights in two nonnegative conductance arrays in siemens.
Pass one matrix per dense layer, using tuples for sequential blocks. Include the
bias in the last weight column when enabled. The floor is a common conductance
added to both arrays.
"""
function conductance_parameters(block::DenseCrossbar, weights::AbstractMatrix{<:AbstractFloat}; floor = 0)
    size(weights) == (block.outputs, _columns(block)) ||
        throw(DimensionMismatch("weight matrix must have one row per output and one column per input or bias"))
    all(isfinite, weights) || throw(ArgumentError("weights must be finite"))
    isfinite(floor) && floor >= 0 || throw(ArgumentError("conductance floor must be finite and nonnegative"))
    r = convert(eltype(weights), block.transresistance)
    isfinite(r) && r > 0 || throw(ArgumentError("transresistance is outside the weight element type's range"))
    scaled = weights ./ r
    baseline = convert(eltype(weights), floor)
    gplus = max.(scaled, zero(eltype(weights))) .+ baseline
    gminus = max.(-scaled, zero(eltype(weights))) .+ baseline
    all(isfinite, gplus) && all(isfinite, gminus) || throw(ArgumentError("encoded conductances must be finite"))
    return (; gplus, gminus)
end

function conductance_parameters(block::Sequential, weights::Tuple; floor = 0)
    length(weights) == length(block.blocks) || throw(DimensionMismatch("one weight specification per block is required"))
    return map((layer, matrix) -> conductance_parameters(layer, matrix; floor), block.blocks, weights)
end

conductance_parameters(block::Residual, weights; floor = 0) = conductance_parameters(block.block, weights; floor)

_activate(::LinearActivation, x) = x
_activate(::TanhActivation, x) = tanh.(x)

function _forward(block::DenseCrossbar, parameters, x)
    r = convert(eltype(parameters.gplus), block.transresistance)
    weights = (parameters.gplus .- parameters.gminus) .* r
    z = block.bias ? weights[:, 1:block.inputs] * x .+ weights[:, end:end] : weights * x
    return _activate(block.activation, z)
end

_forward(block::Sequential, parameters, x) = _forward_chain(block.blocks, parameters, x)
_forward(block::Residual, parameters, x) = x .+ _forward(block.block, parameters, x)
_forward_chain(::Tuple{}, ::Tuple{}, x) = x
function _forward_chain(blocks::Tuple, parameters::Tuple, x)
    y = _forward(first(blocks), first(parameters), x)
    return _forward_chain(Base.tail(blocks), Base.tail(parameters), y)
end

function _check_shape(block::DenseCrossbar, parameters)
    expected = (block.outputs, _columns(block))
    size(parameters.gplus) == size(parameters.gminus) == expected ||
        throw(DimensionMismatch("conductance matrices must match the crossbar shape"))
    return nothing
end

function _check_shape(block::Sequential, parameters::Tuple)
    length(parameters) == length(block.blocks) || throw(DimensionMismatch("one parameter pair per block is required"))
    foreach(_check_shape, block.blocks, parameters)
    return nothing
end

_check_shape(block::Residual, parameters) = _check_shape(block.block, parameters)

function _check_batch(block, parameters, inputs)
    _check_shape(block, parameters)
    size(inputs, 1) == _inputs(block) || throw(DimensionMismatch("incorrect number of input channels"))
    size(inputs, 2) > 0 || throw(ArgumentError("batch must contain at least one sample"))
    return nothing
end

function _check_targets(block, inputs, targets)
    size(targets) == (_outputs(block), size(inputs, 2)) ||
        throw(DimensionMismatch("targets must have one column per sample and one row per output"))
    return nothing
end

"""Run the ideal software model. Input and output matrices have one sample per column."""
function forward(block::LearningBlock, parameters, inputs::AbstractMatrix)
    _check_batch(block, parameters, inputs)
    return _forward(block, parameters, inputs)
end

_squared_error(block, parameters, inputs, targets) =
    sum(abs2, _forward(block, parameters, inputs) .- targets) / (2 * size(inputs, 2))

"""Half the sum of squared output errors, averaged over samples."""
function squared_error(block::LearningBlock, parameters, inputs::AbstractMatrix, targets::AbstractMatrix)
    _check_batch(block, parameters, inputs)
    _check_targets(block, inputs, targets)
    return _squared_error(block, parameters, inputs, targets)
end

function _software_gradient(block, parameters, inputs, targets)
    gradient = Enzyme.make_zero(parameters)
    _, loss = Enzyme.autodiff(
        Enzyme.ReverseWithPrimal, Enzyme.Const(_squared_error), Enzyme.Active,
        Enzyme.Const(block), Enzyme.Duplicated(parameters, gradient),
        Enzyme.Const(inputs), Enzyme.Const(targets),
    )
    return (; loss, gradient)
end

"""Compute the software loss and its Enzyme gradient with respect to the conductances."""
function software_gradient(block::LearningBlock, parameters, inputs::AbstractMatrix, targets::AbstractMatrix)
    _check_batch(block, parameters, inputs)
    _check_targets(block, inputs, targets)
    return _software_gradient(block, parameters, inputs, targets)
end

"""Initialise an Optimisers.jl rule on the conductance parameter tree."""
optimizer_state(rule, parameters) = Optimisers.setup(rule, parameters)

_project_conductances(p::AbstractArray) = max.(p, zero(eltype(p)))
_project_conductances(p::Union{Tuple, NamedTuple}) = map(_project_conductances, p)

"""Apply an ideal Optimisers.jl update, then project conductances to the nonnegative orthant."""
function ideal_update(state, parameters, gradient)
    state, updated = Optimisers.update(state, parameters, gradient)
    return state, _project_conductances(updated)
end

"""Compile a software forward batch with Reactant using representative device arrays."""
function compile_batch end

"""Compile a software loss and Enzyme gradient with Reactant using representative device arrays."""
function compile_batch_gradient end

"""Map a supported Lux model and its parameter tree to a block and conductances."""
function realize end
