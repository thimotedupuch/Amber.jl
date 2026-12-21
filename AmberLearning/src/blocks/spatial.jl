"""
    ResistiveGrid(shape; conductance, capacitance)

Connect adjacent grid nodes with resistors and store local voltages on capacitors.
"""
function ResistiveGrid(shape; conductance, capacitance)
    shape = shape isa Integer ? (shape,) : Tuple(shape)
    isempty(shape) && throw(ArgumentError("grid needs at least one axis"))
    _static_positive(shape)
    indices = LinearIndices(shape)
    edges = [(indices[index], indices[index + CartesianIndex(ntuple(i -> Int(i == d), length(shape)))])
        for index in CartesianIndices(shape) for d in eachindex(shape) if index[d] < shape[d]]
    base = DiffusionLayer(edges; conductances=fill(conductance, length(edges)),
        capacitances=fill(capacitance, prod(shape)))
    return AnalogBlock(:ResistiveGrid, (; shape, conductance, capacitance),
        (x, dt) -> reshape(base(vec(x), dt), shape); build=base.build)
end

"""
    DiffusionLayer(graph; conductances, capacitances)

Diffuse node voltages through trainable edge conductances with local capacitive storage. Pass the undirected graph as a collection of 1-based endpoint pairs.
`block(voltage, dt)` takes one backward Euler diffusion step.
"""
function DiffusionLayer(graph; conductances, capacitances)
    edges = Tuple.(collect(graph))
    G, C = collect(conductances), collect(capacitances)
    n = length(C)
    length(edges) == length(G) || throw(DimensionMismatch("one conductance per edge required"))
    isempty(C) && throw(ArgumentError("expected at least one vertex"))
    _static_nonnegative(G)
    _static_positive(C)
    L = zeros(promote_type(eltype(G), eltype(C)), n, n)
    for ((i, j), g) in zip(edges, G)
        1 <= i <= n && 1 <= j <= n && i != j || throw(ArgumentError("invalid graph edge"))
        L[i,i] += g
        L[j,j] += g
        L[i,j] -= g
        L[j,i] -= g
    end
    return AnalogBlock(:DiffusionLayer, (; graph=edges, conductances=G, capacitances=C),
        (x, dt) -> begin
            _static_channels(x, n)
            _static_nonnegative((dt,))
            (LinearAlgebra.Diagonal(C) + dt*L) \ (C .* x)
        end; build=(b, inputs, outputs, gnd, name) -> begin
            _static_arity(inputs, outputs, 0, n)
            for (k, ((i, j), g)) in enumerate(zip(edges, G))
                _static_branch!(b, outputs[i], outputs[j], g, Symbol(name, :_R, k))
            end
            for (i, c) in enumerate(C)
                Amber.add!(b, Amber.capacitor(outputs[i], gnd; value=c); name=Symbol(name, :_C, i))
            end
        end)
end

"""
    AnalogConv1D(kernel; stride, padding, input_shape=nothing)

Repeat a local one-dimensional weight pattern across input positions with shared
training parameters. Evaluate `block(x; weights=kernel)` using zero padding and
spatial cross-correlation. Supply input_shape for electrical assembly.
Each tap has one ideal voltage source stage_weight_j.dc shared by all its
multipliers. Each output sums currents into 1 kΩ. Bus parasitics, mismatch
and multiplier input loading are omitted. Additional loads change the gain.
"""
AnalogConv1D(kernel::AbstractVector; stride=1, padding=0, input_shape=nothing) =
    _static_convolution(:AnalogConv1D, kernel, stride, padding, input_shape)

"""
    AnalogConv2D(kernel; stride, padding, input_shape=nothing)

Replicate a spatial kernel across a grid with zero padding and spatial cross-correlation. Evaluate
`block(x; weights=kernel)` with a single weight matrix shared across positions.
Supply input_shape for the shared voltage buses described in AnalogConv1D.
Input, output and kernel indices use Julia column-major order.
"""
AnalogConv2D(kernel::AbstractMatrix; stride=1, padding=0, input_shape=nothing) =
    _static_convolution(:AnalogConv2D, kernel, stride, padding, input_shape)

"""
    AnalogPooling(window; stride, mode)

Aggregate local signals using `mode=:mean` or `mode=:max`. The functional model
uses complete windows and defaults to a stride equal to the window size.
"""
function AnalogPooling(window; stride=window, mode=:mean)
    window = window isa Integer ? (window,) : Tuple(window)
    stride = _static_spatial_tuple(stride, length(window))
    _static_positive(window)
    _static_positive(stride)
    reduce_window = if mode in (:mean, :average)
        v -> sum(v) / length(v)
    elseif mode === :max
        maximum
    else
        throw(ArgumentError("pooling mode must be :mean or :max"))
    end
    return AnalogBlock(:AnalogPooling, (; window, stride, mode), x -> begin
        ndims(x) == length(window) || throw(DimensionMismatch("pooling rank differs"))
        dims = _static_window_shape(size(x), window, stride, ntuple(_ -> 0, ndims(x)))
        map(CartesianIndices(dims)) do i
            ranges = ntuple(d -> (i[d]-1)*stride[d] .+ (1:window[d]), ndims(x))
            reduce_window(view(x, ranges...))
        end
    end)
end

"""
    DifferenceOfGaussians(fine, coarse)

Subtract two diffusion responses at different spatial scales to approximate a center-
surround filter.
"""
DifferenceOfGaussians(fine, coarse) = AnalogBlock(:DifferenceOfGaussians, (; fine, coarse),
    (x, args...; kwargs...) -> fine(x, args...; kwargs...) .- coarse(x, args...; kwargs...))

"""
    AnalogGraphLayer(graph; synapses, states)

Aggregate edge currents at graph vertices with local state elements. Supply directed
`(source, destination)` pairs with one callable synapse per edge and one callable
state update per vertex. `block(x, dt)` calls each update with the previous vertex
state, summed incoming synapse outputs and the step size.
"""
function AnalogGraphLayer(graph; synapses, states)
    edges = Tuple.(collect(graph))
    synapses, states = collect(synapses), collect(states)
    n = length(states)
    length(synapses) == length(edges) || throw(DimensionMismatch("one synapse per edge required"))
    for (i, j) in edges
        1 <= i <= n && 1 <= j <= n || throw(ArgumentError("invalid graph edge"))
    end
    return AnalogBlock(:AnalogGraphLayer, (; graph=edges, synapses, states), (x, dt) -> begin
        _static_channels(x, n)
        [states[i](x[i], sum((s(x[src]) for ((src, dst), s) in zip(edges, synapses) if dst == i);
            init=zero(x[i])), dt) for i in 1:n]
    end)
end

function _static_spatial_tuple(value, n)
    tuple = value isa Integer ? ntuple(_ -> value, n) : Tuple(value)
    length(tuple) == n && all(i -> i isa Integer, tuple) ||
        throw(ArgumentError("expected an integer per spatial axis"))
    return tuple
end

function _static_window_shape(shape, kernel, stride, padding)
    return ntuple(d -> max(0, fld(shape[d] + 2padding[d] - kernel[d], stride[d]) + 1), length(shape))
end

function _static_convolution(kind, kernel, stride, padding, input_shape)
    kernel = copy(kernel)
    isempty(kernel) && throw(ArgumentError("expected a nonempty kernel"))
    stride = _static_spatial_tuple(stride, ndims(kernel))
    padding = _static_spatial_tuple(padding, ndims(kernel))
    _static_positive(stride)
    _static_nonnegative(padding)
    all(isfinite,kernel) || throw(ArgumentError("nonfinite kernel"))
    shape = isnothing(input_shape) ? nothing : _static_spatial_tuple(input_shape,ndims(kernel))
    params = (; kernel, stride, padding, input_shape=shape)
    build = nothing
    if !isnothing(shape)
        _static_positive(shape)
        dims = _static_window_shape(shape,size(kernel),stride,padding)
        all(>(0),dims) || throw(DimensionMismatch("no complete windows"))
        params = (; params..., ninputs=prod(shape), noutputs=prod(dims))
        build = _convolution_builder(kernel,shape,dims,stride,padding)
    end
    return AnalogBlock(kind, params, (x; weights=kernel) -> begin
        isnothing(shape) || size(x)==shape || throw(DimensionMismatch("incorrect input shape"))
        ndims(x) == ndims(kernel) && size(weights) == size(kernel) ||
            throw(DimensionMismatch("convolution rank or kernel shape differs"))
        dims = _static_window_shape(size(x), size(weights), stride, padding)
        map(CartesianIndices(dims)) do i
            origin = CartesianIndex(ntuple(d -> (i[d]-1)*stride[d]-padding[d], ndims(x)))
            sum((weights[j] * x[origin+j] for j in CartesianIndices(weights)
                if checkbounds(Bool, x, origin+j)); init=zero(promote_type(eltype(weights), eltype(x))))
        end
    end; build)
end

# One DC control bus per tap, one multiplier and current injector per use.
# Ideal voltage sensing means no fan-out penalty in this realization.
function _convolution_builder(kernel, shape, dims, stride, padding)
    function build(b, ins, outs, g, name)
        x = reshape(ins,shape)
        y = reshape(outs,dims)
        controls = reshape(_nodes(b,Symbol(name,:_bus),length(kernel)),size(kernel))
        for j in eachindex(kernel)
            Amber.add!(b,Amber.voltage_source(controls[j],g;dc=float(kernel[j]));
                       name=Symbol(name,:_weight_,j))
        end
        for (index,i) in enumerate(CartesianIndices(dims))
            Amber.add!(b,Amber.resistor(y[i],g;value=1000.0);name=Symbol(name,:_load_,index))
            origin = CartesianIndex(ntuple(d -> (i[d]-1)*stride[d]-padding[d],length(shape)))
            for (tap,j) in enumerate(CartesianIndices(kernel))
                checkbounds(Bool,x,origin+j) || continue
                prefix = Symbol(name,:_cell_,index,:_,tap)
                product = Amber.node!(b,Symbol(prefix,:_product))
                Amber.add!(b,Amber.analog_multiplier(x[origin+j],g,controls[j],g,product,g);
                           name=Symbol(prefix,:_mul))
                Amber.add!(b,Amber.transconductance(product,g,g,y[i];gm=0.001);
                           name=Symbol(prefix,:_gm))
            end
        end
    end
end
