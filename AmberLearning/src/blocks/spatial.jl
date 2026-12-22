"""
    ResistiveGrid(shape; conductance, capacitance)

Connect adjacent grid nodes with resistors and store local voltages on capacitors.
Each storage node has a 1 pS shunt to ground for its DC reference.
"""
function ResistiveGrid(shape; conductance, capacitance)
    shape = shape isa Integer ? (shape,) : Tuple(shape)
    isempty(shape) && throw(ArgumentError("grid needs at least one axis"))
    shape = _static_spatial_tuple(shape, length(shape))
    _static_positive(shape)
    indices = LinearIndices(shape)
    edges = [(indices[index], indices[index + CartesianIndex(ntuple(i -> Int(i == d), length(shape)))])
        for index in CartesianIndices(shape) for d in eachindex(shape) if index[d] < shape[d]]
    base = DiffusionLayer(edges; conductances=fill(conductance, length(edges)),
        capacitances=fill(capacitance, prod(shape)))
    return AnalogBlock(:ResistiveGrid, (; shape, conductance, capacitance, ninputs=0, noutputs=prod(shape));
        build=base.build)
end

"""
    DiffusionLayer(graph; conductances, capacitances, initial_voltages=zeros(length(capacitances)))

Diffuse node voltages through trainable edge conductances with local capacitive storage. Pass the undirected graph as a collection of 1-based endpoint pairs.
The output nodes expose the capacitor voltages. Use transient analysis with
explicit capacitor initial voltages for an undriven diffusion experiment. Each
capacitor has a 1 pS shunt to ground to establish its DC reference.
"""
function DiffusionLayer(graph; conductances, capacitances, initial_voltages=zeros(length(capacitances)))
    edges = Tuple.(collect(graph))
    G, C = collect(conductances), collect(capacitances)
    n = length(C)
    length(edges) == length(G) || throw(DimensionMismatch("one conductance per edge required"))
    isempty(C) && throw(ArgumentError("expected at least one vertex"))
    _static_nonnegative(G)
    _static_positive(C)
    initial_voltages = collect(initial_voltages)
    length(initial_voltages) == n || throw(DimensionMismatch("one initial voltage per vertex required"))
    all(isfinite, initial_voltages) || throw(ArgumentError("nonfinite initial voltage"))
    for (i, j) in edges
        i isa Integer && j isa Integer && 1 <= i <= n && 1 <= j <= n && i != j ||
            throw(ArgumentError("invalid graph edge"))
    end
    return AnalogBlock(:DiffusionLayer,
        (; graph=edges, conductances=G, capacitances=C, initial_voltages, ninputs=0, noutputs=n);
        build=(b, inputs, outputs, gnd, name) -> begin
            _static_arity(inputs, outputs, 0, n)
            for (k, ((i, j), g)) in enumerate(zip(edges, G))
                _static_branch!(b, outputs[i], outputs[j], g, Symbol(name, :_R, k))
            end
            for (i, c) in enumerate(C)
                Amber.add!(b, Amber.capacitor(outputs[i], gnd; value=c,
                    initial_voltage=initial_voltages[i]); name=Symbol(name, :_C, i))
                _static_branch!(b, outputs[i], gnd, 1e-12, Symbol(name, :_shunt, i))
            end
        end)
end

"""
    AnalogConv1D(kernel; stride, padding, input_shape)

Repeat a local one-dimensional weight pattern across input positions with shared
training parameters. The array implements spatial cross-correlation with zero
padding over the specified input shape.
Each tap has one ideal voltage source stage_weight_j.dc shared by all its
multipliers. Each output sums currents into 1 kΩ. Bus parasitics, mismatch
and multiplier input loading are omitted. Additional loads change the gain.
"""
AnalogConv1D(kernel::AbstractVector; stride=1, padding=0, input_shape) =
    _static_convolution(:AnalogConv1D, kernel, stride, padding, input_shape)

"""
    AnalogConv2D(kernel; stride, padding, input_shape)

Replicate a spatial kernel across a grid with zero padding and spatial cross-correlation.
A single kernel is shared across positions using the voltage buses described in AnalogConv1D.
Input, output and kernel indices use Julia column-major order.
"""
AnalogConv2D(kernel::AbstractMatrix; stride=1, padding=0, input_shape) =
    _static_convolution(:AnalogConv2D, kernel, stride, padding, input_shape)

"""
    AnalogPooling(window; input_shape, stride=window, mode=:mean)

Connect each complete window to an equal-conductance averaging node or a
behavioral maximum selector. Averaging nodes carry the load of downstream stages.
"""
function AnalogPooling(window; input_shape, stride=window, mode=:mean)
    window = window isa Integer ? (window,) : Tuple(window)
    isempty(window) && throw(ArgumentError("pooling needs at least one axis"))
    window = _static_spatial_tuple(window, length(window))
    stride = _static_spatial_tuple(stride, length(window))
    shape = _static_spatial_tuple(input_shape, length(window))
    _static_positive(window)
    _static_positive(stride)
    _static_positive(shape)
    mode in (:mean, :average, :max) || throw(ArgumentError("pooling mode must be :mean or :max"))
    dims = _static_window_shape(shape, window, stride, ntuple(_ -> 0, length(shape)))
    all(>(0), dims) || throw(DimensionMismatch("no complete windows"))
    params = (; window, stride, mode, input_shape=shape, ninputs=prod(shape), noutputs=prod(dims))
    return AnalogBlock(:AnalogPooling, params; build=(b, inputs, outputs, gnd, name) -> begin
        _static_arity(inputs, outputs, prod(shape), prod(dims))
        x = reshape(inputs, shape)
        for (index, i) in enumerate(CartesianIndices(dims))
            ranges = ntuple(d -> (i[d]-1)*stride[d] .+ (1:window[d]), length(shape))
            pins = vec(x[ranges...])
            prefix = Symbol(name, :_window, index)
            if mode === :max
                _physical_max!(b, pins, outputs[index], gnd, prefix)
            else
                for (j, pin) in enumerate(pins)
                    _static_branch!(b, pin, outputs[index], 1e-3, Symbol(prefix, :_, j))
                end
            end
        end
    end)
end

"""
    DifferenceOfGaussians(fine, coarse)

Instantiate two electrical filter networks and subtract their corresponding
output voltages using differential amplifiers.
"""
function DifferenceOfGaussians(fine::AnalogBlock, coarse::AnalogBlock)
    fp, cp = ports(fine), ports(coarse)
    ni, no = fp.input.channels, fp.output.channels
    ni == cp.input.channels && no == cp.output.channels ||
        throw(DimensionMismatch("filter port counts differ"))
    fp.output.quantity === cp.output.quantity === :voltage ||
        throw(ArgumentError("filter outputs must be voltages"))
    (ni == 0 || fp.input.quantity === cp.input.quantity === :voltage) ||
        throw(ArgumentError("shared filter inputs must be voltages"))
    return AnalogBlock(:DifferenceOfGaussians, (; fine, coarse, ninputs=ni, noutputs=no);
        build=(b, inputs, outputs, gnd, name) -> begin
            _static_arity(inputs, outputs, ni, no)
            high = _nodes(b, Symbol(name, :_fine), no)
            low = _nodes(b, Symbol(name, :_coarse), no)
            fine.build(b, inputs, high, gnd, Symbol(name, :_fine_filter))
            coarse.build(b, inputs, low, gnd, Symbol(name, :_coarse_filter))
            decoder = DifferentialDecoder()
            for i in eachindex(outputs)
                decoder.build(b, [high[i], low[i]], [outputs[i]], gnd, Symbol(name, :_diff, i))
            end
        end)
end

"""
    AnalogGraphLayer(graph; synapses, states)

Connect directed `(source, destination)` pairs with one electrical synapse per
edge and one electrical current-input state element per vertex. Each state
voltage controls its outgoing synapses. Incoming branch currents sum at the
input terminal of the destination state element.
"""
function AnalogGraphLayer(graph; synapses, states)
    edges = Tuple.(collect(graph))
    synapses, states = collect(synapses), collect(states)
    n = length(states)
    n > 0 || throw(ArgumentError("expected at least one vertex"))
    length(synapses) == length(edges) || throw(DimensionMismatch("one synapse per edge required"))
    for (i, j) in edges
        i isa Integer && j isa Integer && 1 <= i <= n && 1 <= j <= n ||
            throw(ArgumentError("invalid graph edge"))
    end
    for (blocks, input_quantity, output_quantity) in
            ((synapses, :voltage, :current), (states, :current, :voltage))
        for block in blocks
            block isa AnalogBlock || throw(ArgumentError("expected electrical blocks"))
            p = ports(block)
            p.input.channels == p.output.channels == 1 ||
                throw(DimensionMismatch("graph blocks must have one input and one output"))
            p.input.quantity === input_quantity && p.output.quantity === output_quantity ||
                throw(ArgumentError("invalid graph block terminal quantities"))
        end
    end
    return AnalogBlock(:AnalogGraphLayer, (; graph=edges, synapses, states, ninputs=0, noutputs=n);
        build=(b, inputs, outputs, gnd, name) -> begin
            _static_arity(inputs, outputs, 0, n)
            summing = _nodes(b, Symbol(name, :_sum), n)
            for (k, ((src, dst), synapse)) in enumerate(zip(edges, synapses))
                synapse.build(b, [outputs[src]], [summing[dst]], gnd, Symbol(name, :_edge, k))
            end
            for i in eachindex(states)
                states[i].build(b, [summing[i]], [outputs[i]], gnd, Symbol(name, :_state, i))
            end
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
    shape = _static_spatial_tuple(input_shape, ndims(kernel))
    _static_positive(shape)
    dims = _static_window_shape(shape, size(kernel), stride, padding)
    all(>(0), dims) || throw(DimensionMismatch("no complete windows"))
    params = (; kernel, stride, padding, input_shape=shape, ninputs=prod(shape), noutputs=prod(dims))
    return AnalogBlock(kind, params; build=_convolution_builder(kernel, shape, dims, stride, padding))
end

# One DC control bus per tap, one multiplier and current injector per use.
# Ideal voltage sensing means no fan-out penalty in this realization.
function _convolution_builder(kernel, shape, dims, stride, padding)
    function build(b, ins, outs, g, name)
        _static_arity(ins, outs, prod(shape), prod(dims))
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
