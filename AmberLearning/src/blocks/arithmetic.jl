function _architecture_block(build, kind, ni, no, params=(;))
    ni > 0 && no > 0 || throw(ArgumentError("channel counts must be positive"))
    return AnalogBlock(kind, (; params..., ninputs=ni, noutputs=no);
        build=(b, inputs, outputs, g, name) -> begin
            _static_arity(inputs, outputs, ni, no)
            build(b, inputs, outputs, g, name)
        end)
end

function _arithmetic_source!(b, pins, out, g, name, law, gradient)
    controls = Tuple((pin, g) for pin in pins)
    Amber.add!(b, Amber.behavioral_voltage_source(controls, out, g;
        voltage=(v,t) -> law(v), gradient=(v,t) -> gradient(v)); name)
end

function _arithmetic_unary(kind, law, slope, params=(;))
    return _architecture_block(kind, 1, 1, params) do b, x, y, g, name
        _arithmetic_source!(b, x, only(y), g, name, v -> law(v[1]),
            v -> (slope(v[1]), 0.0, 0.0, 0.0))
    end
end

function _multiply!(b, a, d, out, g, name; gain=1.0)
    Amber.add!(b, Amber.analog_multiplier(a, g, d, g, out, g; gain); name)
end

function _voltage_matrix(kind, weights, params=(;))
    W = float.(copy(weights))
    all(isfinite, W) || throw(ArgumentError("nonfinite weights"))
    no, ni = size(W)
    taps = [findall(!iszero, W[i,:]) for i in 1:no]
    stages = [isempty(taps[i]) ? nothing : VoltageSum(W[i,taps[i]]) for i in 1:no]
    return _architecture_block(kind, ni, no, params) do b, x, y, g, name
        for i in 1:no
            prefix = Symbol(name, :_row_, i)
            if isnothing(stages[i])
                Amber.add!(b, Amber.voltage_source(y[i], g; dc=0.0); name=prefix)
            else
                stages[i].build(b, x[taps[i]], [y[i]], g, prefix)
            end
        end
    end
end

"""
    Sigmoid(; scale=1.0)

Logistic voltage transfer with a positive input voltage scale.
"""
function Sigmoid(; scale=1.0)
    _static_positive((scale,))
    law(v) = (1 + tanh(v / (2scale))) / 2
    return _arithmetic_unary(:Sigmoid, law, v -> law(v)*(1-law(v))/scale, (; scale))
end

"""
    SiLU(; scale=1.0)

Multiply a voltage by its logistic gate; the input drives both stages.
"""
function SiLU(; scale=1.0)
    gate = Sigmoid(; scale)
    return _architecture_block(:SiLU, 1, 1, (; scale)) do b, x, y, g, name
        z = Amber.node!(b, Symbol(name, :_gate))
        gate.build(b, x, [z], g, Symbol(name, :_sigmoid))
        _multiply!(b, only(x), z, only(y), g, name)
    end
end

function _gated_product(kind, channels, gate)
    return _architecture_block(kind, 2channels, channels, (; channels, gate)) do b, x, y, g, name
        z = _nodes(b, Symbol(name, :_gate), channels)
        for i in 1:channels
            gate.build(b, [x[channels+i]], [z[i]], g, Symbol(name, :_control_, i))
            _multiply!(b, x[i], z[i], y[i], g, Symbol(name, :_product_, i))
        end
    end
end

"""
    GLU(channels=1; scale=1.0)

Multiply each input voltage by the sigmoid of a separate control voltage.
"""
GLU(channels::Integer=1; scale=1.0) = _gated_product(:GLU, channels, Sigmoid(; scale))

"""
    SwiGLU(channels=1; scale=1.0)

Multiply each input voltage by a separate SiLU-transformed control.
"""
SwiGLU(channels::Integer=1; scale=1.0) = _gated_product(:SwiGLU, channels, SiLU(; scale))

"""
    GEGLU(channels=1)

Multiply each input by a separate gate using the tanh approximation to GELU.
"""
function GEGLU(channels::Integer=1)
    k = sqrt(2/π)
    h(x) = tanh(k*(x + 0.044715x^3))
    gate = _arithmetic_unary(:GELU, x -> x*(1+h(x))/2,
        x -> (1+h(x) + x*(1-h(x)^2)*k*(1+0.134145x^2))/2)
    return _gated_product(:GEGLU, channels, gate)
end

"""
    HadamardProduct(channels=1; scale=1.0)

Multiply paired voltages. All first operands precede the second operands.
"""
function HadamardProduct(channels::Integer=1; scale=1.0)
    return _architecture_block(:HadamardProduct, 2channels, channels, (; channels, scale)) do b,x,y,g,name
        for i in 1:channels
            _multiply!(b, x[i], x[channels+i], y[i], g, Symbol(name, :_, i); gain=scale)
        end
    end
end

"""
    OuterProduct(rows, columns)

Produce an outer product of two voltage vectors in column-major order.
"""
function OuterProduct(rows::Integer, columns::Integer)
    _static_positive((rows, columns))
    return _architecture_block(:OuterProduct, rows+columns, rows*columns, (; rows, columns)) do b,x,y,g,name
        for j in 1:columns, i in 1:rows
            k = i+(j-1)*rows
            _multiply!(b, x[i], x[rows+j], y[k], g, Symbol(name, :_, k))
        end
    end
end

function _product_sum(kind, products, weights, params)
    net = Sequential(products, VoltageSum(weights))
    return _architecture_block(kind, _inwidth(net), 1, params) do b,x,y,g,name
        net.build(b,x,y,g,name)
    end
end

"""
    MultiplicativeMixer(weights)

Weighted sum of pairwise voltage products.
"""
MultiplicativeMixer(weights::AbstractVector) =
    _product_sum(:MultiplicativeMixer, HadamardProduct(length(weights)), weights, (; weights=copy(weights)))

"""
    Bilinear(weights)

Apply a bilinear form to two voltage vectors using multipliers and a voltage sum.
"""
Bilinear(weights::AbstractMatrix) =
    _product_sum(:Bilinear, OuterProduct(size(weights)...), vec(weights), (; weights=copy(weights)))

"""
    DotProduct(channels)

Sum the products of corresponding entries of two voltage vectors.
"""
DotProduct(channels::Integer) =
    _product_sum(:DotProduct, HadamardProduct(channels), ones(channels), (; channels))

"""
    Squarer(; scale=1.0)

Square one voltage with a four-quadrant multiplier.
"""
function Squarer(; scale=1.0)
    return _architecture_block(:Squarer, 1, 1, (; scale)) do b,x,y,g,name
        _multiply!(b, only(x), only(x), only(y), g, name; gain=scale)
    end
end

"""
    SquareRoot(; epsilon=1e-12)

Take the square root of the positive input excursion with a positive voltage floor.
"""
function SquareRoot(; epsilon=1e-12)
    _static_positive((epsilon,))
    return _arithmetic_unary(:SquareRoot, x -> sqrt(max(x, epsilon)),
        x -> x>epsilon ? inv(2sqrt(x)) : 0.0, (; epsilon))
end

"""
    AnalogDivider(; epsilon=1e-6)

Divide by a nonnegative denominator voltage floored at `epsilon` for DC convergence.
"""
function AnalogDivider(; epsilon=1e-6)
    _static_positive((epsilon,))
    return _architecture_block(:AnalogDivider, 2, 1, (; epsilon)) do b,x,y,g,name
        d(v) = max(v[2], epsilon)
        _arithmetic_source!(b, x, only(y), g, name, v -> v[1]/d(v),
            v -> (inv(d(v)), v[2]>epsilon ? -v[1]/d(v)^2 : 0.0, 0.0, 0.0))
    end
end

"""
    MeanSubtraction(channels)

Subtract the instantaneous channel mean with a shared summing node.
"""
function MeanSubtraction(channels::Integer)
    return _architecture_block(:MeanSubtraction, channels, channels, (; channels)) do b,x,y,g,name
        mean = Amber.node!(b, Symbol(name, :_mean))
        VoltageSum(fill(inv(Float64(channels)), channels)).build(b,x,[mean],g,Symbol(name,:_sum))
        for i in eachindex(x)
            _static_vcvs!(b, x[i], mean, y[i], g, 1, Symbol(name,:_difference_,i))
        end
    end
end

"""
    RMSDetector(channels; epsilon=1e-12)

Measure the instantaneous RMS across voltage channels using square, mean and root stages.
"""
function RMSDetector(channels::Integer; epsilon=1e-12)
    _static_positive((channels, epsilon))
    return _architecture_block(:RMSDetector, channels, 1, (; channels, epsilon)) do b,x,y,g,name
        sq = _nodes(b,Symbol(name,:_square),channels)
        mean = Amber.node!(b,Symbol(name,:_mean))
        for i in eachindex(x)
            _multiply!(b,x[i],x[i],sq[i],g,Symbol(name,:_square_,i))
        end
        VoltageSum(fill(inv(Float64(channels)),channels)).build(b,sq,[mean],g,Symbol(name,:_sum))
        SquareRoot(; epsilon).build(b,[mean],y,g,Symbol(name,:_root))
    end
end

function _channel_norm(kind, channels, groups, center, epsilon)
    _static_positive((channels, groups, epsilon))
    channels % groups == 0 || throw(ArgumentError("channels must divide evenly into groups"))
    width = div(channels,groups)
    rms = RMSDetector(width; epsilon=epsilon^2)
    divider = AnalogDivider(; epsilon)
    return _architecture_block(kind, channels, channels, (; channels, groups, epsilon)) do b,x,y,g,name
        for j in 1:groups
            range = (j-1)*width+1:j*width
            prefix = Symbol(name,:_group_,j)
            data = x[range]
            if center
                data = _nodes(b,Symbol(prefix,:_center),width)
                MeanSubtraction(width).build(b,x[range],data,g,Symbol(prefix,:_remove_mean))
            end
            norm = Amber.node!(b,Symbol(prefix,:_rms))
            rms.build(b,data,[norm],g,Symbol(prefix,:_detector))
            for (i,k) in enumerate(range)
                divider.build(b,[data[i],norm],[y[k]],g,Symbol(prefix,:_divide_,i))
            end
        end
    end
end

"""
    RMSNorm(channels; epsilon=1e-6)

Normalize voltage channels by their instantaneous RMS with a denominator floor.
"""
RMSNorm(channels::Integer; epsilon=1e-6) = _channel_norm(:RMSNorm,channels,1,false,epsilon)
"""
    LayerNorm(channels; epsilon=1e-6)

Center all voltage channels and divide by their centered RMS.
"""
LayerNorm(channels::Integer; epsilon=1e-6) = _channel_norm(:LayerNorm,channels,1,true,epsilon)
"""
    GroupNorm(channels; groups, epsilon=1e-6)

Center and normalize consecutive equal-width groups of voltage channels.
"""
GroupNorm(channels::Integer; groups::Integer, epsilon=1e-6) =
    _channel_norm(:GroupNorm,channels,groups,true,epsilon)
"""
    ChannelNorm(channels; samples, epsilon=1e-6)

Center and normalize the consecutive samples supplied for each channel.
"""
ChannelNorm(channels::Integer; samples::Integer, epsilon=1e-6) =
    _channel_norm(:ChannelNorm,channels*samples,channels,true,epsilon)

"""
    CosineSimilarity(channels; epsilon=1e-6)

Divide the dot-product voltage by the product of the two vector norms.
"""
function CosineSimilarity(channels::Integer; epsilon=1e-6)
    _static_positive((channels, epsilon))
    rms = RMSDetector(channels; epsilon=epsilon^2)
    return _architecture_block(:CosineSimilarity,2channels,1,(; channels,epsilon)) do b,x,y,g,name
        dot, a, d, norm = _nodes(b,Symbol(name,:_work),4)
        DotProduct(channels).build(b,x,[dot],g,Symbol(name,:_dot))
        rms.build(b,x[1:channels],[a],g,Symbol(name,:_a))
        rms.build(b,x[channels+1:end],[d],g,Symbol(name,:_b))
        _multiply!(b,a,d,norm,g,Symbol(name,:_multiply);gain=channels)
        AnalogDivider(; epsilon).build(b,[dot,norm],y,g,Symbol(name,:_divide))
    end
end
