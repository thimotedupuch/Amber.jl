function _wire_ct_delay!(b,input,output,g,name,delay,impedance)
    if iszero(delay)
        _ct_sum!(b,[input],output,g,name,[1])
        return nothing
    end
    drive = _ct_node(b,name,:drive)
    tap = _ct_node(b,name,:terminated)
    _ct_sum!(b,[input],drive,g,Symbol(name,:_drive),[1])
    Amber.add!(b,Amber.ideal_transmission_line(drive,tap,g;impedance,delay);
        name=Symbol(name,:_line))
    Amber.add!(b,Amber.resistor(tap,g;value=impedance);name=Symbol(name,:_load))
    _ct_sum!(b,[tap],output,g,Symbol(name,:_buffer),[1])
    return nothing
end

function _ct_delays(delays)
    delays = collect(delays)
    !isempty(delays) && all(t -> isfinite(t) && t >= 0, delays) ||
        throw(ArgumentError("provide finite, nonnegative delays"))
    return delays
end

function _delay_bank(kind, delays, impedance)
    delays = _ct_delays(delays)
    impedance = _dynamic_positive(impedance,"characteristic impedance")
    function build(b, inputs, outputs, g, name)
        _dynamic_ports(inputs,outputs,1,length(delays))
        for (i,d) in enumerate(delays)
            _wire_ct_delay!(b,only(inputs),outputs[i],g,Symbol(name,:_tap_,i),d,impedance)
        end
    end
    return AnalogBlock(kind,(; delays,impedance,ninputs=1,noutputs=length(delays));build)
end

"""Wire a matched transmission line with buffered output and delay in seconds."""
DelayLine(delay; impedance=50) = _delay_bank(:DelayLine,[delay],impedance)

"""Expose a set of independently buffered transmission-line delay taps in seconds."""
TappedDelayLine(delays; impedance=50) = _delay_bank(:TappedDelayLine,delays,impedance)

_ct_tap_weights(weights::AbstractVector) = reshape(collect(weights),1,1,:)
_ct_tap_weights(weights) = weights

function _ct_temporal(kind, weights, delays, impedance)
    W = float.(collect(_ct_tap_weights(weights)))
    ndims(W) == 3 && !isempty(W) && all(isfinite,W) ||
        throw(ArgumentError("weights must be a finite nonempty output × input × tap array"))
    p,m,n = size(W)
    delays = _ct_delays(delays)
    length(delays) == n || throw(DimensionMismatch("expected one delay per tap"))
    impedance = _dynamic_positive(impedance,"characteristic impedance")
    function build(b,inputs,outputs,g,name)
        _dynamic_ports(inputs,outputs,m,p)
        taps = Matrix{eltype(inputs)}(undef,m,n)
        for k in 1:n, j in 1:m
            if iszero(delays[k])
                taps[j,k] = inputs[j]
            else
                tap = _ct_node(b,name,:tap_,j,:_,k)
                _wire_ct_delay!(b,inputs[j],tap,g,Symbol(name,:_line_,j,:_,k),delays[k],impedance)
                taps[j,k] = tap
            end
        end
        for i in 1:p
            _ct_sum!(b,vec(taps),outputs[i],g,Symbol(name,:_sum_,i),vec(W[i,:,:]))
        end
    end
    return AnalogBlock(kind,(; weights=W,delays,impedance,ninputs=m,noutputs=p);build)
end

"""
    AnalogFIR(weights; delay=1, impedance=50)

Wire a weighted sum of present and equally spaced delayed input voltages.
`delay` is the spacing in seconds.
"""
function AnalogFIR(weights; delay=1,impedance=50)
    coefficients = collect(weights)
    return _ct_temporal(:AnalogFIR,reshape(coefficients,1,1,:),delay.*(0:length(coefficients)-1),impedance)
end

"""
    AnalogIIR(numerator, denominator; delay=1, impedance=50)

Wire a delay-feedback filter with coefficients in ascending delay order and
a nonzero direct denominator coefficient. Choose stable feedback coefficients
before transient analysis.
"""
function AnalogIIR(numerator,denominator; delay=1,impedance=50)
    bcoef, acoef = collect(numerator),collect(denominator)
    !isempty(bcoef) && !isempty(acoef) && all(isfinite,bcoef) && all(isfinite,acoef) &&
        !iszero(first(acoef)) || throw(ArgumentError("invalid IIR coefficients"))
    delay = _dynamic_positive(delay,"delay")
    impedance = _dynamic_positive(impedance,"characteristic impedance")
    function build(b,inputs,outputs,g,name)
        _dynamic_ports(inputs,outputs,1,1)
        feeds = [only(inputs)]
        for (nodes, prefix, count) in ((inputs,:feed,length(bcoef)),(outputs,:feedback,length(acoef)))
            for k in 1:count-1
                tap = _ct_node(b,name,prefix,k)
                _wire_ct_delay!(b,only(nodes),tap,g,Symbol(name,:_,prefix,k),delay*k,impedance)
                push!(feeds,tap)
            end
        end
        weights = vcat(bcoef,-acoef[2:end])/first(acoef)
        _ct_sum!(b,feeds,only(outputs),g,Symbol(name,:_sum),weights)
    end
    return AnalogBlock(:AnalogIIR,(; numerator=bcoef,denominator=acoef,delay,impedance,ninputs=1,noutputs=1);build)
end

"""Wire causal voltage convolution from a vector of scalar taps or an output × input × tap array."""
function CausalConv1D(weights; delay=1, impedance=50)
    W = _ct_tap_weights(weights)
    return _ct_temporal(:CausalConv1D,W,delay.*(0:size(W,3)-1),impedance)
end

"""Wire causal convolution with altered tap spacing in seconds."""
function DilatedConv1D(weights; delay=1, dilation=2, impedance=50)
    dilation isa Integer && dilation > 0 || throw(ArgumentError("dilation must be a positive integer"))
    W = _ct_tap_weights(weights)
    return _ct_temporal(:DilatedConv1D,W,(delay*dilation).*(0:size(W,3)-1),impedance)
end

"""Apply an independent FIR filter to each channel. Rows of the coefficient matrix are channels."""
function DepthwiseConv(weights; delay=1, impedance=50)
    W = _ct_matrix(:DepthwiseConv,weights)
    n,k = size(W)
    channels = zeros(eltype(W),n,n,k)
    for i in 1:n
        channels[i,i,:] = W[i,:]
    end
    return _ct_temporal(:DepthwiseConv,channels,delay.*(0:k-1),impedance)
end

"""Wire an instantaneous channel mixing matrix."""
PointwiseConv(weights) = _dynamic_wrapper(:PointwiseConv,StateMixer(weights))

"""Wire channel-local FIR filters followed by an instantaneous channel mixer."""
function SeparableConv(depthwise, pointwise; kwargs...)
    return _dynamic_wrapper(:SeparableConv,Sequential(DepthwiseConv(depthwise;kwargs...),PointwiseConv(pointwise)))
end

"""Wire a causal coefficient tensor with explicitly specified tap delays in seconds."""
function TemporalConv(weights, delays; impedance=50)
    return _ct_temporal(:TemporalConv,weights,delays,impedance)
end
