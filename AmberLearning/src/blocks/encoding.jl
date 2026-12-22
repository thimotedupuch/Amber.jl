"""
    TimeEncoding(frequencies; amplitude=1)

Provide fixed-frequency cosine and sine reference voltages at simulator time.
Outputs are interleaved cosine and sine for each frequency in hertz.
"""
function TimeEncoding(frequencies; amplitude=1)
    f = _dynamic_constants(frequencies isa Number ? [frequencies] : frequencies,"frequencies")
    isfinite(amplitude) || throw(ArgumentError("amplitude must be finite"))
    n = 2 * length(f)
    function build(b,inputs,outputs,g,name)
        _dynamic_ports(inputs,outputs,0,n)
        for (i,hz) in enumerate(f)
            cosine(t) = amplitude*cos(2π*hz*t)
            sine(t) = amplitude*sin(2π*hz*t)
            Amber.add!(b,Amber.voltage_source(outputs[2i-1],g;dc=amplitude,waveform=cosine);
                name=Symbol(name,:_cos_,i))
            Amber.add!(b,Amber.voltage_source(outputs[2i],g;waveform=sine);
                name=Symbol(name,:_sin_,i))
        end
    end
    return AnalogBlock(:TimeEncoding,(; frequencies=f,amplitude,ninputs=0,noutputs=n);build)
end

"""
    SinusoidalEncoding(frequencies; amplitude=1)

Convert the input voltage to interleaved cosine and sine pairs, interpreting
each frequency as cycles per input volt.
"""
function SinusoidalEncoding(frequencies; amplitude=1)
    f = _dynamic_constants(frequencies isa Number ? [frequencies] : frequencies,"frequencies")
    isfinite(amplitude) || throw(ArgumentError("amplitude must be finite"))
    n = 2 * length(f)
    function build(b,inputs,outputs,g,name)
        _dynamic_ports(inputs,outputs,1,n)
        for (i,hz) in enumerate(f)
            ω = 2π*hz
            _ct_voltage!(b,inputs,outputs[2i-1],g,Symbol(name,:_cos_,i),
                x->amplitude*cos(ω*x),x->(-amplitude*ω*sin(ω*x),))
            _ct_voltage!(b,inputs,outputs[2i],g,Symbol(name,:_sin_,i),
                x->amplitude*sin(ω*x),x->(amplitude*ω*cos(ω*x),))
        end
    end
    return AnalogBlock(:SinusoidalEncoding,(; frequencies=f,amplitude,ninputs=1,noutputs=n);build)
end

"""Encode a voltage in radians as a cosine and sine pair of voltage outputs."""
PhaseEncoding(; amplitude=1) =
    _dynamic_wrapper(:PhaseEncoding,SinusoidalEncoding(inv(2π);amplitude))

"""Expose the input voltage at a bank of buffered transmission-line delays."""
DelayEncoding(delays; impedance=50) = _delay_bank(:DelayEncoding,delays,impedance)

function _ct_rotate(kind, scales)
    scale = collect(scales)
    !isempty(scale) && all(isfinite,scale) || throw(ArgumentError("invalid rotation scales"))
    n = length(scale)
    function build(b,inputs,outputs,g,name)
        _dynamic_ports(inputs,outputs,2n+1,2n)
        for i in 1:n
            nodes = (inputs[2i-1],inputs[2i],inputs[end])
            k = scale[i]
            first(x,y,t) = x*cos(k*t)-y*sin(k*t)
            second(x,y,t) = x*sin(k*t)+y*cos(k*t)
            dfirst(x,y,t) = (cos(k*t),-sin(k*t),-k*second(x,y,t))
            dsecond(x,y,t) = (sin(k*t),cos(k*t),k*first(x,y,t))
            _ct_voltage!(b,nodes,outputs[2i-1],g,Symbol(name,:_cos_,i),first,dfirst)
            _ct_voltage!(b,nodes,outputs[2i],g,Symbol(name,:_sin_,i),second,dsecond)
        end
    end
    return AnalogBlock(kind,(; scales=scale,ninputs=2n+1,noutputs=2n);build)
end

"""Rotate two voltage inputs by the third input, interpreted as radians."""
QuadratureRotation(; gain=1) = _ct_rotate(:QuadratureRotation,[gain])

"""
    RotaryEmbedding(scales)

Rotate consecutive pairs of voltage inputs, with an angle for each pair
equal to its scale times the last input voltage.
"""
RotaryEmbedding(scales) = _ct_rotate(:RotaryEmbedding,scales)
