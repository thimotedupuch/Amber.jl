function _ct_filterbank(kind, filters)
    filters = collect(filters)
    !isempty(filters) && all(f->f isa AnalogBlock && _inwidth(f)==1, filters) ||
        throw(ArgumentError("provide electrical filters with one input each"))
    n = sum(_outwidth,filters)
    function build(b, inputs, outputs, g, name)
        _dynamic_ports(inputs,outputs,1,n)
        first = 1
        for (i,filter) in enumerate(filters)
            last = first + _outwidth(filter) - 1
            _wire!(filter,b,inputs,outputs[first:last],g,Symbol(name,:_filter_,i))
            first = last+1
        end
    end
    return AnalogBlock(kind,(; filters,ninputs=1,noutputs=n);build)
end

"""Fan a voltage input out to parallel filters, exposing their outputs in filter order."""
FilterBank(filters) = _ct_filterbank(:FilterBank,filters)

"""
    Biquad(numerator, denominator)

Wire a continuous biquadratic section. The vectors `(b0,b1,b2)` and
`(a0,a1,a2)` are in ascending powers of the Laplace variable.
"""
function Biquad(numerator,denominator)
    b0,b1,b2 = numerator
    a0,a1,a2 = denominator
    all(isfinite,(a0,a1,a2,b0,b1,b2)) && a2 != 0 ||
        throw(ArgumentError("invalid biquad coefficients"))
    a0,a1,b0,b1,b2 = (a0,a1,b0,b1,b2)./a2
    return _state_space(:Biquad,[1,1],[0 1;-a0 -a1],reshape([0,1],2,1),
        [b0-a0*b2 b1-a1*b2],reshape([b2],1,1))
end

"""Generate two self-sustained oscillator state voltages in cosine and sine quadrature."""
function QuadratureOscillator(; frequency,amplitude=1)
    frequency = _dynamic_positive(frequency,"frequency")
    amplitude = _dynamic_positive(amplitude,"amplitude")
    function build(b,inputs,outputs,g,name)
        _dynamic_ports(inputs,outputs,0,2)
        return _wire_oscillator!(b,outputs...,g,name,frequency,amplitude)
    end
    return AnalogBlock(:QuadratureOscillator,(; frequency,amplitude,ninputs=0,noutputs=2);build)
end

"""Produce `I*LO_I - Q*LO_Q` using the four input voltages in that order."""
function IQMixer(; gain=1)
    isfinite(gain) || throw(ArgumentError("gain must be finite"))
    function build(b,inputs,outputs,g,name)
        _dynamic_ports(inputs,outputs,4,1)
        _ct_voltage!(b,inputs,only(outputs),g,name,
            (i,q,c,s)->gain*(i*c-q*s),(i,q,c,s)->(gain*c,-gain*s,gain*i,-gain*q))
    end
    return AnalogBlock(:IQMixer,(; gain,ninputs=4,noutputs=1);build)
end

function _ct_demod(kind, frequency, time_constant, gain, reference_phase)
    ω = 2π*_dynamic_positive(frequency,"frequency")
    τ = _dynamic_positive(time_constant,"time constant")
    all(isfinite,(gain,reference_phase)) || throw(ArgumentError("invalid demodulation parameters"))
    function build(b,inputs,outputs,g,name)
        _dynamic_ports(inputs,outputs,1,2)
        for i in 1:2
            reference = _ct_node(b,name,:reference_,i)
            waveform(t) = i == 1 ? cos(ω*t+reference_phase) : sin(ω*t+reference_phase)
            Amber.add!(b,Amber.voltage_source(reference,g;dc=waveform(0),waveform);
                name=Symbol(name,:_reference_,i))
            _ct_state!(b,outputs[i],g,Symbol(name,:_lowpass_,i),τ,0)
            _ct_current!(b,(only(inputs),reference),outputs[i],g,Symbol(name,:_mixer_,i),
                (x,y)->gain*x*y,(x,y)->(gain*y,gain*x))
        end
    end
    return AnalogBlock(kind,(; frequency,time_constant=τ,gain,reference_phase,ninputs=1,noutputs=2);build)
end

"""Mix one voltage against an internal quadrature reference and low-pass both products."""
IQDemodulator(frequency; time_constant=1/frequency,gain=2) =
    _ct_demod(:IQDemodulator,frequency,time_constant,gain,0)

"""Measure a phase-sensitive voltage with two low-pass outputs in quadrature."""
LockInAmplifier(frequency; time_constant=1/frequency,gain=2,phase=0) =
    _ct_demod(:LockInAmplifier,frequency,time_constant,gain,phase)

"""Wire a smoothed absolute-value rectifier followed by an RC envelope filter."""
function EnvelopeDetector(; time_constant=1,smoothing=1e-6)
    τ = _dynamic_positive(time_constant,"time constant")
    smoothing = _dynamic_positive(smoothing,"smoothing voltage")
    function build(b,inputs,outputs,g,name)
        _dynamic_ports(inputs,outputs,1,1)
        _ct_state!(b,only(outputs),g,Symbol(name,:_average),τ,0)
        _ct_current!(b,(only(inputs),),only(outputs),g,Symbol(name,:_rectifier),
            x->hypot(x,smoothing)-smoothing,x->(x/hypot(x,smoothing),))
    end
    return AnalogBlock(:EnvelopeDetector,(; time_constant=τ,smoothing,ninputs=1,noutputs=1);build)
end

"""Wire the continuous all-pass transfer function `(1-s*τ)/(1+s*τ)`."""
function AllPassFilter(time_constant)
    τ = _dynamic_positive(time_constant,"time constant")
    return _state_space(:AllPassFilter,[τ],reshape([-1],1,1),reshape([1],1,1),
        reshape([2],1,1),reshape([-1],1,1))
end

"""
    PhaseShifter(frequency; phase=-π/2)

Wire a first-order all-pass section with the requested phase lag at the
specified frequency. Phase must be in `(-π,0)` radians.
"""
function PhaseShifter(frequency;phase=-π/2)
    ω = 2π*_dynamic_positive(frequency,"frequency")
    -π < phase < 0 || throw(ArgumentError("phase must be in (-π,0)"))
    return _dynamic_wrapper(:PhaseShifter,AllPassFilter(tan(-phase/2)/ω);params=(;frequency,phase))
end

function _ct_bandpass(frequency, quality)
    ω = 2π*_dynamic_positive(frequency,"frequency")
    a = ω/_dynamic_positive(quality,"quality factor")
    return Biquad((0,a,0),(ω^2,a,1))
end

"""Wire second-order band-pass filters at the specified center frequencies."""
BandPassBank(frequencies; quality=1) =
    _ct_filterbank(:BandPassBank,[_ct_bandpass(f,quality) for f in frequencies])

"""Wire a filter bank followed by a voltage-weighted projection of the bands."""
function SpectralProjection(filters,weights)
    bank = filters isa AnalogBlock ? filters : FilterBank(filters)
    return _dynamic_wrapper(:SpectralProjection,Sequential(bank,StateMixer(weights)))
end

"""Wire a linear spectral-bin mixing matrix without frequency translation."""
SpectralMixer(weights) = _dynamic_wrapper(:SpectralMixer,StateMixer(weights))

"""
    WaveletBank(frequency, scales; quality=1)

Approximate scale-local wavelet responses with zero-DC damped band-pass
sections. The center frequency of each section is `frequency/scale`.
"""
function WaveletBank(frequency,scales;quality=1)
    scales = _dynamic_constants(scales,"scales")
    return _ct_filterbank(:WaveletBank,[_ct_bandpass(frequency/s,quality) for s in scales])
end
