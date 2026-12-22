function _noise_waveform(sample, seed, dt, duration)
    _static_positive((dt, duration))
    rng = Random.Xoshiro(seed)
    count = ceil(Int, duration / dt)
    times = range(0.0; step=dt, length=count + 1)
    return Amber.PWL(times, [sample(rng) for _ in times])
end

function _noise_block(kind, waveform, params)
    return AnalogBlock(kind, (; params..., waveform, ninputs=0, noutputs=1);
        build=(b, inputs, outputs, gnd, name) ->
            _timing_source!(b, only(outputs), gnd, waveform, name))
end

"""
    NoiseSource(; sigma, dt, duration, seed=0)

Generate a voltage waveform from seeded, independent Gaussian knots with
standard deviation `sigma`, linearly interpolated every `dt` seconds.
The design holds its last sample beyond the generated duration.
"""
function NoiseSource(; sigma, dt, duration, seed=0)
    _static_nonnegative((sigma,))
    waveform = _noise_waveform(rng -> sigma * Random.randn(rng), seed, dt, duration)
    return _noise_block(:NoiseSource, waveform, (; sigma, dt, duration, seed))
end

"""
    ShotNoise(; rate, charge, dt, duration, seed=0)

Drive the output with a shot current source. Draw Poisson arrivals at
construction, bin them at resolution `dt`, and use triangular pulses of
unit area times `charge` for each arrival. Rate is in hertz and charge in
coulombs. Connect the output to a load with a finite DC path.
"""
function ShotNoise(; rate, charge, dt, duration, seed=0)
    _static_nonnegative((rate,))
    _static_positive((dt, duration))
    isfinite(charge) || throw(ArgumentError("shot charge must be finite"))
    count = ceil(Int, duration / dt)
    knots = zeros(2count + 1)
    if rate > 0
        rng = Random.Xoshiro(seed)
        event = Random.randexp(rng) / rate
        while event < duration
            bin = floor(Int, event / dt)
            knots[2bin + 2] += 2charge / dt
            event += Random.randexp(rng) / rate
        end
    end
    waveform = Amber.PWL(range(0.0; step=dt / 2, length=length(knots)), knots)
    interfaces = (input=Port(:input; channels=0), output=Port(:output; quantity=:current))
    return AnalogBlock(:ShotNoise, (; rate, charge, dt, duration, seed, waveform, interfaces,
                                     ninputs=0, noutputs=1);
        build=(b, inputs, outputs, gnd, name) ->
            Amber.add!(b, Amber.current_source(gnd, only(outputs); dc=0, waveform); name))
end

"""
    NoiseMixer(weights)

Form a weighted sum of external noise voltages using a voltage summing stage.
"""
function NoiseMixer(weights::AbstractVector)
    summer = VoltageSum(weights)
    return AnalogBlock(:NoiseMixer, (; weights=summer.params.weights, ninputs=length(weights), noutputs=1);
        build=summer.build)
end

"""
    StochasticComparator(; threshold=0, width=0.01)

Compare signal plus externally supplied noise against a threshold. Inputs are
signal and noise. The output transitions continuously over voltage scale `width`.
"""
function StochasticComparator(; threshold=0, width=0.01)
    _static_positive((width,))
    return AnalogBlock(:StochasticComparator, (; threshold, width, ninputs=2, noutputs=1);
        build=(b, inputs, outputs, gnd, name) ->
            _plastic_drive!(b, Tuple(inputs), only(outputs), gnd,
                (v, t) -> (1 + tanh((v[1] + v[2] - threshold) / width)) / 2,
                name; voltage=true))
end

"""
    ProbabilisticBit(; temperature=1, dt, duration, seed=0, width=0.01)

Add seeded logistic voltage noise to a drive before comparison. At waveform
knots and in the hard-comparator limit, the probability of a high bit is
logistic in drive divided by temperature.
"""
function ProbabilisticBit(; temperature=1, dt, duration, seed=0, width=0.01)
    _static_positive((temperature,))
    function sample(rng)
        u = clamp(Random.rand(rng), eps(Float64), 1 - eps(Float64))
        return temperature * (log(u) - log1p(-u))
    end
    noise = _noise_waveform(sample, seed, dt, duration)
    comparator = StochasticComparator(; width)
    return AnalogBlock(:ProbabilisticBit, (; temperature, dt, duration, seed, width, ninputs=1, noutputs=1);
        build=(b, inputs, outputs, gnd, name) -> begin
            fluctuation = Amber.node!(b, Symbol(name, :_noise))
            _timing_source!(b, fluctuation, gnd, noise, Symbol(name, :_source))
            _wire!(comparator, b, [only(inputs), fluctuation], outputs, gnd, Symbol(name, :_comparison))
        end)
end

"""
    StochasticNeuron(tau; threshold=0, width=0.01, initial=0)

Filter external drive on a capacitor, then add external noise and compare
against a threshold. Inputs are drive and noise voltage.
"""
function StochasticNeuron(tau; threshold=0, width=0.01, initial=0)
    _static_positive((tau,))
    comparator = StochasticComparator(; threshold, width)
    return AnalogBlock(:StochasticNeuron, (; tau, threshold, width, initial, ninputs=2, noutputs=1);
        build=(b, inputs, outputs, gnd, name) -> begin
            state = Amber.node!(b, Symbol(name, :_state))
            _plastic_trace!(b, inputs[1], state, gnd, tau, initial, name)
            _wire!(comparator, b, [state, inputs[2]], outputs, gnd, Symbol(name, :_comparison))
        end)
end

"""
    LangevinCell(force; tau=1, initial=0)

Integrate `tau * dx/dt = force(x) + drive + noise` on a capacitor.
Apply externally band-limited noise at the second input and choose its
amplitude and bandwidth for the intended stochastic approximation.
"""
function LangevinCell(force; tau=1, initial=0)
    _static_positive((tau,))
    return AnalogBlock(:LangevinCell, (; force, tau, initial, ninputs=2, noutputs=1);
        build=(b, inputs, outputs, gnd, name) ->
            _plastic_state!(b, Tuple(inputs), only(outputs), gnd, tau, initial,
                            (v, t) -> force(v[3]) + v[1] + v[2], name))
end

"""
    BoltzmannNetwork(couplings; tau=1, temperature=1, initial=zeros(size(couplings, 1)))

Wire symmetric feedback between stochastic relaxation cells. The first
`n` ports are biases and the next `n` are independent external noise
voltages. Outputs are continuous state voltages. This finite-bandwidth
analog relaxation model approximates stochastic network dynamics.
"""
function BoltzmannNetwork(couplings::AbstractMatrix; tau=1, temperature=1,
                          initial=zeros(size(couplings, 1)))
    n = size(couplings, 1)
    n > 0 && size(couplings, 2) == n && _symmetric_noise_couplings(couplings) ||
        throw(ArgumentError("expected finite symmetric couplings"))
    length(initial) == n || throw(DimensionMismatch("initial state count differs"))
    _static_positive((tau, temperature))
    couplings, initial = copy(couplings), collect(initial)
    return AnalogBlock(:BoltzmannNetwork, (; couplings, tau, temperature, initial, ninputs=2n, noutputs=n);
        build=(b, inputs, outputs, gnd, name) -> begin
            for i in 1:n
                drive = Amber.node!(b, Symbol(name, :_field, i))
                summer = VoltageSum([couplings[i, :]..., 1, 1])
                _wire!(summer, b, [outputs..., inputs[i], inputs[n + i]], [drive], gnd,
                       Symbol(name, :_field, i))
                _plastic_state!(b, (drive,), outputs[i], gnd, tau, initial[i],
                    (v, t) -> tanh(v[1] / temperature) - v[2], Symbol(name, :_spin, i))
            end
        end)
end

_symmetric_noise_couplings(couplings) = all(isfinite, couplings) && couplings == transpose(couplings)

"""
    AnnealingControl(times, temperatures)

Output a piecewise-linear temperature command in volts, with one volt per
unit of model temperature. Supply time knots in seconds.
"""
function AnnealingControl(times, temperatures)
    _static_nonnegative(temperatures)
    waveform = Amber.PWL(times, temperatures)
    return _noise_block(:AnnealingControl, waveform, (;))
end
