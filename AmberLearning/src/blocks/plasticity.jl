function _plastic_drive!(b, inputs, output, ground, law, name; voltage=false)
    controls = Tuple((input, ground) for input in inputs)
    function gradient(v, t)
        return ntuple(4) do i
            i > length(controls) && return zero(v[i])
            h = cbrt(eps(float(one(v[i])))) * max(abs(v[i]), one(v[i]))
            plus = Base.setindex(v, v[i] + h, i)
            minus = Base.setindex(v, v[i] - h, i)
            (law(plus, t) - law(minus, t)) / (2h)
        end
    end
    source = voltage ? Amber.behavioral_voltage_source(controls, output, ground; voltage=law, gradient) :
             Amber.behavioral_current_source(controls, ground, output; current=law, gradient)
    Amber.add!(b, source; name)
end

function _plastic_state!(b, inputs, state, ground, tau, initial, law, name)
    Amber.add!(b, Amber.capacitor(state, ground; value=tau, initial_voltage=initial);
        name=Symbol(name, :_C))
    _static_branch!(b, state, ground, 1e-12, Symbol(name, :_leak))
    _plastic_drive!(b, (inputs..., state), state, ground, law, Symbol(name, :_rate))
end

function _plastic_trace!(b, input, state, ground, tau, initial, name)
    _plastic_state!(b, (input,), state, ground, tau, initial, (v, t) -> v[1] - v[2], name)
end

function _plastic_weighted!(b, input, state, output, ground, gain, name)
    Amber.add!(b, Amber.analog_multiplier(input, ground, state, ground, output, ground; gain); name)
end

"""
    DynamicSynapse(tau; gain=1, initial=0)

Low-pass filter the input using a capacitor with time constant `tau`.
The output is the state voltage scaled by `gain`.
"""
function DynamicSynapse(tau; gain=1, initial=0)
    _static_positive((tau,))
    return AnalogBlock(:DynamicSynapse, (; tau, gain, initial, ninputs=1, noutputs=1);
        build=(b, inputs, outputs, gnd, name) -> begin
            state = Amber.node!(b, Symbol(name, :_state))
            _plastic_trace!(b, only(inputs), state, gnd, tau, initial, name)
            _static_vcvs!(b, state, gnd, only(outputs), gnd, gain, Symbol(name, :_output))
        end)
end

"""
    PlasticSynapse(law; tau=1, initial=0)

Integrate a local update law `law(pre, post, weight, time)` on a
capacitor, with `tau * dweight/dt = law(...)`. Inputs are pre- and
postsynaptic voltages. Outputs are the weighted presynaptic signal and
a buffered weight monitor. The storage node has a 1 pS shunt for DC
referencing. Set a restoring law to control the long-time weight.
"""
function PlasticSynapse(law; tau=1, initial=0)
    _static_positive((tau,))
    return AnalogBlock(:PlasticSynapse, (; law, tau, initial, ninputs=2, noutputs=2);
        build=(b, inputs, outputs, gnd, name) -> begin
            state = Amber.node!(b, Symbol(name, :_weight))
            _plastic_state!(b, Tuple(inputs), state, gnd, tau, initial,
                (v, t) -> law(v[1], v[2], v[3], t), name)
            _plastic_weighted!(b, inputs[1], state, outputs[1], gnd, 1, Symbol(name, :_signal))
            _static_vcvs!(b, state, gnd, outputs[2], gnd, 1, Symbol(name, :_monitor))
        end)
end

"""
    HebbianSynapse(; rate=1, decay=1, tau=1, initial=0)

Drive the weight with the product of pre- and postsynaptic voltages and
linear weight decay.
"""
function HebbianSynapse(; rate=1, decay=1, tau=1, initial=0)
    _static_nonnegative((rate, decay))
    cell = PlasticSynapse((pre, post, weight, t) -> rate * pre * post - decay * weight; tau, initial)
    return AnalogBlock(:HebbianSynapse, (; cell.params..., rate, decay); build=cell.build)
end

"""
    OjaSynapse(; rate=1, decay=0, tau=1, initial=0)

Implement continuous Oja normalization with update
`rate * post * (pre - post * weight) - decay * weight`.
"""
function OjaSynapse(; rate=1, decay=0, tau=1, initial=0)
    _static_nonnegative((rate, decay))
    cell = PlasticSynapse((pre, post, weight, t) -> rate * post * (pre - post * weight) - decay * weight;
        tau, initial)
    return AnalogBlock(:OjaSynapse, (; cell.params..., rate, decay); build=cell.build)
end

"""
    STDP(; pre_tau=0.02, post_tau=0.02, potentiation=1, depression=1, decay=1, tau=1, initial=0)

Use exponentially filtered pre/post voltages as spike traces. The weight
integrator receives `potentiation * pre_trace * post - depression * post_trace * pre`
with linear decay. Spike inputs are finite-width voltage pulses. Outputs
are the weighted signal and weight monitor.
"""
function STDP(; pre_tau=0.02, post_tau=0.02, potentiation=1, depression=1, decay=1, tau=1, initial=0)
    _static_positive((pre_tau, post_tau, tau))
    _static_nonnegative((potentiation, depression, decay))
    return AnalogBlock(:STDP, (; pre_tau, post_tau, potentiation, depression, decay, tau, initial,
                                ninputs=2, noutputs=2);
        build=(b, inputs, outputs, gnd, name) -> begin
            traces = [Amber.node!(b, Symbol(name, :_trace, i)) for i in 1:2]
            for (i, time_constant) in enumerate((pre_tau, post_tau))
                _plastic_trace!(b, inputs[i], traces[i], gnd, time_constant, 0, Symbol(name, :_trace, i))
            end
            positive = Amber.node!(b, Symbol(name, :_positive))
            negative = Amber.node!(b, Symbol(name, :_negative))
            _plastic_weighted!(b, traces[1], inputs[2], positive, gnd, potentiation, Symbol(name, :_up))
            _plastic_weighted!(b, traces[2], inputs[1], negative, gnd, depression, Symbol(name, :_down))
            state = Amber.node!(b, Symbol(name, :_weight))
            _plastic_state!(b, (positive, negative), state, gnd, tau, initial,
                (v, t) -> v[1] - v[2] - decay * v[3], name)
            _plastic_weighted!(b, inputs[1], state, outputs[1], gnd, 1, Symbol(name, :_signal))
            _static_vcvs!(b, state, gnd, outputs[2], gnd, 1, Symbol(name, :_monitor))
        end)
end

"""
    EligibilityTrace(tau; gain=1, initial=0)

Integrate a leaky correlation trace from two local voltage inputs.
"""
function EligibilityTrace(tau; gain=1, initial=0)
    _static_positive((tau,))
    return AnalogBlock(:EligibilityTrace, (; tau, gain, initial, ninputs=2, noutputs=1);
        build=(b, inputs, outputs, gnd, name) ->
            _plastic_state!(b, Tuple(inputs), only(outputs), gnd, tau, initial,
                (v, t) -> gain * v[1] * v[2] - v[3], name))
end

function _short_term(kind, tau, rate, baseline, facilitate)
    _static_positive((tau,))
    _static_nonnegative((rate,))
    0 <= baseline <= 1 || throw(ArgumentError("baseline must lie in [0, 1]"))
    return AnalogBlock(kind, (; tau, rate, baseline, ninputs=1, noutputs=1);
        build=(b, inputs, outputs, gnd, name) -> begin
            state = Amber.node!(b, Symbol(name, :_state))
            law(v, t) = baseline - v[2] +
                rate * max(0, v[1]) * (facilitate ? 1 - v[2] : -v[2])
            _plastic_state!(b, Tuple(inputs), state, gnd, tau, baseline, law, name)
            _plastic_weighted!(b, only(inputs), state, only(outputs), gnd, 1, Symbol(name, :_output))
        end)
end

"""
    ShortTermDepression(tau; rate=1)

Model a resource fraction depleted by positive presynaptic activity and
restored toward one with time constant `tau`.
"""
ShortTermDepression(tau; rate=1) = _short_term(:ShortTermDepression, tau, rate, 1, false)

"""
    ShortTermFacilitation(tau; rate=1, baseline=0.1)

Increase utilization toward one under positive presynaptic activity and let
it relax toward `baseline` between pulses.
"""
ShortTermFacilitation(tau; rate=1, baseline=0.1) =
    _short_term(:ShortTermFacilitation, tau, rate, baseline, true)

"""
    MemristiveSynapse(low, high; tau=1, programming_voltage=1, initial=0)

Place a state-dependent conductance between the first input and output.
The second input programs the state. The state relaxes toward a programmed
fraction in [0, 1] and interpolates conductance between `low` and `high` in siemens.
Connect the receiving node to a finite DC load.
"""
function MemristiveSynapse(low, high; tau=1, programming_voltage=1, initial=0)
    _static_nonnegative((low, high))
    _static_ordered(low, high)
    _static_positive((tau, programming_voltage))
    0 <= initial <= 1 || throw(ArgumentError("initial state must lie in [0, 1]"))
    interfaces = (input=Port(:input; channels=2), output=Port(:output; quantity=:current))
    return AnalogBlock(:MemristiveSynapse, (; low, high, tau, programming_voltage, initial, interfaces,
                                           ninputs=2, noutputs=1);
        build=(b, inputs, outputs, gnd, name) -> begin
            state = Amber.node!(b, Symbol(name, :_state))
            _plastic_state!(b, (inputs[2],), state, gnd, tau, initial,
                (v, t) -> clamp(v[1] / programming_voltage, 0, 1) - v[2], name)
            response(v) = low + (high - low) * clamp(v, 0, 1)
            slope(v) = 0 < v < 1 ? high - low : zero(v)
            _static_gate!(b, inputs[1], only(outputs), state, gnd, response, slope, Symbol(name, :_branch))
        end)
end

"""
    HomeostaticPlasticity(; target, rate=1, decay=1, tau=1, initial=1)

Adjust gain upward when postsynaptic voltage is below target. Linear decay
pulls the gain toward `initial`. Ports match `PlasticSynapse`.
"""
function HomeostaticPlasticity(; target, rate=1, decay=1, tau=1, initial=1)
    _static_nonnegative((rate, decay))
    cell = PlasticSynapse((pre, post, weight, t) -> rate * (target - post) + decay * (initial - weight);
        tau, initial)
    return AnalogBlock(:HomeostaticPlasticity, (; cell.params..., target, rate, decay); build=cell.build)
end
