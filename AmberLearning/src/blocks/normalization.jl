"""
    AutomaticGainControl(; target, attack, release, epsilon=1e-6)

Use a capacitor to track the input envelope, with separate charge and discharge
time constants in seconds. A behavioral gain stage references the envelope floor
`epsilon` in volts.
"""
function AutomaticGainControl(; target, attack, release, epsilon=1e-6)
    _static_nonnegative((target,))
    _static_positive((attack, release, epsilon))
    return AnalogBlock(:AutomaticGainControl, (; target, attack, release, epsilon, ninputs=1, noutputs=1);
        build=(b, inputs, outputs, gnd, name) -> begin
            _static_arity(inputs, outputs, 1, 1)
            input = only(inputs)
            env = Amber.node!(b, Symbol(name, :_envelope))
            Amber.add!(b, Amber.capacitor(env, gnd; value=1.0); name=Symbol(name, :_C))
            leak = inv(release)
            _static_branch!(b, env, gnd, leak, Symbol(name, :_leak))
            tau(v) = abs(v[1]) > v[2] ? attack : release
            controls = ((input, gnd), (env, gnd))
            Amber.add!(b, Amber.behavioral_current_source(controls, gnd, env;
                current=(v,t) -> (abs(v[1])-v[2])/tau(v) + leak*v[2],
                gradient=(v,t) -> (sign(v[1])/tau(v), leak-inv(tau(v)), 0.0, 0.0));
                name=Symbol(name, :_detector))
            floor(v) = max(v[2], epsilon)
            Amber.add!(b, Amber.behavioral_voltage_source(controls, only(outputs), gnd;
                voltage=(v,t) -> target*v[1]/floor(v),
                gradient=(v,t) -> (target/floor(v),
                    v[2]>epsilon ? -target*v[1]/v[2]^2 : 0.0, 0.0, 0.0)); name)
        end)
end

"""
    DivisiveNormalization(channels; epsilon=1e-8)

Rectify the input voltages and divide each by their sum plus a positive offset.
"""
function DivisiveNormalization(channels::Integer; epsilon=1e-8)
    _static_positive((channels, epsilon))
    return AnalogBlock(:DivisiveNormalization, (; channels, epsilon, ninputs=channels, noutputs=channels);
        build=(b, inputs, outputs, gnd, name) -> begin
            _static_arity(inputs, outputs, channels, channels)
            positive = _nodes(b, Symbol(name, :_positive), channels)
            for i in eachindex(inputs)
                Rectifier().build(b, [inputs[i]], [positive[i]], gnd, Symbol(name, :_rect, i))
            end
            _normalize_branches!(b, positive, outputs, gnd, name, 1.0, epsilon; current=false)
        end)
end

"""
    SoftmaxCurrent(channels; total_current, thermal_voltage)

Distribute a fixed current among branches using exponentials referenced to the
largest input voltage. Connect the outputs to loads or current sensing stages.
"""
function SoftmaxCurrent(channels::Integer; total_current, thermal_voltage)
    _static_positive((channels, thermal_voltage))
    _static_nonnegative((total_current,))
    return _competition(:SoftmaxCurrent, channels, (; channels, total_current, thermal_voltage),
        total_current, x -> exp(min(x, 0)/thermal_voltage),
        x -> x <= 0 ? exp(x/thermal_voltage)/thermal_voltage : 0.0)
end

"""
    WinnerTakeAll(channels; bias_current)

Allocate the bias current equally among channels tied for maximum input.
The ideal comparators switch at zero differential voltage.
"""
function WinnerTakeAll(channels::Integer; bias_current)
    _static_positive((channels,))
    _static_nonnegative((bias_current,))
    return _competition(:WinnerTakeAll, channels, (; channels, bias_current), bias_current,
        x -> Float64(x >= 0), zero)
end

function _competition(kind, channels, params, budget, weight, derivative)
    return AnalogBlock(kind, (; params..., ninputs=channels, noutputs=channels); build=(b, inputs, outputs, gnd, name) -> begin
        _static_arity(inputs, outputs, channels, channels)
        peak = Amber.node!(b, Symbol(name, :_peak))
        _physical_max!(b, inputs, peak, gnd, Symbol(name, :_max))
        branches = _nodes(b, Symbol(name, :_branch), channels)
        for i in eachindex(inputs)
            Amber.add!(b, Amber.behavioral_voltage_source(((inputs[i], peak),), branches[i], gnd;
                voltage=(v,t) -> weight(v[1]),
                gradient=(v,t) -> (derivative(v[1]), 0.0, 0.0, 0.0));
                name=Symbol(name, :_weight, i))
        end
        _normalize_branches!(b, branches, outputs, gnd, name, budget, 0.0; current=true)
    end)
end

function _normalize_branches!(b, branches, outputs, gnd, name, scale, offset; current)
    total = Amber.node!(b, Symbol(name, :_total))
    VoltageSum(ones(length(branches))).build(b, branches, [total], gnd, Symbol(name, :_sum))
    floor = current ? 1.0 : offset
    denominator(v) = max(v[2]+offset, floor)
    for i in eachindex(branches)
        control = ((branches[i], gnd), (total, gnd))
        value = (v,t) -> scale*v[1]/denominator(v)
        gradient = (v,t) -> (scale/denominator(v),
            v[2]+offset>=floor ? -scale*v[1]/denominator(v)^2 : 0.0, 0.0, 0.0)
        source = current ?
            Amber.behavioral_current_source(control, gnd, outputs[i]; current=value, gradient) :
            Amber.behavioral_voltage_source(control, outputs[i], gnd; voltage=value, gradient)
        Amber.add!(b, source; name=Symbol(name, :_output, i))
    end
end

function _physical_max!(b, inputs, out, gnd, name)
    previous = first(inputs)
    if length(inputs) == 1
        Buffer().build(b, [previous], [out], gnd, name)
        return
    end
    for i in 2:length(inputs)
        node = i == length(inputs) ? out : Amber.node!(b, Symbol(name, :_node, i))
        control = ((previous, gnd), (inputs[i], gnd))
        Amber.add!(b, Amber.behavioral_voltage_source(control, node, gnd;
            voltage=(v,t) -> max(v[1],v[2]),
            gradient=(v,t) -> v[1]>=v[2] ? (1.0, 0.0, 0.0, 0.0) : (0.0, 1.0, 0.0, 0.0));
            name=Symbol(name, :_, i))
        previous = node
    end
end

"""
    LateralInhibition(couplings)

Subtract the weighted neighboring voltages from each driven input and rectify
the resulting voltage.
"""
function LateralInhibition(couplings::AbstractMatrix)
    couplings = copy(couplings)
    n = size(couplings, 1)
    n == size(couplings, 2) && n > 0 ||
        throw(DimensionMismatch("inhibition requires a nonempty square matrix"))
    _static_nonnegative(couplings)
    return AnalogBlock(:LateralInhibition, (; couplings, ninputs=n, noutputs=n); build=(b, inputs, outputs, gnd, name) -> begin
        _static_arity(inputs, outputs, n, n)
        residual = _nodes(b, Symbol(name, :_residual), n)
        for i in 1:n
            weights = -float.(couplings[i,:])
            weights[i] += 1
            VoltageSum(weights).build(b, inputs, [residual[i]], gnd, Symbol(name, :_sum, i))
            Rectifier().build(b, [residual[i]], [outputs[i]], gnd, Symbol(name, :_rect, i))
        end
    end)
end
