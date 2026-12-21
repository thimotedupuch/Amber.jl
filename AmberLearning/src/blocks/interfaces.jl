"""
    Buffer(; input_impedance, output_impedance)

Isolate successive stages with specified input and output impedances.
"""
function Buffer(; input_impedance=Inf, output_impedance=0)
    input_impedance > 0 && isfinite(output_impedance) && output_impedance >= 0 ||
        throw(ArgumentError("invalid buffer impedance"))
    return AnalogBlock(:Buffer, (; input_impedance, output_impedance), identity;
        build=(b, inputs, outputs, gnd, name) -> begin
            _static_arity(inputs, outputs, 1, 1)
            input, out = only(inputs), only(outputs)
            _static_branch!(b, input, gnd, inv(input_impedance), Symbol(name, :_in))
            drive = iszero(output_impedance) ? out : Amber.node!(b, Symbol(name, :_drive))
            _static_vcvs!(b, input, gnd, drive, gnd, 1, name)
            iszero(output_impedance) || Amber.add!(b, Amber.resistor(drive, out; value=output_impedance);
                name=Symbol(name, :_out))
        end)
end

"""
    Amplifier(gain; bandwidth)

Scale a voltage over a specified bandwidth in hertz.
"""
function Amplifier(gain; bandwidth=Inf)
    gain = float(gain)
    bandwidth > 0 || throw(ArgumentError("bandwidth must be positive"))
    return AnalogBlock(:Amplifier, (; gain, bandwidth),
        (x; frequency=0) -> iszero(frequency) || isinf(bandwidth) ? gain .* x :
            gain .* x ./ (1 + im * frequency / bandwidth);
        build=(b, inputs, outputs, gnd, name) -> begin
            _static_arity(inputs, outputs, 1, 1)
            out = only(outputs)
            drive = isinf(bandwidth) ? out : Amber.node!(b, Symbol(name, :_drive))
            _static_vcvs!(b, only(inputs), gnd, drive, gnd, gain, name)
            if isfinite(bandwidth)
                Amber.add!(b, Amber.resistor(drive, out; value=1); name=Symbol(name, :_R))
                Amber.add!(b, Amber.capacitor(out, gnd; value=inv(2π*bandwidth));
                    name=Symbol(name, :_C))
            end
        end)
end

"""
    Transimpedance(resistance)

Convert input current to output voltage with gain in ohms.
"""
function Transimpedance(resistance)
    _static_positive((resistance,))
    return _static_current_control(:Transimpedance, (; resistance), resistance; voltage=true)
end

"""
    Transconductance(gm)

Convert a differential voltage into a branch current with gain in siemens.
"""
function Transconductance(gm)
    return AnalogBlock(:Transconductance, (; gm), (p, n=0) -> gm .* (p .- n);
        build=(b, inputs, outputs, gnd, name) -> begin
            length(inputs) in (1, 2) && length(outputs) == 1 ||
                throw(DimensionMismatch("expected one or two controls and one output"))
            reference = length(inputs) == 2 ? inputs[2] : gnd
            Amber.add!(b, Amber.transconductance(inputs[1], reference, gnd, only(outputs); gm); name)
        end)
end

"""
    CurrentMirror(; ratio)

Copy a reference current into an output branch at the specified ratio.
"""
function CurrentMirror(; ratio=1)
    _static_nonnegative((ratio,))
    return _static_current_control(:CurrentMirror, (; ratio), ratio)
end

"""
    VoltageFollower(; rails)

Track input voltage at unity gain within the available output swing.
"""
function VoltageFollower(; rails=(-Inf, Inf))
    low, high = rails
    _static_ordered(low, high)
    return _static_unary(:VoltageFollower, (; rails), x -> clamp(x, low, high),
        x -> low < x < high ? one(x) : zero(x))
end

"""
    LevelShifter(offset)

Translate the DC level of a voltage signal.
"""
LevelShifter(offset) = _static_unary(:LevelShifter, (; offset), x -> x + offset, one)

"""
    DifferentialEncoder(; common_mode)

Represent a single-ended voltage as a balanced pair around a common mode.
"""
function DifferentialEncoder(; common_mode=0)
    return AnalogBlock(:DifferentialEncoder, (; common_mode),
        x -> (common_mode .+ x ./ 2, common_mode .- x ./ 2);
        build=(b, inputs, outputs, gnd, name) -> begin
            _static_arity(inputs, outputs, 1, 2)
            cm = Amber.node!(b, Symbol(name, :_cm))
            Amber.add!(b, Amber.voltage_source(cm, gnd; dc=common_mode); name=Symbol(name, :_bias))
            for (i, out) in enumerate(outputs)
                _static_vcvs!(b, only(inputs), gnd, out, cm, i == 1 ? 0.5 : -0.5,
                    Symbol(name, :_, i))
            end
        end)
end

"""
    DifferentialDecoder(; gain)

Recover a single-ended signal from the voltage difference of a pair.
"""
function DifferentialDecoder(; gain=1)
    return AnalogBlock(:DifferentialDecoder, (; gain), (p, n) -> gain .* (p .- n);
        build=(b, inputs, outputs, gnd, name) -> begin
            _static_arity(inputs, outputs, 2, 1)
            _static_vcvs!(b, inputs[1], inputs[2], only(outputs), gnd, gain, name)
        end)
end

"""
    CurrentSum(channels)

Join current branches at a summing node with explicit current orientation.
"""
function CurrentSum(channels::Integer)
    _static_positive((channels,))
    return AnalogBlock(:CurrentSum, (; channels), x -> begin
        size(x, 1) == channels || throw(DimensionMismatch("current channel count differs"))
        x isa AbstractVector ? sum(x) : sum(x; dims=1)
    end; build=(b, inputs, outputs, gnd, name) -> begin
        _static_arity(inputs, outputs, channels, 1)
        for (i, pin) in enumerate(inputs)
            Amber.add!(b, Amber.voltage_source(pin, only(outputs); dc=0);
                name=Symbol(name, :_, i))
        end
    end)
end

"""
    VoltageSum(weights)

Combine voltages through a weighted summing stage.
"""
function VoltageSum(weights::AbstractVector)
    weights = copy(weights)
    isempty(weights) && throw(ArgumentError("expected at least one summing weight"))
    return AnalogBlock(:VoltageSum, (; weights), x -> transpose(weights) * x;
        build=(b, inputs, outputs, gnd, name) -> begin
            _static_arity(inputs, outputs, length(weights), 1)
            reference = gnd
            for (i, (pin, gain)) in enumerate(zip(inputs, weights))
                out = i == length(weights) ? only(outputs) : Amber.node!(b, Symbol(name, :_sum, i))
                _static_vcvs!(b, pin, gnd, out, reference, gain, Symbol(name, :_, i))
                reference = out
            end
        end)
end

"""
    Splitter(outputs; buffered)

Distribute one signal to multiple loads with optional isolation.
"""
function Splitter(outputs::Integer; buffered=true)
    _static_positive((outputs,))
    return AnalogBlock(:Splitter, (; outputs, buffered), x -> ntuple(_ -> x, outputs);
        build=(b, inputs, sinks, gnd, name) -> begin
            _static_arity(inputs, sinks, 1, outputs)
            for (i, out) in enumerate(sinks)
                if buffered
                    _static_vcvs!(b, only(inputs), gnd, out, gnd, 1, Symbol(name, :_, i))
                else
                    Amber.add!(b, Amber.voltage_source(out, only(inputs); dc=0);
                        name=Symbol(name, :_, i))
                end
            end
        end)
end

"""
    Clamp(low, high)

Limit excursions outside the specified voltage range.
"""
function Clamp(low, high)
    _static_ordered(low, high)
    return _static_unary(:Clamp, (; low, high), x -> clamp(x, low, high),
        x -> low < x < high ? one(x) : zero(x))
end

"""
    BiasNetwork(branches)

Distribute operating-point voltages and currents across stages.
"""
function BiasNetwork(branches)
    branches = Tuple(branches)
    return AnalogBlock(:BiasNetwork, (; branches), () -> map(branch -> branch(), branches);
        build=(b, inputs, outputs, gnd, name) -> begin
            _static_arity(inputs, outputs, 0, length(branches))
            for (i, branch) in enumerate(branches)
                branch.build(b, inputs, [outputs[i]], gnd, Symbol(name, :_, i))
            end
        end)
end

"""
    PowerRail(voltage)

Provide a supply node relative to the circuit return.
"""
PowerRail(voltage) = _static_reference(:PowerRail, voltage, :voltage)

"""
    Reference(value; quantity)

Provide an electrical voltage or current reference independent of training targets.
"""
Reference(value; quantity=:voltage) = _static_reference(:Reference, value, quantity)

function _static_vcvs!(b, cp, cn, output, reference, gain, name)
    Amber.add!(b, Amber.voltage_controlled_voltage_source(cp, cn, output, reference; gain); name)
end

function _static_current_control(kind, params, gain; voltage=false)
    return AnalogBlock(kind, params, x -> gain .* x;
        build=(b, inputs, outputs, gnd, name) -> begin
            _static_arity(inputs, outputs, 1, 1)
            sensor = Amber.add!(b, Amber.voltage_source(only(inputs), gnd; dc=0);
                name=Symbol(name, :_sensor))
            source = voltage ?
                Amber.current_controlled_voltage_source(sensor, only(outputs), gnd; transresistance=gain) :
                Amber.current_controlled_current_source(sensor, gnd, only(outputs); gain)
            Amber.add!(b, source; name)
        end)
end
