function _route_control!(b, control, out, g, name, channel, channels)
    selected(v) = channel-1.5 <= v < channel-0.5 ||
        (channel == 1 && v < -0.5) || (channel == channels && v >= channels-0.5)
    _arithmetic_source!(b,[control],out,g,name,v -> Float64(selected(v[1])),
        v -> (0.0,0.0,0.0,0.0))
end

"""
    Router(channels)

Convert a selector voltage centered at 0 V, 1 V, … to one-hot output voltages.
Ideal thresholds switch at the midpoint between adjacent channels, with
no transition time or hysteresis.
"""
function Router(channels::Integer)
    return _architecture_block(:Router,1,channels,(; channels)) do b,x,y,g,name
        for i in eachindex(y)
            _route_control!(b,only(x),y[i],g,Symbol(name,:_select_,i),i,channels)
        end
    end
end

"""
    AnalogMultiplexer(channels)

Select one data voltage using a final selector input, with channel 1 selected at 0 V.
"""
function AnalogMultiplexer(channels::Integer)
    _static_positive((channels,))
    router = Router(channels)
    return _architecture_block(:AnalogMultiplexer,channels+1,1,(; channels)) do b,x,y,g,name
        gates = _nodes(b,Symbol(name,:_gate),channels)
        z = _nodes(b,Symbol(name,:_branch),channels)
        router.build(b,[x[end]],gates,g,Symbol(name,:_router))
        for i in 1:channels
            _multiply!(b,x[i],gates[i],z[i],g,Symbol(name,:_product_,i))
        end
        VoltageSum(ones(channels)).build(b,z,y,g,Symbol(name,:_sum))
    end
end

"""
    AnalogDemultiplexer(channels)

Drive one selected output from a data input, grounding the other buffered outputs.
"""
function AnalogDemultiplexer(channels::Integer)
    router = Router(channels)
    return _architecture_block(:AnalogDemultiplexer,2,channels,(; channels)) do b,x,y,g,name
        gates = _nodes(b,Symbol(name,:_gate),channels)
        router.build(b,[x[2]],gates,g,Symbol(name,:_router))
        for i in 1:channels
            _multiply!(b,x[1],gates[i],y[i],g,Symbol(name,:_product_,i))
        end
    end
end

"""
    TopKCompetition(channels, k)

Use ideal pairwise voltage comparisons to enable the top `k` channels.
Ties favor lower indices. The circuit uses quadratic comparator count.
"""
function TopKCompetition(channels::Integer, k::Integer)
    1 <= k <= channels || throw(ArgumentError("k outside channel count"))
    return _architecture_block(:TopKCompetition,channels,channels,(; channels,k)) do b,x,y,g,name
        if k == channels
            for i in eachindex(y)
                Amber.add!(b,Amber.voltage_source(y[i],g;dc=1.0);name=Symbol(name,:_active_,i))
            end
            return
        end
        for i in eachindex(x)
            prefix = Symbol(name,:_rank_,i)
            comparisons = _nodes(b,Symbol(prefix,:_compare),channels-1)
            neighbors = [j for j in eachindex(x) if j != i]
            for (p,j) in enumerate(neighbors)
                _arithmetic_source!(b,[x[j],x[i]],comparisons[p],g,Symbol(prefix,:_,j),
                    v -> Float64(v[1]>v[2] || (v[1]==v[2] && j<i)),
                    v -> (0.0,0.0,0.0,0.0))
            end
            rank = Amber.node!(b,Symbol(prefix,:_count))
            VoltageSum(ones(channels-1)).build(b,comparisons,[rank],g,Symbol(prefix,:_sum))
            _arithmetic_source!(b,[rank],y[i],g,Symbol(prefix,:_active),
                v -> Float64(v[1]<k-0.5),v -> (0.0,0.0,0.0,0.0))
        end
    end
end

"""
    CurrentSteering(channels; total_current, thermal_voltage)

Steer a fixed current among output branches according to differential control voltages.
"""
function CurrentSteering(channels::Integer; total_current, thermal_voltage)
    core = SoftmaxCurrent(channels; total_current,thermal_voltage)
    interfaces = (input=Port(:input; channels), output=Port(:output; channels,quantity=:current))
    return _architecture_block(:CurrentSteering,channels,channels,
        (; total_current,thermal_voltage,interfaces)) do b,x,y,g,name
        core.build(b,x,y,g,name)
    end
end

"""
    ExpertBank(experts...)

Drive all voltage experts from common data inputs and expose each output vector.
"""
function ExpertBank(experts...)
    isempty(experts) && throw(ArgumentError("expected at least one expert"))
    ni = first(_voltage_width(first(experts)))
    all(m -> first(_voltage_width(m))==ni,experts) || throw(DimensionMismatch("expert input widths differ"))
    net = Parallel(experts...)
    return _architecture_block(:ExpertBank,ni,_outwidth(net),(; experts)) do b,x,y,g,name
        net.build(b,x,y,g,name)
    end
end

"""
    MixtureOfExperts(experts...)

Drive all experts and mix their voltages with externally supplied nonnegative gate
voltages. Gate inputs follow data inputs. Use a separate normalization stage when
the gate weights must sum to one.
"""
function MixtureOfExperts(experts...)
    bank = ExpertBank(experts...)
    ni,no = _voltage_width(first(experts))
    n = length(experts)
    all(m -> _outwidth(m)==no,experts) || throw(DimensionMismatch("expert output widths differ"))
    return _architecture_block(:MixtureOfExperts,ni+n,no,(; experts)) do b,x,y,g,name
        values = _nodes(b,Symbol(name,:_expert),n*no)
        gates = _nodes(b,Symbol(name,:_gate),n)
        bank.build(b,x[1:ni],values,g,Symbol(name,:_bank))
        for j in 1:n
            Rectifier().build(b,[x[ni+j]],[gates[j]],g,Symbol(name,:_rectify_,j))
        end
        sum_stage = VoltageSum(ones(n))
        for i in eachindex(y)
            z = _nodes(b,Symbol(name,:_weighted_,i),n)
            for j in 1:n
                _multiply!(b,values[(j-1)*no+i],gates[j],z[j],g,Symbol(name,:_product_,i,:_,j))
            end
            sum_stage.build(b,z,[y[i]],g,Symbol(name,:_sum_,i))
        end
    end
end

"""
    BiasGating(value; scale=1.0)

Use a sigmoid control voltage to vary the magnitude of an electrical bias.
"""
function BiasGating(value; scale=1.0)
    return _architecture_block(:BiasGating,1,1,(; value,scale)) do b,x,y,g,name
        bias, gate = _nodes(b,Symbol(name,:_branch),2)
        Bias(value).build(b,[],[bias],g,Symbol(name,:_bias))
        Sigmoid(; scale).build(b,x,[gate],g,Symbol(name,:_sigmoid))
        _multiply!(b,bias,gate,only(y),g,name)
    end
end

"""
    PowerGating(; on_conductance=1.0, off_conductance=1e-12)

Connect an external supply to a switched output rail through a controlled conductance.
The first input is the supply and the second is the control. A positive control
selects the on conductance. A finite off conductance provides a DC path.
"""
function PowerGating(; on_conductance=1.0, off_conductance=1e-12)
    _static_positive((off_conductance,))
    gate = AnalogGate(; on_conductance,off_conductance)
    return _architecture_block(:PowerGating,2,1,(; on_conductance,off_conductance)) do b,x,y,g,name
        gate.build(b,x,y,g,name)
    end
end
