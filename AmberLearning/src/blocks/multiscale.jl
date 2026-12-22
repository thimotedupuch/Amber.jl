function _tap_map(kind, channels, taps, params)
    return _architecture_block(kind,channels,length(taps),params) do b,x,y,g,name
        for i in eachindex(taps)
            _static_vcvs!(b,x[taps[i]],g,y[i],g,1,Symbol(name,:_,i))
        end
    end
end

"""
    Downsample(channels; factor=2, offset=1)

Select every `factor`th voltage tap beginning at the one-based `offset`.
"""
function Downsample(channels::Integer; factor::Integer=2, offset::Integer=1)
    _static_positive((channels,factor))
    1 <= offset <= channels || throw(ArgumentError("offset outside input vector"))
    return _tap_map(:Downsample,channels,collect(offset:factor:channels),(; factor,offset))
end

"""
    Upsample(channels; factor=2)

Repeat every voltage on `factor` independently buffered output pins.
"""
function Upsample(channels::Integer; factor::Integer=2)
    _static_positive((channels,factor))
    taps = repeat(collect(1:channels); inner=factor)
    return _tap_map(:Upsample,channels,taps,(; factor))
end

"""
    InterpolationGrid(input_shape, output_shape)

Interpolate voltage taps onto a rectilinear grid using separable linear weights.
"""
function InterpolationGrid(input_shape, output_shape)
    input_shape = input_shape isa Integer ? (input_shape,) : Tuple(input_shape)
    n = length(input_shape)
    n > 0 || throw(ArgumentError("expected at least one axis"))
    input_shape = _static_spatial_tuple(input_shape,n)
    output_shape = _static_spatial_tuple(output_shape,n)
    _static_positive(input_shape)
    _static_positive(output_shape)
    W = zeros(prod(output_shape),prod(input_shape))
    for (row,j) in enumerate(CartesianIndices(output_shape))
        p = ntuple(d -> output_shape[d]==1 ? 1.0 :
            1+(j[d]-1)*(input_shape[d]-1)/(output_shape[d]-1), n)
        for (column,i) in enumerate(CartesianIndices(input_shape))
            W[row,column] = prod(d -> max(0.0,1-abs(p[d]-i[d])),1:n)
        end
    end
    return _voltage_matrix(:InterpolationGrid,W,(; input_shape,output_shape))
end

"""
    AntiAliasingFilter(channels; cutoff)

Apply a first-order RC low-pass per voltage channel at the specified cutoff in hertz.
"""
function AntiAliasingFilter(channels::Integer; cutoff)
    _static_positive((channels,cutoff))
    stage = Amplifier(1.0; bandwidth=cutoff)
    return _architecture_block(:AntiAliasingFilter,channels,channels,(; cutoff)) do b,x,y,g,name
        for i in eachindex(x)
            stage.build(b,[x[i]],[y[i]],g,Symbol(name,:_pole_,i))
        end
    end
end

"""
    Decimator(channels; factor=2)

Apply a spatial averaging circuit and select every `factor`th tap.
"""
function Decimator(channels::Integer; factor::Integer=2)
    _static_positive((channels,factor))
    pool = AnalogPooling(factor; input_shape=channels, stride=factor)
    return _voltage_chain(:Decimator,(pool,),(; factor))
end

"""
    ChannelProjection(weights)

Project input voltages to a new channel width by weighted voltage sums.
"""
ChannelProjection(weights::AbstractMatrix) = _voltage_matrix(:ChannelProjection,weights,(; weights=copy(weights)))

"""
    Bottleneck(down, up; activation=nothing)

Cascade down-projection, optional inner stage, and up-projection.
"""
function Bottleneck(down::AbstractMatrix, up::AbstractMatrix; activation=nothing)
    stages = isnothing(activation) ? (ChannelProjection(down),ChannelProjection(up)) :
        (ChannelProjection(down),activation,ChannelProjection(up))
    return _voltage_chain(:Bottleneck,stages,(; down=copy(down),up=copy(up),activation))
end

"""
    SkipConnection(channels; gain=1.0)

Sum independently driven feature and skip vectors with a configurable skip gain.
"""
function SkipConnection(channels::Integer; gain=1.0)
    return _architecture_block(:SkipConnection,2channels,channels,(; gain)) do b,x,y,g,name
        stage = VoltageSum([1.0,gain])
        for i in eachindex(y)
            stage.build(b,[x[i],x[channels+i]],[y[i]],g,Symbol(name,:_add_,i))
        end
    end
end

"""
    FeatureFusion(channels, weights)

Combine feature voltages presented in branch-major order with one gain per branch.
"""
function FeatureFusion(channels::Integer, weights::AbstractVector)
    _static_positive((channels,length(weights)))
    stage = VoltageSum(weights)
    return _architecture_block(:FeatureFusion,channels*length(weights),channels,(; weights=copy(weights))) do b,x,y,g,name
        for i in eachindex(y)
            stage.build(b,x[i:channels:end],[y[i]],g,Symbol(name,:_sum_,i))
        end
    end
end

"""
    Pyramid(stages...)

Connect a chain of scale-changing voltage stages and expose each level in order.
"""
function Pyramid(stages...)
    isempty(stages) && throw(ArgumentError("expected at least one pyramid level"))
    ni = first(_voltage_width(first(stages)))
    no = sum(_outwidth,stages)
    Sequential(stages...)
    return _architecture_block(:Pyramid,ni,no,(; stages)) do b,x,y,g,name
        offset = 0
        for (i,stage) in enumerate(stages)
            width = _outwidth(stage)
            z = y[offset+1:offset+width]
            _wire!(stage,b,x,z,g,Symbol(name,:_level_,i))
            x = z
            offset += width
        end
    end
end

"""
    Decimator(; sample_frequency, factor=2, capacitance, cutoff=sample_frequency/(2factor),
              duty_cycle=0.1, ron=1.0, roff=1e12)

Temporal counterpart of the spatial Decimator. Filter one continuous input
with a first-order RC stage and acquire it on a capacitor at sample_frequency
divided by factor. The reference clock starts at t=0. The output follows
the filtered input during the aperture and holds between pulses. Choose
ron*C much shorter than the aperture. A single pole only attenuates aliases.
"""
function Decimator(;sample_frequency, factor::Integer=2, capacitance,
                   cutoff=sample_frequency/(2factor), duty_cycle=0.1, ron=1.0, roff=1e12)
    _static_positive((sample_frequency,factor,capacitance,cutoff))
    filter = AntiAliasingFilter(1;cutoff)
    clock = Clock(sample_frequency/factor;duty_cycle)
    hold = TrackAndHold(capacitance;ron,roff)
    params = (;sample_frequency,factor,filter,clock,hold,ninputs=1,noutputs=1)
    function build(b,x,y,g,name)
        filtered,phase,store = _nodes(b,Symbol(name,:_tap),3)
        _wire!(filter,b,x,[filtered],g,Symbol(name,:_filter))
        _wire!(clock,b,empty(x),[phase],g,Symbol(name,:_clock))
        _wire!(hold,b,[filtered,phase],[store],g,Symbol(name,:_hold))
        _static_vcvs!(b,store,g,only(y),g,1.0,Symbol(name,:_buffer))
    end
    AnalogBlock(:Decimator,params;build)
end
