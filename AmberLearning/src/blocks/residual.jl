function _voltage_width(block)
    p = ports(block)
    p.input.quantity === p.output.quantity === :voltage ||
        throw(ArgumentError("expected voltage-input and voltage-output stages"))
    return p.input.channels, p.output.channels
end

function _voltage_chain(kind, stages, params=(;))
    ni = first(_voltage_width(first(stages)))
    no = last(_voltage_width(last(stages)))
    net = Sequential(stages...)
    return _architecture_block(kind, ni, no, params) do b,x,y,g,name
        net.build(b,x,y,g,name)
    end
end

"""
    LayerScale(gains)

Scale each channel with its own voltage gain.
"""
function LayerScale(gains::AbstractVector)
    return _voltage_matrix(:LayerScale, LinearAlgebra.Diagonal(gains), (; gains=copy(gains)))
end
LayerScale(channels::Integer; scale=1.0) = LayerScale(fill(scale, channels))

"""
    WeightedResidual(branch; weight=1.0, bypass=1.0)

Add a weighted transformed branch to a weighted voltage bypass.
"""
function WeightedResidual(branch; weight=1.0, bypass=1.0)
    ni, no = _voltage_width(branch)
    ni == no || throw(DimensionMismatch("residual branch must preserve width"))
    return _architecture_block(:WeightedResidual, ni, no, (; branch, weight, bypass)) do b,x,y,g,name
        z = _nodes(b,Symbol(name,:_branch),no)
        _wire!(branch,b,x,z,g,Symbol(name,:_transform))
        stage = VoltageSum([bypass,weight])
        for i in eachindex(x)
            stage.build(b,[x[i],z[i]],[y[i]],g,Symbol(name,:_sum_,i))
        end
    end
end

function _controlled_residual(kind, branch; highway)
    ni, no = _voltage_width(branch)
    ni == no || throw(DimensionMismatch("residual branch must preserve width"))
    return _architecture_block(kind, 2ni, no, (; branch)) do b,x,y,g,name
        data = x[1:ni]
        z = _nodes(b,Symbol(name,:_branch),no)
        _wire!(branch,b,data,z,g,Symbol(name,:_transform))
        for i in 1:ni
            control = Amber.node!(b,Symbol(name,:_control_,i))
            Sigmoid().build(b,[x[ni+i]],[control],g,Symbol(name,:_sigmoid_,i))
            branch_signal = z[i]
            if highway
                branch_signal = Amber.node!(b,Symbol(name,:_difference_,i))
                VoltageSum([1.0,-1.0]).build(b,[z[i],x[i]],[branch_signal],g,Symbol(name,:_difference_source_,i))
            end
            weighted = Amber.node!(b,Symbol(name,:_weighted_,i))
            _multiply!(b,control,branch_signal,weighted,g,Symbol(name,:_product_,i))
            VoltageSum([1.0,1.0]).build(b,[x[i],weighted],[y[i]],g,Symbol(name,:_sum_,i))
        end
    end
end

"""
    GatedResidual(branch)

Add a transformed branch weighted by separate sigmoid controls after the data pins.
"""
GatedResidual(branch) = _controlled_residual(:GatedResidual, branch; highway=false)

"""
    Highway(branch)

Interpolate between the bypass and transformed voltages using separate sigmoid controls.
"""
Highway(branch) = _controlled_residual(:Highway, branch; highway=true)

"""
    DenseConnectivity(channels, stages...)

Expose the input channels and all intermediate stage outputs on buffered terminals.
"""
function DenseConnectivity(channels::Integer, stages...)
    _static_positive((channels,))
    width = channels
    for stage in stages
        ni,no = _voltage_width(stage)
        ni == width || throw(DimensionMismatch("each dense stage must accept all preceding channels"))
        width += no
    end
    return _architecture_block(:DenseConnectivity, channels, width, (; stages)) do b,x,y,g,name
        available = collect(x)
        for (i,stage) in enumerate(stages)
            z = _nodes(b,Symbol(name,:_stage_,i),_outwidth(stage))
            _wire!(stage,b,available,z,g,Symbol(name,:_transform_,i))
            append!(available,z)
        end
        for i in eachindex(y)
            _static_vcvs!(b,available[i],g,y[i],g,1,Symbol(name,:_buffer_,i))
        end
    end
end

"""
    PreNorm(norm, stage)

Place a voltage normalization circuit before a stage.
"""
PreNorm(norm, stage) = _voltage_chain(:PreNorm, (norm,stage), (; norm, stage))
"""
    PostNorm(stage, norm)

Place a voltage normalization circuit after a stage.
"""
PostNorm(stage, norm) = _voltage_chain(:PostNorm, (stage,norm), (; norm, stage))

"""
    Concatenate(widths...)

Gather consecutive voltage inputs into a buffered vector with the specified group widths.
"""
function Concatenate(widths::Integer...)
    !isempty(widths) || throw(ArgumentError("at least one group is required"))
    _static_positive(widths)
    n = sum(widths)
    return _architecture_block(:Concatenate, n, n, (; widths)) do b,x,y,g,name
        for i in eachindex(x)
            _static_vcvs!(b,x[i],g,y[i],g,1,Symbol(name,:_,i))
        end
    end
end
