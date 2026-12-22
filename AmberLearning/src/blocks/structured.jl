"""
    LowRankLinear(left, right)

Cascade two voltage matrices with the shared inner width defining the rank.
"""
function LowRankLinear(left::AbstractMatrix, right::AbstractMatrix)
    a = _voltage_matrix(:LowRankLeft,left)
    b = _voltage_matrix(:LowRankRight,right)
    return _voltage_chain(:LowRankLinear,(b,a),(; left=copy(left),right=copy(right)))
end

"""
    DiagonalLinear(gains)

Apply independent gains to the voltage channels.
"""
DiagonalLinear(gains::AbstractVector) =
    _voltage_matrix(:DiagonalLinear,LinearAlgebra.Diagonal(gains),(; gains=copy(gains)))

"""
    BandedLinear(weights; lower, upper=lower)

Apply a voltage matrix after selecting the specified lower and upper bands.
"""
function BandedLinear(weights::AbstractMatrix; lower::Integer, upper::Integer=lower)
    _static_nonnegative((lower,upper))
    W = [(-upper <= i-j <= lower ? weights[i,j] : zero(eltype(weights)))
        for i in axes(weights,1), j in axes(weights,2)]
    return _voltage_matrix(:BandedLinear,W,(; weights=W,lower,upper))
end

"""
    OrthogonalMixer(weights)

Wire a validated orthogonal voltage matrix using weighted sums.
"""
function OrthogonalMixer(weights::AbstractMatrix)
    size(weights,1) == size(weights,2) && isapprox(weights' * weights,
        Matrix{Float64}(LinearAlgebra.I,size(weights)...); rtol=1e-6, atol=1e-8) ||
        throw(ArgumentError("expected a square orthogonal matrix"))
    return _voltage_matrix(:OrthogonalMixer,weights,(; weights=copy(weights)))
end

"""
    Permutation(order)

Route buffered voltage channels according to a one-based permutation.
"""
function Permutation(order)
    p = collect(order)
    sort(p) == collect(1:length(p)) && all(i -> i isa Integer,p) ||
        throw(ArgumentError("invalid permutation"))
    return _architecture_block(:Permutation,length(p),length(p),(; order=p)) do b,x,y,g,name
        for i in eachindex(p)
            _static_vcvs!(b,x[p[i]],g,y[i],g,1,Symbol(name,:_,i))
        end
    end
end

"""
    GivensRotation(channels, i, j, angle)

Rotate two selected voltage channels through the given angle in radians.
"""
function GivensRotation(channels::Integer, i::Integer, j::Integer, angle)
    1 <= i <= channels && 1 <= j <= channels && i != j ||
        throw(ArgumentError("invalid rotation plane"))
    W = Matrix{Float64}(LinearAlgebra.I,channels,channels)
    s,c = sincos(angle)
    W[i,i] = W[j,j] = c
    W[i,j], W[j,i] = -s,s
    return _voltage_matrix(:GivensRotation,W,(; channels,i,j,angle))
end

"""
    SkewSymmetricCoupling(weights)

Drive summed voltages from antisymmetric pairwise gains.
"""
function SkewSymmetricCoupling(weights::AbstractMatrix)
    size(weights,1) == size(weights,2) || throw(DimensionMismatch("expected square coupling matrix"))
    W = (weights-transpose(weights))/2
    return _voltage_matrix(:SkewSymmetricCoupling,W,(; weights=W))
end

"""
    ButterflyTransform(channels; cell=[1.0 1.0; 1.0 -1.0])

Connect a two-by-two voltage cell at every step of a radix-2 butterfly.
"""
function ButterflyTransform(channels::Integer; cell=[1.0 1.0; 1.0 -1.0])
    return _butterfly(:ButterflyTransform, channels, cell)
end

"""
    HadamardTransform(channels; normalized=true)

Implement the normalized or unnormalized Walsh–Hadamard voltage transform.
"""
HadamardTransform(channels::Integer; normalized=true) =
    _butterfly(:HadamardTransform,channels,[1.0 1.0; 1.0 -1.0] ./ (normalized ? sqrt(2.0) : 1.0))

function _butterfly(kind, channels, cell)
    channels > 0 && ispow2(channels) || throw(ArgumentError("channel count must be a power of two"))
    size(cell) == (2,2) || throw(DimensionMismatch("expected a two-by-two cell"))
    stages = trailing_zeros(channels)
    stage = _voltage_matrix(:ButterflyCell,cell)
    return _architecture_block(kind,channels,channels,(; channels,cell=copy(cell))) do b,x,y,g,name
        if stages == 0
            _static_vcvs!(b,only(x),g,only(y),g,1,name)
            return
        end
        for level in 1:stages
            z = level == stages ? y : _nodes(b,Symbol(name,:_level_,level),channels)
            step = 1 << (level-1)
            for base in 0:2step:channels-1, i in 1:step
                left, right = base+i, base+i+step
                stage.build(b,[x[left],x[right]],[z[left],z[right]],g,Symbol(name,:_cell_,level,:_,left))
            end
            x = z
        end
    end
end
