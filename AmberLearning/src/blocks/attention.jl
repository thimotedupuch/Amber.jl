"""
    Correlation(; time_constant, gain=1.0)

Multiply two voltage signals and low-pass the result with a unit resistor
and a grounded capacitor. Measures exponentially weighted correlation at
zero lag. The output is unbuffered.
"""
function Correlation(;time_constant,gain=1.0)
    filter = RCBank([time_constant])
    function build(b,x,y,g,name)
        product = Amber.node!(b,Symbol(name,:_product))
        _wire!(AnalogMultiplier(scale=gain),b,x,[product],g,Symbol(name,:_mul))
        _wire!(filter,b,[product],y,g,Symbol(name,:_filter))
    end
    AnalogBlock(:Correlation,(;time_constant,gain,ninputs=2,noutputs=1);build)
end

function _projection(kind,weights::AbstractMatrix)
    isempty(weights) && throw(ArgumentError("empty projection"))
    weights = float.(weights)
    all(isfinite,weights) || throw(ArgumentError("nonfinite projection"))
    function build(b,x,y,g,name)
        for i in axes(weights,1)
            _wire!(VoltageSum(weights[i,:]),b,x,[y[i]],g,Symbol(name,:_row_,i))
        end
    end
    AnalogBlock(kind,(;weights,ninputs=size(weights,2),noutputs=size(weights,1));build)
end

"""Construct query voltage projections with a controlled source per matrix coefficient."""
QueryProjection(weights) = _projection(:QueryProjection,weights)
"""Construct key voltage projections. Each matrix row drives one output."""
KeyProjection(weights) = _projection(:KeyProjection,weights)
"""Construct value voltage projections. Each matrix row drives one output."""
ValueProjection(weights) = _projection(:ValueProjection,weights)

"""
    KVMemory(slots, width; values=width, kwargs...)

A bank of charge stores for keys and values. Pins are one key, one value
vector, one write voltage per slot and global reset. Simultaneous enables
write the same data. The output concatenates all keys and then all values,
slot by slot within each group. Additional keywords set AnalogMemoryCell
properties. Readout is continuous and buffered.
"""
function KVMemory(slots,width;values=width,kwargs...)
    _memory_dims(slots,width,values)
    bank = CapacitorArray(width+values,slots;kwargs...)
    n = width+values
    function build(b,x,y,g,name)
        outputs = eltype(y)[]
        for j in 1:slots
            append!(outputs,y[(j-1)*width+1:j*width])
            append!(outputs,y[slots*width+(j-1)*values+1:slots*width+j*values])
        end
        _wire!(bank,b,vcat(repeat(x[1:n],slots),x[n+1:end]),outputs,g,name)
    end
    AnalogBlock(:KVMemory,(;slots,width,values,bank,ninputs=n+slots+1,noutputs=slots*n);build)
end

function _attention(kind,slots,width,values,queries,temperature)
    _memory_dims(slots,width,values,queries)
    _static_positive((temperature,))
    function build(b,x,y,g,name)
        keys = reshape(x[queries*width+1:(queries+slots)*width],width,slots)
        data = reshape(x[(queries+slots)*width+1:end],values,slots)
        for i in 1:queries
            prefix = Symbol(name,:_query_,i)
            q = x[(i-1)*width+1:i*width]
            scores = _nodes(b,Symbol(prefix,:_score),slots)
            currents = _nodes(b,Symbol(prefix,:_current),slots)
            weights = _nodes(b,Symbol(prefix,:_weight),slots)
            for j in 1:slots
                _memory_dot!(b,q,keys[:,j],scores[j],g,Symbol(prefix,:_dot_,j);gain=inv(sqrt(width)))
            end
            softmax = SoftmaxCurrent(slots;total_current=1e-3,thermal_voltage=temperature)
            _wire!(softmax,b,scores,currents,g,Symbol(prefix,:_softmax))
            for j in 1:slots
                _wire!(Transimpedance(1000.),b,[currents[j]],[weights[j]],g,Symbol(prefix,:_tia_,j))
            end
            for r in 1:values
                _memory_dot!(b,weights,data[r,:],y[(i-1)*values+r],g,Symbol(prefix,:_read_,r))
            end
        end
    end
    AnalogBlock(kind,(;slots,width,values,queries,temperature,
                      ninputs=queries*width+slots*(width+values),noutputs=queries*values);build)
end

"""
    AttentionHead(slots, width; values=width, temperature=1.0)

Wire scaled dot products, a current-normalizing competition stage and
weighted value readout. Feed a query followed by the keys then values
in KVMemory output order. Temperature is in volts with 1 V product reference.
"""
AttentionHead(slots,width;values=width,temperature=1.0) =
    _attention(:AttentionHead,slots,width,values,1,temperature)

"""Wire several queries to common key and value buses. Inputs start with queries in sequence."""
CrossAttention(queries,slots,width;values=width,temperature=1.0) =
    _attention(:CrossAttention,slots,width,values,queries,temperature)

"""
    LocalAttention(slots,width; values=width,temperature=1.0,kwargs...)

Connect a query and a local KVMemory to one head. Input order is query
then KVMemory inputs. The caller supplies write timing and slot rotation.
All slots participate, including unwritten slots. Reading during a write
exposes the changing capacitor voltages.
"""
function LocalAttention(slots,width;values=width,temperature=1.0,kwargs...)
    bank = KVMemory(slots,width;values,kwargs...)
    head = AttentionHead(slots,width;values,temperature)
    function build(b,x,y,g,name)
        stored = _nodes(b,Symbol(name,:_stored),_outwidth(bank))
        _wire!(bank,b,x[width+1:end],stored,g,Symbol(name,:_bank))
        _wire!(head,b,vcat(x[1:width],stored),y,g,Symbol(name,:_head))
    end
    AnalogBlock(:LocalAttention,(;bank,head,ninputs=width+_inwidth(bank),noutputs=values);build)
end

"""Replicate independent heads. Concatenate complete input and output groups in head order."""
function MultiHeadAttention(heads,slots,width;kwargs...)
    _memory_dims(heads)
    head = AttentionHead(slots,width;kwargs...)
    ni,no = _inwidth(head),_outwidth(head)
    function build(b,x,y,g,name)
        for i in 1:heads
            _wire!(head,b,x[(i-1)*ni+1:i*ni],y[(i-1)*no+1:i*no],g,Symbol(name,:_head_,i))
        end
    end
    AnalogBlock(:MultiHeadAttention,(;heads,head,ninputs=heads*ni,noutputs=heads*no);build)
end
