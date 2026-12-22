function _memory_dims(dims...)
    all(n -> n isa Integer && n > 0, dims) || throw(ArgumentError("positive dimensions required"))
end

function _memory_product!(b, x, y, out, g, name)
    Amber.add!(b, Amber.analog_multiplier(x,g,y,g,out,g; gain=1.0); name)
end

# Products have a 1 V reference. Controlled sources isolate read buses.
function _memory_dot!(b,x,y,out,g,name; gain=1.0)
    length(x)==length(y) || throw(DimensionMismatch("dot product widths"))
    terms = _nodes(b,Symbol(name,:_term),length(x))
    for j in eachindex(terms)
        _memory_product!(b,x[j],y[j],terms[j],g,Symbol(name,:_mul_,j))
    end
    _wire!(VoltageSum(fill(gain,length(x))),b,terms,[out],g,Symbol(name,:_sum))
end

"""
    AnalogMemoryCell(; capacitance=1e-9, write=1e-3, leak=1e-12, reset=write)

A buffered charge store with three voltage inputs (data, write enable, reset).
Positive enables connect the capacitor to data or ground. Asserting both
forms a divider. Readout senses the stored voltage without drawing current.
Conductances are in siemens.
"""
function AnalogMemoryCell(; capacitance=1e-9, write=1e-3, leak=1e-12, reset=write)
    _static_positive((capacitance,write,leak,reset))
    function build(b,ins,outs,g,name)
        node = Amber.node!(b,Symbol(name,:_stored))
        Amber.add!(b,Amber.capacitor(node,g;value=capacitance);name=Symbol(name,:_C))
        _static_branch!(b,node,g,leak,Symbol(name,:_leak))
        for (src,ctrl,G,label) in ((ins[1],ins[2],write,:_write),(g,ins[3],reset,:_reset))
            _static_gate!(b,src,node,ctrl,g,v->v>0 ? G : zero(G),zero,Symbol(name,label))
        end
        _static_vcvs!(b,node,g,only(outs),g,1.0,Symbol(name,:_read))
    end
    AnalogBlock(:AnalogMemoryCell,(;capacitance,write,leak,reset,ninputs=3,noutputs=1);build)
end

"""
    CapacitorArray(rows, columns; kwargs...)

One buffered AnalogMemoryCell per entry. Pins are column-major data, one
write enable per column and a common reset. All entries have separate outputs.
"""
function CapacitorArray(rows,columns;kwargs...)
    _memory_dims(rows,columns)
    cell = AnalogMemoryCell(;kwargs...)
    n = rows*columns
    function build(b,ins,outs,g,name)
        for i in 1:n
            enable = ins[n+cld(i,rows)]
            _wire!(cell,b,[ins[i],enable,last(ins)],[outs[i]],g,Symbol(name,:_cell_,i))
        end
    end
    AnalogBlock(:CapacitorArray,(;rows,columns,cell,ninputs=n+columns+1,noutputs=n);build)
end

"""
    OuterProductWriter(rows, columns)

Drive a column-major array of product voltages from row signals followed
by column signals. Each intersection has its own analog multiplier.
"""
function OuterProductWriter(rows,columns)
    _memory_dims(rows,columns)
    function build(b,ins,outs,g,name)
        for j in 1:columns, i in 1:rows
            k = i+(j-1)*rows
            _memory_product!(b,ins[i],ins[rows+j],outs[k],g,Symbol(name,:_product_,k))
        end
    end
    AnalogBlock(:OuterProductWriter,(;rows,columns,ninputs=rows+columns,noutputs=rows*columns);build)
end

"""
    MatrixIntegrator(rows, columns; capacitance=1e-9, gm=1e-3, leak=1e-9)

One grounded capacitor with a leakage path and voltage-controlled charging
current per entry. Both terminal groups are column-major. External loads
draw current directly from the state nodes.
"""
function MatrixIntegrator(rows,columns;capacitance=1e-9,gm=1e-3,leak=1e-9)
    _memory_dims(rows,columns)
    _static_positive((capacitance,gm,leak))
    n = rows*columns
    function build(b,ins,outs,g,name)
        for i in 1:n
            Amber.add!(b,Amber.capacitor(outs[i],g;value=capacitance);name=Symbol(name,:_C_,i))
            _static_branch!(b,outs[i],g,leak,Symbol(name,:_leak_,i))
            Amber.add!(b,Amber.transconductance(ins[i],g,g,outs[i];gm);name=Symbol(name,:_gm_,i))
        end
    end
    AnalogBlock(:MatrixIntegrator,(;rows,columns,capacitance,gm,leak,ninputs=n,noutputs=n);build)
end

"""
    MatrixMemory(rows, columns; kwargs...)

A CapacitorArray followed by a multiplier readout. Append a query vector
of length columns to the array's inputs. Each row emits its dot product
with the query. Stored voltages control the multipliers continuously.
"""
function MatrixMemory(rows,columns;kwargs...)
    cells = CapacitorArray(rows,columns;kwargs...)
    count = _inwidth(cells)
    function build(b,ins,outs,g,name)
        state = _nodes(b,Symbol(name,:_state),rows*columns)
        _wire!(cells,b,ins[1:count],state,g,Symbol(name,:_memory))
        for i in 1:rows
            _memory_dot!(b,state[i:rows:end],ins[count+1:end],outs[i],g,Symbol(name,:_row_,i))
        end
    end
    AnalogBlock(:MatrixMemory,(;rows,columns,cells,ninputs=count+columns,noutputs=rows);build)
end

function _fast_memory(kind,rows,columns; delta=false, gated=false, write_gate=false,
                      capacitance=1e-9, gm=1e-3, leak=1e-9)
    integrators = MatrixIntegrator(rows,columns;capacitance,gm,leak)
    writer = OuterProductWriter(rows,columns)
    count = rows*columns
    function build(b,ins,outs,g,name)
        v = ins[1:rows]
        k = ins[rows+1:rows+columns]
        q = ins[rows+columns+1:rows+2columns]
        state = _nodes(b,Symbol(name,:_state),count)
        products = _nodes(b,Symbol(name,:_product),count)
        for i in 1:rows
            row = state[i:rows:end]
            _memory_dot!(b,row,q,outs[i],g,Symbol(name,:_read_,i))
            if delta
                prediction = Amber.node!(b,Symbol(name,:_prediction_,i))
                _memory_dot!(b,row,k,prediction,g,Symbol(name,:_recall_,i))
                err = Amber.node!(b,Symbol(name,:_error_,i))
                _static_vcvs!(b,v[i],prediction,err,g,1.0,Symbol(name,:_subtract_,i))
                v[i] = err
            end
        end
        _wire!(writer,b,vcat(v,k),products,g,Symbol(name,:_writer))
        if write_gate
            for i in 1:count
                drive = Amber.node!(b,Symbol(name,:_drive_,i))
                _memory_product!(b,products[i],ins[rows+2columns+1],drive,g,Symbol(name,:_scale_,i))
                products[i] = drive
            end
        end
        _wire!(integrators,b,products,state,g,Symbol(name,:_storage))
        if gated
            for i in 1:count
                _static_gate!(b,state[i],g,last(ins),g,v->gm*max(v,0),v->v>0 ? gm : 0.0,
                              Symbol(name,:_forget_,i))
            end
        end
    end
    ninputs = rows+2columns+write_gate+gated
    AnalogBlock(kind,(;rows,columns,capacitance,gm,leak,ninputs,noutputs=rows);build)
end

"""
    LinearAttention(rows, columns; capacitance, gm, leak)

Unnormalized continuous linear attention. Feed value (rows), key and query
(columns each). Capacitors integrate the outer product with leakage. The
readout senses S*q. Signals use a 1 V product reference.
"""
LinearAttention(r,c;kwargs...) = _fast_memory(:LinearAttention,r,c;kwargs...)

"""Append a write gain voltage to LinearAttention. Zero gain leaves only leakage."""
FastWeightMemory(r,c;kwargs...) = _fast_memory(:FastWeightMemory,r,c;write_gate=true,kwargs...)

"""Append a write gain to value, key and query. Integrate (value - S*key)*key' with leakage."""
DeltaRuleMemory(r,c;kwargs...) = _fast_memory(:DeltaRuleMemory,r,c;delta=true,write_gate=true,kwargs...)

"""Append a nonnegative forget voltage to DeltaRuleMemory to increase the shunt conductance."""
GatedDeltaMemory(r,c;kwargs...) = _fast_memory(:GatedDeltaMemory,r,c;delta=true,write_gate=true,gated=true,kwargs...)
