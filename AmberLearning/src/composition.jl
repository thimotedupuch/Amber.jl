_nodes(b, prefix, n) = [Amber.node!(b, Symbol(prefix, "_", i)) for i in 1:n]
_inwidth(m) = ports(m).input.channels
_outwidth(m) = ports(m).output.channels
function _composite(kind, params, interfaces, build, mode)
    mode in (:block,:electrical) || throw(ArgumentError("expected :block or :electrical"))
    m = AnalogBlock(kind, (; params..., interfaces); build)
    mode === :block ? m : compose_electrical(m)
end

"""
    Sequential(stages...; mode=:block)

Cascade stages on shared nodes. Use mode=:electrical to finish the design.
"""
function Sequential(stages...; mode=:block)
    isempty(stages) && throw(ArgumentError("missing stages"))
    for (a,b) in zip(stages, Base.tail(stages))
        _outwidth(a) == _inwidth(b) || throw(DimensionMismatch("stage widths differ"))
    end
    function build(b, ins, outs, g, name)
        for (i,m) in enumerate(stages)
            prefix = Symbol(name,"_",i)
            next = i == length(stages) ? outs : _nodes(b,prefix,_outwidth(m))
            _wire!(m,b,ins,next,g,prefix)
            ins = next
        end
    end
    interfaces = (input=ports(first(stages)).input, output=ports(last(stages)).output)
    _composite(:Sequential,(; stages),interfaces,build,mode)
end

"""
    Parallel(branches...; mode=:block)

Share input nodes and concatenate the output terminals of all branches.
"""
function Parallel(branches...; mode=:block)
    isempty(branches) && throw(ArgumentError("missing branches"))
    input = ports(first(branches)).input
    all(m -> _inwidth(m)==input.channels, branches) || throw(DimensionMismatch("parallel inputs"))
    function build(b,ins,outs,g,name)
        offset = 0
        for (i,m) in enumerate(branches)
            n = _outwidth(m)
            _wire!(m,b,ins,outs[offset+1:offset+n],g,Symbol(name,"_",i))
            offset += n
        end
    end
    output = Port(:output; channels=sum(_outwidth,branches),quantity=ports(first(branches)).output.quantity)
    _composite(:Parallel,(; branches),(; input,output),build,mode)
end

"""
    Feedback(forward, return_path; polarity=:negative)

Close a scalar voltage loop using a series controlled source.
"""
function Feedback(forward, return_path; polarity=:negative)
    polarity in (:positive,:negative) || throw(ArgumentError("unknown polarity"))
    sign = polarity === :positive ? 1 : -1
    function build(b,ins,outs,g,name)
        u,r = _nodes(b,name,2)
        _wire!(forward,b,[u],outs,g,Symbol(name,:_forward))
        _wire!(return_path,b,outs,[r],g,Symbol(name,:_return))
        Amber.add!(b,Amber.voltage_controlled_voltage_source(r,g,u,only(ins); gain=sign); name)
    end
    AnalogBlock(:Feedback,(; forward,return_path,polarity); build)
end

"""
    Residual(branch; summation=:voltage)

Add a scalar bypass using a series voltage source or a shared current node.
Current mode expects a current injection on the input terminal.
"""
function Residual(branch; summation=:voltage)
    summation in (:current,:voltage) || throw(ArgumentError("invalid summation"))
    function build(b,ins,outs,g,name)
        if summation === :voltage
            y = Amber.node!(b,Symbol(name,:_branch))
            _wire!(branch,b,ins,[y],g,Symbol(name,:_stage))
            Amber.add!(b,Amber.voltage_controlled_voltage_source(y,g,only(outs),only(ins); gain=1.0); name)
        else
            sense = Amber.add!(b,Amber.voltage_source(only(ins),g;dc=0.0);
                               name=Symbol(name,:_sense))
            node = Amber.node!(b,Symbol(name,:_branch))
            for (i,pin) in enumerate((node,only(outs)))
                Amber.add!(b,Amber.current_controlled_current_source(sense,g,pin;gain=1.0);
                           name=Symbol(name,:_copy_,i))
            end
            _wire!(branch,b,[node],outs,g,Symbol(name,:_stage))
        end
    end
    interfaces = (input=Port(:input;quantity=summation),output=Port(:output;quantity=summation))
    AnalogBlock(:Residual,(; branch,summation,interfaces); build)
end

"""
    ArrayBlock(block, shape; shared=false)

Replicate a scalar circuit in column-major order. Each instance has distinct
components. Sharing requires an explicit control network.
"""
function ArrayBlock(block, shape; shared=false)
    dims = shape isa Integer ? (shape,) : Tuple(shape)
    !isempty(dims) && all(d -> d isa Integer && d > 0,dims) || throw(ArgumentError("invalid array shape"))
    shared && throw(ArgumentError("use explicit common control nodes for physical sharing"))
    _inwidth(block) == _outwidth(block) == 1 || throw(DimensionMismatch("expected scalar block"))
    copies = fill(block,prod(dims))
    function build(b,ins,outs,g,name)
        for (i,m) in enumerate(copies)
            _wire!(m,b,[ins[i]],[outs[i]],g,Symbol(name,"_",i))
        end
    end
    interface = ports(block)
    interfaces = (input=Port(:input;channels=length(copies),quantity=interface.input.quantity),
                  output=Port(:output;channels=length(copies),quantity=interface.output.quantity))
    AnalogBlock(:ArrayBlock,(; block,dims,interfaces); build)
end

"""
    Network(blocks, connections; ports)

Use named tuples of blocks and matching connections. Each connection is a
pair of input and output net-name tuples. External ports are specified by
`(inputs=..., outputs=...)`. The net :gnd is reserved for ground. Electrical nodes may have multiple branches and feedback.
"""
function Network(blocks::NamedTuple, connections; ports)
    inputs, outputs = Tuple(ports.inputs), Tuple(ports.outputs)
    external = (inputs...,outputs...)
    allunique(external) && :gnd ∉ external || throw(ArgumentError("invalid external nets"))
    for (key,m) in pairs(blocks)
        src,dst = connections[key]
        length(src)==_inwidth(m) && length(dst)==_outwidth(m) || throw(DimensionMismatch(string(key)))
    end
    function build(b,ins,outs,g,name)
        nets = Dict{Symbol,typeof(g)}(:gnd=>g)
        for (k,v) in zip(external,(ins...,outs...))
            nets[k] = v
        end
        node(k) = get!(() -> Amber.node!(b,Symbol(name,"_",k)),nets,k)
        for (key,m) in pairs(blocks)
            src,dst = connections[key]
            _wire!(m,b,[node(k) for k in src],[node(k) for k in dst],g,Symbol(name,"_",key))
        end
    end
    AnalogBlock(:Network,(; blocks,connections,ports,nin=length(inputs),nout=length(outputs)); build)
end

"""
    compose_electrical(network; drive=true)

Return an Amber design with nodes input_1, output_1, etc. Independent
sources Drive_1, ... drive each input at zero DC unless drive is false.
Use the resulting design with AmberLayer to select analysis and trainables.
"""
function compose_electrical(m::Union{AnalogBlock,CircuitLayer}; drive=true)
    b = Amber.CircuitBuilder(m isa AnalogBlock ? m.kind : :CircuitLayer)
    g = Amber.ground!(b)
    ins = _nodes(b,:input,_inwidth(m))
    outs = _nodes(b,:output,_outwidth(m))
    if drive
        for (i,node) in enumerate(ins)
            source = ports(m).input.quantity === :current ?
                Amber.current_source(g,node; dc=0.0) : Amber.voltage_source(node,g; dc=0.0)
            Amber.add!(b,source; name=Symbol(:Drive_,i))
        end
    end
    _wire!(m,b,ins,outs,g,:stage)
    Amber.finish(b)
end

"""Build a standalone Amber design for a circuit block."""
amber_circuit(block::AnalogBlock; kwargs...) = compose_electrical(block; kwargs...)
