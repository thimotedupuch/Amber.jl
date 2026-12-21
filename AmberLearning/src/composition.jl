_nodes(b, prefix, n) = [Amber.node!(b, Symbol(prefix, "_", i)) for i in 1:n]
_inwidth(m) = ports(m).input.channels
_outwidth(m) = ports(m).output.channels
_one_or_many(xs) = length(xs) == 1 ? only(xs) : xs
_as_channels(x::Number) = [x]
_as_channels(x) = collect(x)

_apply(m,x) = m(x)
_apply(m::CircuitLayer,x) = m.simulate(x,m.nominal)
function _apply(m::AnalogBlock,x)
    if m.kind in (:DifferentialDecoder,:AnalogMultiplier,:VoltageControlledConductance,:AnalogGate,:SampleAndHold,:PhaseDetector)
        return m(x...)
    elseif m.kind in (:PassiveCrossbar,:SparseCrossbar,:ProgrammableCrossbar)
        return m(x,zeros(eltype(x),_outwidth(m)))
    end
    m(x)
end

function _composite(kind, params, interfaces, evaluate, build, mode)
    mode in (:functional,:electrical) || throw(ArgumentError("unknown composition mode"))
    m = AnalogBlock(kind, (; params..., interfaces, mode), evaluate; build)
    mode === :functional ? m : compose_electrical(m)
end

"""
    Sequential(stages...; mode=:functional)

Cascade unary functions or blocks. Electrical mode returns a single Amber
design with shared intermediate nodes. Functional mode returns a callable.
"""
function Sequential(stages...; mode=:functional)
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
    _composite(:Sequential,(; stages),interfaces,x -> foldl((y,f)->_apply(f,y),stages; init=x),build,mode)
end

"""
    Parallel(branches...; mode=:functional)

Drive all branches from the same input. Functional evaluation returns a tuple.
Electrical mode shares input nodes and concatenates output terminals.
"""
function Parallel(branches...; mode=:functional)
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
    _composite(:Parallel,(; branches),(; input,output),x->map(f->_apply(f,x),branches),build,mode)
end

"""
    Feedback(forward, return_path; polarity=:negative, atol=1e-9, maxiter=1000)

Close a scalar voltage loop. Functional evaluation iterates from zero until
successive outputs agree. Electrical assembly uses a series controlled source.
"""
function Feedback(forward, return_path; polarity=:negative, atol=1e-9, maxiter=1000)
    polarity in (:positive,:negative) || throw(ArgumentError("unknown polarity"))
    sign = polarity === :positive ? 1 : -1
    function evaluate(x)
        y = zero(x)
        for _ in 1:maxiter
            next = forward(x + sign*return_path(y))
            isapprox(y,next; atol, rtol=0) && return next
            y = next
        end
        error("feedback did not converge")
    end
    function build(b,ins,outs,g,name)
        u,r = _nodes(b,name,2)
        _wire!(forward,b,[u],outs,g,Symbol(name,:_forward))
        _wire!(return_path,b,outs,[r],g,Symbol(name,:_return))
        Amber.add!(b,Amber.voltage_controlled_voltage_source(r,g,u,only(ins); gain=sign); name)
    end
    AnalogBlock(:Feedback,(; forward,return_path,polarity),evaluate; build)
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
            _wire!(branch,b,ins,outs,g,Symbol(name,:_stage))
            Amber.add!(b,Amber.voltage_source(only(ins),only(outs); dc=0.0); name)
        end
    end
    interfaces = (input=Port(:input;quantity=summation),output=Port(:output;quantity=summation))
    AnalogBlock(:Residual,(; branch,summation,interfaces),x->x+branch(x); build)
end

"""
    ArrayBlock(block, shape; shared=true)

Map a scalar block over an array in column-major order. Shared replicas
reuse the same model object. Physical component copies have separate names.
"""
function ArrayBlock(block, shape; shared=true)
    dims = shape isa Integer ? (shape,) : Tuple(shape)
    all(>(0),dims) || throw(ArgumentError("invalid array shape"))
    copies = [shared ? block : deepcopy(block) for _ in 1:prod(dims)]
    function evaluate(x)
        size(x)==dims || throw(DimensionMismatch("array input"))
        reshape(map((m,v)->m(v),copies,vec(x)),dims)
    end
    function build(b,ins,outs,g,name)
        for (i,m) in enumerate(copies)
            _wire!(m,b,[ins[i]],[outs[i]],g,Symbol(name,"_",i))
        end
    end
    AnalogBlock(:ArrayBlock,(; copies,shared,nin=length(copies),nout=length(copies)),evaluate; build)
end

"""
    Network(blocks, connections; ports)

Use named tuples of blocks and matching connections. Each connection is a
pair of input and output net-name tuples. External ports are specified by
`(inputs=..., outputs=...)`. The net :gnd is reserved for ground. Functional
evaluation requires an acyclic graph with one driver per net. Electrical
assembly permits feedback and shared nodes.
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
    function evaluate(x)
        values = _as_channels(x)
        length(values)==length(inputs) || throw(DimensionMismatch("external input"))
        nets = Dict{Symbol,Any}(zip(inputs,values))
        nets[:gnd] = 0
        todo = collect(keys(blocks))
        while !isempty(todo)
            i = findfirst(k->all(n->haskey(nets,n),first(connections[k])),todo)
            isnothing(i) && throw(ArgumentError("cycle or undriven input"))
            key = popat!(todo,i)
            src,dst = connections[key]
            y = _as_channels(isempty(src) ? blocks[key]() : _apply(blocks[key],_one_or_many([nets[n] for n in src])))
            length(y)==length(dst) || throw(DimensionMismatch("block output"))
            for (n,v) in zip(dst,y)
                haskey(nets,n) && throw(ArgumentError("multiple drivers on $n"))
                nets[n] = v
            end
        end
        _one_or_many([nets[k] for k in outputs])
    end
    AnalogBlock(:Network,(; blocks,connections,ports,nin=length(inputs),nout=length(outputs)),evaluate; build)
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

"""Return a callable for independent functional evaluation of a model or sequence."""
compose_functional(m::AnalogBlock) = m.evaluate
compose_functional(ms::Union{Tuple,AbstractVector}) = Sequential(ms...).evaluate
compose_functional(m::CircuitLayer) = x -> _apply(m,x)
