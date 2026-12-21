# Record scalar operations while executing the ordinary residual-only assembly.
# Nodes exist only on the host. A program contains no pointers to circuit data.
mutable struct _Signal <: Real
    op::Symbol
    args::Tuple
end
_signal(x::_Signal) = x
_signal(x::Real) = _Signal(:constant,(Float64(x),))
Base.convert(::Type{_Signal}, x::Real) = _signal(x)
Base.zero(::Type{_Signal}) = _signal(0)
Base.one(::Type{_Signal}) = _signal(1)
const _SignalLiteral = Union{Float16,Float32,Float64,Integer,Rational,AbstractIrrational}
for op in (:+, :-, :*, :/, :max, :min)
    @eval begin
        Base.$op(a::_Signal,b::_Signal) = _Signal($(QuoteNode(op)),(a,b))
        Base.$op(a::_Signal,b::_SignalLiteral) = Base.$op(a,_signal(b))
        Base.$op(a::_SignalLiteral,b::_Signal) = Base.$op(_signal(a),b)
    end
end
for op in (:-,:abs,:sign,:sqrt,:exp,:expm1,:log,:log1p,:tanh,:sin,:cos,:sinh,:cosh,:atan,:inv)
    @eval Base.$op(a::_Signal) = _Signal($(QuoteNode(op)),(a,))
end
Base.:^(a::_Signal,b::Union{Float16,Float32,Float64}) = _Signal(:^,(a,_signal(b)))
Base.:^(a::_Signal,b::Integer) = _Signal(:^,(a,_signal(b)))
Base.clamp(x::_Signal,lo,hi) = min(max(x,lo),hi)

# Number nodes in topological order, discarding unused tangent operations.
function _program(roots)
    code = Tuple[]
    ids = IdDict{_Signal,Int}()
    function visit(node)
        haskey(ids,node) && return ids[node]
        args = map(x -> x isa _Signal ? visit(x) : x, node.args)
        push!(code,(node.op,args...))
        return ids[node] = length(code)
    end
    outputs = Tuple(visit(x) for x in roots)
    return Val((Tuple(code),outputs))
end

# Emit a straight-line array kernel. Each scalar becomes a row of experiments.
# All opcodes come from the closed set of scalar overloads above.
@generated function evaluate_residual(::Val{P}, z, p, time) where P
    code, outputs = P
    body = Expr(:block)
    slots = [gensym() for _ in code]
    for (i,inst) in enumerate(code)
        op, args = first(inst), Base.tail(inst)
        value = if op === :constant
            :(oftype(time, $(only(args))))
        elseif op === :time
            :time
        elseif op === :state
            j = only(args)
            :(z[$j:$j,:])
        elseif op === :parameter
            j = only(args)
            :(p[$j:$j,:])
        else
            Expr(:call,:broadcast,GlobalRef(Base,op),(slots[j] for j in args)...)
        end
        push!(body.args,:($(slots[i]) = $value))
    end
    push!(body.args,:(out = zero(z)))
    for (i,j) in enumerate(outputs)
        push!(body.args,:(out[$i:$i,:] .= $(slots[j])))
    end
    push!(body.args,:out)
    return body
end

function _program_parameters(p, fields)
    for (k,v) in fields
        patch = NamedTuple{(k,)}((v,))
        if hasproperty(p,k)
            p = merge(p,patch)
        else
            model = p.model
            data = merge(model_parameters(model),patch)
            p = merge(p,(; model=Base.typename(typeof(model)).wrapper(data)))
        end
    end
    return p
end
function _program_batch(b::PrimitiveBatch{K,N}, params) where {K,N}
    return PrimitiveBatch{K,N,eltype(params)}(b.terminals,params,b.residual_slots,
        b.jacobian_slots,b.branch_unknowns,b.control_unknowns,b.state_unknowns,b.locators)
end
function _program_batch(b::ResistorBatch, params)
    return ResistorBatch(b.p,b.n,[inv(p.value) for p in params],params,
        b.residual_slots,b.jacobian_slots,b.locators)
end

"""
    residual_program(cc, paths; temperature=300.0, transient=true)

Record the native current and charge equations of a compiled circuit.
Call evaluate_residual(program.f, z, p, t) or use program.q for storage.
Rows of z are unknowns, columns independent experiments. Rows of p are
physical SI values in paths order, shared across columns or per experiment.
Device equations must use traceable scalar arithmetic. Use smooth physical
switch models for finite transitions. Discrete events require the CPU solver.
"""
function residual_program(cc, paths; temperature=300.0, transient=true)
    fields = Dict{ParameterLocation,_Signal}()
    for (k,path) in enumerate(paths)
        h = parameter_handle(cc,path)
        for (i,devices) in h.locations, j in devices
            loc = ParameterLocation(i,j,h.selector[4])
            haskey(fields,loc) && throw(ArgumentError("overlapping parameter paths"))
            fields[loc] = _Signal(:parameter,(k,))
        end
    end
    graph = cc.parameters.dependency_graph
    for i in graph.order
        rule = graph.rules[i]
        haskey(fields,rule.source) || continue
        fields[rule.target] = _derived_expression(rule.specification,fields[rule.source])
    end
    z = [_Signal(:state,(i,)) for i in 1:cc.n]
    t = _Signal(:time,())
    skip = (; nzval=nothing)
    sink = (; residual=zero(z),storage=zero(z),jacobian=skip,storage_jacobian=skip,
        static_only=true)
    patches = Dict{Tuple{Int,Int},Vector{Pair{Symbol,_Signal}}}()
    for (loc,v) in fields
        push!(get!(patches,(loc.batch,loc.device),Pair{Symbol,_Signal}[]),loc.field=>v)
    end
    for (i,b) in enumerate(cc.parameters.batches)
        params = Any[_program_parameters(p,get(patches,(i,j),()))
                    for (j,p) in enumerate(b.parameters)]
        batch = _program_batch(b,params)
        _assemble_batch!(sink,batch,z,zero(z),t,0.0,transient ? :time : :dc,1.0,temperature)
        transient && _storage_batch!(sink,batch,z,temperature)
    end
    return (; f=_program(sink.residual),q=_program(sink.storage))
end

# Comparisons must stay dynamic across columns. Never select one path at
# recording time based on a nominal voltage or an arbitrary smoothing width.
_select_positive(x::_Signal,a,b) =
    _Signal(:ifelse,(_Signal(:<,(_signal(0),x)),_signal(a),_signal(b)))
_mos_converged(::_Signal) = false
_switch_conductance(::Union{EventSwitch,VoltageControlledSwitch},::_Signal) =
    throw(ArgumentError("ideal switch events require CPU simulation or an explicit SmoothSwitch transition"))
_structural_zero(::_Signal) = false
