"""
    AnalogBlock(kind, params; build)

A reusable circuit construction recipe. The mandatory builder receives an
Amber builder, vectors of input and output nodes, ground and an instance name.
Use Amber.add! to wire it into a larger design or compose_electrical to finish
a standalone circuit. Blocks do not evaluate signals.
"""
struct AnalogBlock{P<:NamedTuple,B}
    kind::Symbol
    params::P
    build::B
    function AnalogBlock(kind::Symbol, params::NamedTuple; build)
        build isa Function || throw(ArgumentError("$kind requires an electrical builder"))
        new{typeof(params),typeof(build)}(kind,params,build)
    end
end

"""
    Amber.add!(builder, block; inputs, outputs, ground, name)

Wire a block to existing Amber nodes. Provide a distinct instance name for
each occurrence. No extra drives, buffers or loads are inserted.
"""
function Amber.add!(b::Amber.CircuitBuilder, m::AnalogBlock; inputs, outputs, ground, name)
    length(inputs) == _inwidth(m) && length(outputs) == _outwidth(m) ||
        throw(DimensionMismatch("incorrect terminal count for $(m.kind)"))
    m.build(b, collect(inputs), collect(outputs), ground, Symbol(name))
    return outputs
end

_wire!(m::AnalogBlock,b,inputs,outputs,ground,name) =
    Amber.add!(b,m;inputs,outputs,ground,name)
