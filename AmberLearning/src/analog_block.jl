"""
    AnalogBlock(kind, params, evaluate; build=nothing)

Callable model with nominal SI parameters. The optional electrical builder
receives an Amber builder, input and output node vectors, ground and a name.
A builder must prefix internal node and component names with that name.
"""
struct AnalogBlock{P<:NamedTuple,F,B}
    kind::Symbol
    params::P
    evaluate::F
    build::B
end
AnalogBlock(kind, params, evaluate; build=nothing) = AnalogBlock(kind, params, evaluate, build)
(m::AnalogBlock)(args...; kwargs...) = m.evaluate(args...; kwargs...)

function _wire!(m::AnalogBlock, b, ins, outs, g, name)
    isnothing(m.build) && throw(ArgumentError("$(m.kind) has no electrical realization"))
    m.build(b, ins, outs, g, name)
end
