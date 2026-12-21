function mse(y, target)
    size(y) == size(target) || throw(DimensionMismatch("target shape differs from prediction"))
    return sum(abs2, y .- target) / length(y)
end

_objective(m, ps, x, target, loss) = loss(first(m(x, ps, (;))), target)

"""Reverse-mode Enzyme derivative of a scalar loss in log coordinates."""
function loss_gradient(m, ps, x, target, loss=mse)
    gradient = Enzyme.make_zero(ps)
    # Frozen and active arrays can share a component tuple.
    mode = length(ps) == length(m.nominal) ? Enzyme.ReverseWithPrimal :
        Enzyme.set_runtime_activity(Enzyme.ReverseWithPrimal)
    _, value = Enzyme.autodiff(mode, Enzyme.Const(_objective),
        Enzyme.Active, Enzyme.Const(m), Enzyme.Duplicated(ps, gradient),
        Enzyme.Const(x), Enzyme.Const(target), Enzyme.Const(loss))
    return (; loss=value, gradient)
end

"""Model local error × input multipliers and integration over a batch for MSE."""
function local_gradient(m::CircuitLayer{<:DifferentialCrossbarKernel}, ps, x, target)
    y = first(m(x, ps, (;)))
    loss = mse(y, target)
    g = (2 * m.simulate.resistance / length(y)) .* ((y .- target) * transpose(x))
    p = components(m, ps)
    gradient = (; plus=g .* p.plus, minus=.-g .* p.minus)
    return (; loss, gradient=NamedTuple{keys(ps)}(gradient))
end

"""Ideal local integrator with gain eta, acting on the measured log gradients."""
struct LocalDescent{T}
    eta::T
    function LocalDescent(eta::Real)
        isfinite(eta) && eta > 0 || throw(ArgumentError("invalid descent gain"))
        new{typeof(eta)}(eta)
    end
end

_propose(opt, ps, g) = Optimisers.update(opt, ps, g)
_propose(opt::LocalDescent, ps, g) = opt, map((p, d) -> p .- opt.eta .* d, ps, g)

"""One bounded write pulse per step, with saturation at log-ratio ±limit."""
struct PulseWrite{T}
    step::T
    limit::T
    function PulseWrite(step::Real, limit::Real)
        all(v -> isfinite(v) && v > 0, (step, limit)) || throw(ArgumentError("invalid pulse"))
        new{promote_type(typeof(step), typeof(limit))}(step, limit)
    end
end

function (w::PulseWrite)(old, requested)
    return map(old, requested) do p, q
        step, limit = eltype(p)(w.step), eltype(p)(w.limit)
        clamp.(p .+ clamp.(q .- p, -step, step), -limit, limit)
    end
end

_ideal(old, requested) = requested

"""
    train_step(m, ps, opt, x, target; measure=loss_gradient, write=_ideal)

Return the new parameters, optimiser state and pre-update loss. Supply
measure(m, ps, x, target) for measured gradients and write(old, requested)
for device readback. Both operate in the selected log coordinates.
"""
function train_step(m, ps, opt, x, target; measure=loss_gradient, write=_ideal)
    result = measure(m, ps, x, target)
    next, requested = _propose(opt, ps, result.gradient)
    return (; ps=write(ps, requested), opt=next, loss=result.loss)
end

"""Associate a circuit with a fixed teacher x -> target, evaluated outside AD."""
struct TeacherReference{M,F}
    circuit::M
    teacher::F
end

function TeacherReference(circuit, teacher, ps, st)
    return TeacherReference(circuit, x -> first(teacher(x, ps, st)))
end

function compare_reference(ref::TeacherReference, ps, x)
    target = ref.teacher(x)
    prediction = first(ref.circuit(x, ps, (;)))
    return (; prediction, target, loss=mse(prediction, target))
end

train_step(ref::TeacherReference, ps, opt, x; kwargs...) =
    train_step(ref.circuit, ps, opt, x, ref.teacher(x); kwargs...)
