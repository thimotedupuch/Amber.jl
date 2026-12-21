using AmberLearning, Reactant, Test
Reactant.set_default_backend(isempty(ARGS) ? "cpu" : only(ARGS))
m = DifferentialCrossbar(Float32[0.002 0.001], Float32[0.001 0.002])
ps = (; plus=zeros(Float32, 1, 2), minus=zeros(Float32, 1, 2))
x = randn(Float32, 2, 128)
y = randn(Float32, 1, 128)
p, a, b = map(Reactant.to_rarray, (ps, x, y))
predict = compile_inference(m, p, a)
grad = compile_gradient(m, p, a, b)
for input in (x, -x)
    u = Reactant.to_rarray(input)
    @test Array(predict(p, u)) ≈ first(m(input, ps, (;)))
    result = grad(p, u, b)
    ref = local_gradient(m, ps, input, y)
    @test Float32(result.loss) ≈ ref.loss
    @test Array(result.gradient.plus) ≈ ref.gradient.plus
    @test Array(result.gradient.minus) ≈ ref.gradient.minus
end

opt = LocalDescent(0.01f0)
update = compile_step(m, p, opt, a, b)
initial = mse(first(m(x, ps, (;))), y)
function fit(update, p, opt, a, b)
    for _ in 1:10
        result = update(p, opt, a, b)
        p, opt = result.ps, result.opt
    end
    return p
end
trained = fit(update, p, opt, a, b)
@test mse(Array(predict(trained, a)), y) < initial

partial = DifferentialCrossbar(m.nominal.plus, m.nominal.minus; trainable=(:plus,))
selected = (; plus=p.plus)
partial_grad = compile_gradient(partial, selected, a, b)
result = partial_grad(selected, a, b)
@test keys(result.gradient) == (:plus,)
@test Array(result.gradient.plus) ≈ local_gradient(partial, (; plus=ps.plus), x, y).gradient.plus

include("linear_batch.jl")
include("nonlinear_batch.jl")
include("transistors.jl")
include("feedback.jl")
include("storage.jl")
include("amplifier.jl")
include("charge_mos.jl")
