# Julia 1.13 — aucune dépendance externe
using LinearAlgebra, Printf
const train = collect(range(-1, 1; length=65))
const test = collect(-63:2:63) ./ 64
target(x) = 0.45sinpi(1.4x) + 0.32x^2 - 0.15x
centres(k) = collect(range(-0.9, 0.9; length=k))
function features(x, c, mode; shift=0.0, scale=1.0)
    z = (x .- (c' .+ shift)) ./ (0.32scale)
    a = mode == :tanh ? tanh.(z) : exp.(-z.^2)
    return hcat(ones(length(x)), x, a)
end
fit(A) = (A'A + 1e-5I) \ (A'target.(train))
rmse(y) = norm(y - target.(test))/sqrt(length(test))
@printf("affine %.6f\n", rmse(hcat(ones(length(test)),test)*fit(hcat(ones(length(train)),train))))
for mode in (:tanh, :gauss), k in (3, 5, 9)
    c = centres(k)
    nominal(x) = features(x,c,mode)
    actual(x) = features(x,c,mode;shift=0.04,scale=1.1)
    w = fit(nominal(train))
    v = fit(actual(train))
    @printf("%s %d %.6f %.6f %.6f %.3f\n", mode,k,rmse(nominal(test)*w),
        rmse(actual(test)*w),rmse(actual(test)*v),sum(abs,w[3:end]))
end
# Gradient local de l'arête tanh, ordre amplitude, centre, log-largeur, entrée
edge(a,c,r,x) = a*tanh((x-c)*exp(-r))
p = [0.7, -0.15, log(0.32), 0.21]
a,c,r,x = p
z = (x-c)*exp(-r)
d = a*(1-tanh(z)^2)
g = [tanh(z),-d*exp(-r),-d*z,d*exp(-r)]
fd = [(edge((p+e)...) - edge((p-e)...))/2e-6 for e in eachcol(1e-6I(4))]
@assert maximum(abs,g-fd) < 1e-8
@show maximum(abs,g-fd)
