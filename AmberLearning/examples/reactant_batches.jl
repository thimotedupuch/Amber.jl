using AmberLearning
using MLUtils: DataLoader
using Random: Xoshiro
import Lux
import Reactant

Reactant.set_default_backend(isempty(ARGS) ? "cpu" : only(ARGS))
rng = Xoshiro(42)
layer = Lux.Dense(4 => 3, tanh)
ps, st = Lux.setup(rng, layer)
block, p = DenseCrossbar(layer, ps)
inputs = randn(rng, Float32, 4, 128)
batches = DataLoader(inputs; batchsize = 32)
device_p = Reactant.to_rarray(p)
predict = compile_batch(block, device_p, Reactant.to_rarray(first(batches)))

for x in batches
    y = Array(predict(block, device_p, Reactant.to_rarray(x)))
    reference, _ = Lux.apply(layer, x, ps, st)
    @assert y ≈ reference
end
println("Validated ", length(batches), " compiled crossbar batches against Lux.")
