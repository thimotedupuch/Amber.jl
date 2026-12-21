module AmberLearningReactantExt

import AmberLearning
import Reactant
import Amber
using LinearAlgebra: lu

include("nonlinear_batch.jl")
include("linear_batch.jl")

function AmberLearning.compile_inference(m, ps, x)
    predict(p, input) = first(m(input, p, (;)))
    return Reactant.@compile predict(ps, x)
end

function AmberLearning.compile_gradient(m, ps, x, target)
    differentiate(p, input, y) = AmberLearning.loss_gradient(m, p, input, y)
    return Reactant.@compile differentiate(ps, x, target)
end

function AmberLearning.compile_step(m, ps, opt, x, target)
    update(p, state, input, y) = AmberLearning.train_step(m, p, state, input, y)
    return Reactant.@compile update(ps, opt, x, target)
end

end
