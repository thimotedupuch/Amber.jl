module AmberLearningReactantExt

import AmberLearning
import Reactant

function AmberLearning.compile_batch(block::AmberLearning.LearningBlock, parameters, inputs)
    AmberLearning._check_batch(block, parameters, inputs)
    return Reactant.@compile AmberLearning._forward(block, parameters, inputs)
end

function AmberLearning.compile_batch_gradient(block::AmberLearning.LearningBlock, parameters, inputs, targets)
    AmberLearning._check_batch(block, parameters, inputs)
    AmberLearning._check_targets(block, inputs, targets)
    return Reactant.@compile AmberLearning._software_gradient(block, parameters, inputs, targets)
end

function _device_stage(inputs, weight)
    output = similar(inputs)
    state = zero(inputs[:, :, 1])
    Reactant.@trace for t in 1:size(inputs, 3)
        state = state .+ weight .* (inputs[:, :, t] .- state)
        output[:, :, t] = state
    end
    return output
end

function AmberLearning.compile_rc_batch(block::AmberLearning.BufferedRC, dt::Real, inputs, scales)
    step = AmberLearning._check_rc_batch(block, dt, inputs, scales)
    stages = block.stages
    ratio = eltype(inputs)(step)
    run(x, s) = AmberLearning._rc_batch(_device_stage, stages, ratio, x, s)
    return Reactant.@compile run(inputs, scales)
end

function _device_loaded_loop(inputs, h, m11, m12, m22)
    output = similar(inputs, size(inputs, 1), length(h), size(inputs, 2))
    v1 = zero(output[:, :, 1])
    v2 = zero(v1)
    Reactant.@trace for t in 1:size(inputs, 2)
        v1, v2 = AmberLearning._loaded_step(v1, v2, inputs[:, t], h, m11, m12, m22)
        output[:, :, t] = v2
    end
    return output
end

"""Compile the coupled two-node simulation for fixed device array shapes and types."""
function AmberLearning.compile_rc_batch(block::AmberLearning.LoadedRC, dt::Real, inputs, scales)
    T = eltype(inputs)
    ratio = T(AmberLearning._check_rc_batch(block, dt, inputs, scales))
    loading = T(block.resistance / block.load)
    run(x, s) = AmberLearning._loaded_batch(_device_loaded_loop, ratio, loading, x, s)
    return Reactant.@compile run(inputs, scales)
end

end
