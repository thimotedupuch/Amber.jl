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

end
