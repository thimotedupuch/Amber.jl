module AmberLearning

import Amber
import Enzyme
import Optimisers
using SHA: sha256

export DenseCrossbar, LinearActivation, TanhActivation, Sequential, Residual
export conductance_parameters, forward, squared_error, software_gradient
export optimizer_state, ideal_update, compile_batch, compile_batch_gradient
export generate_adjoint, audit, simulate_adjoint, AdjointCircuit
export HopfieldCrossbar, program_memristors, hopfield_predict, equilibrium_step, equilibrium_trace
export oscillatory_conductances, oscillatory_circuit, oscillatory_recall

include("software.jl")
include("adjoint.jl")
include("hopfield.jl")
include("oscillatory.jl")

end
