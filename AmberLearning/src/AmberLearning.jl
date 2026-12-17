module AmberLearning

import Amber
import Enzyme
import LuxCore
import Optimisers
import Random
using SHA: sha256

export RCStep, LoadedRC, rc_batch, compile_rc_batch
export RCStateSpace, run_sequence, compile_sequence, sequence_circuit, sequence_gradient
export LocalAccumulator, Transimpedance, SampleHold, AnalogSum, realize
export DenseCrossbar, LinearActivation, TanhActivation, Sequential, Residual
export conductance_parameters, forward, squared_error, software_gradient
export optimizer_state, ideal_update, compile_batch, compile_batch_gradient
export generate_adjoint, audit, simulate_adjoint, AdjointCircuit
export layer_info, layer_parameters, device_origin, observe_layer
export acquire, GradientReadout, SpikeReadout
export calibration_step!, compile_spike_order, spike_overrides
export ReciprocalArray, NudgePort
export PulseWriter, write_verify
export deq_gradient, LiquidCell, liquid_circuit, liquid_gradient
export HopfieldCrossbar, program_memristors, hopfield_predict, equilibrium_step, equilibrium_trace
export QuadratureOscillator, ReciprocalCoupler, PhaseReadout
export oscillatory_conductances, oscillatory_circuit, oscillatory_recall
export parameter_specs, check_drive
export ProgrammableSynapse, LeakyIntegrator, ThresholdReset
export BufferedRC, CoincidenceNeuron, ports, instantiate!
export spike_order_circuit, spike_order_trial

include("software.jl")
include("adjoint.jl")
include("navigation.jl")
include("blocks.jl")
include("rc_batch.jl")
include("state_space.jl")
include("loaded_rc.jl")
include("readout.jl")
include("reciprocal.jl")
include("hopfield.jl")
include("deq.jl")
include("liquid.jl")
include("programming.jl")
include("oscillatory.jl")
include("phase.jl")
include("spiking.jl")
include("acquisition.jl")
include("calibration.jl")
include("contracts.jl")

end
