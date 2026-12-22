"""
Train analog circuits with explicit input and output ports.

Wrap an Amber design or compiled circuit in AmberLayer for DC, small-signal or transient
simulation with CPU derivatives. CircuitLayer accepts a custom
array kernel for circuits with a dedicated simulation model.

Use LuxCore.setup(rng, circuit) to obtain parameters and state. Call
circuit(x, ps, st) for inference. For software training, initialise opt with
Optimisers.setup(rule, ps) and carry both ps and opt returned by train_step
between batches. Use TeacherReference(circuit, teacher) to derive targets from a
fixed model.

For a differential crossbar, measure=amber_gradient simulates gradient
voltages and measure=local_gradient evaluates the ideal equations directly.
Either works with software optimisers or LocalDescent. Supply write=PulseWrite(...)
to model a limited programming rate. A custom writer can return measured
parameters after programming.

Start Julia with --threads=auto for parallel AmberLayer simulations. Columns
of x form one mini-batch. Each optimiser step uses the full batch gradient.

Load Reactant to compile compatible CircuitLayer kernels or an AmberLayer
for inference, reverse differentiation or a whole update.
Pass device arrays of the same shapes and types on subsequent calls.
"""
module AmberLearning

import Amber, Enzyme, LuxCore, Optimisers, Random
import LinearAlgebra

export AnalogBlock, Port
include("analog_block.jl")

export AmberLayer, amber_gradient, CircuitLayer, components, amber_circuit
export TeacherReference, compare_reference, mse, loss_gradient, train_step, LocalDescent, local_gradient, PulseWrite
export compile_inference, compile_gradient, compile_step

"""
    CircuitLayer(simulate, nominal; inputs, outputs, trainable=keys(nominal))

A stateless Lux layer. simulate(x, components) takes a batch with channels
first, samples second and optional time last. Component groups are positive
floating-point arrays in SI units. Only selected groups enter the Lux tree,
as log ratios to nominal values. Each evaluation starts a new experiment.
"""
struct CircuitLayer{F,P,I,O,K} <: LuxCore.AbstractLuxLayer
    simulate::F
    nominal::P
    inputs::I
    outputs::O
    trainable::K
end

function CircuitLayer(simulate, nominal::NamedTuple; inputs, outputs, trainable=keys(nominal))
    for names in (inputs, outputs, trainable)
        names isa Tuple{Vararg{Symbol}} && allunique(names) ||
            throw(ArgumentError("expected a tuple of distinct symbols"))
    end
    (isempty(inputs) || isempty(outputs)) && throw(ArgumentError("missing ports"))
    all(k -> haskey(nominal, k), trainable) || throw(ArgumentError("unknown component"))
    for v in nominal
        v isa AbstractArray{<:AbstractFloat} && !isempty(v) && all(x -> isfinite(x) && x > 0, v) ||
            throw(ArgumentError("expected positive finite component arrays"))
    end
    return CircuitLayer(simulate, map(copy, nominal), inputs, outputs, trainable)
end

LuxCore.initialparameters(::Random.AbstractRNG, m::CircuitLayer) =
    map(zero, NamedTuple{m.trainable}(m.nominal))
LuxCore.initialstates(::Random.AbstractRNG, ::CircuitLayer) = (;)

"""Decode the Lux parameters into all component values, including frozen ones."""
function components(m::CircuitLayer, ps)
    keys(ps) == m.trainable || throw(ArgumentError("incorrect parameter names or order"))
    base = NamedTuple{keys(ps)}(m.nominal)
    adjusted = map(base, ps) do v, p
        size(v) == size(p) || throw(DimensionMismatch("component shape changed"))
        v .* exp.(p)
    end
    return merge(m.nominal, adjusted)
end

function (m::CircuitLayer)(x, ps, st)
    ndims(x) in (2, 3) && !isempty(x) && size(x, 1) == length(m.inputs) ||
        throw(DimensionMismatch("expected input channels × batch [× time]"))
    y = m.simulate(x, components(m, ps))
    size(y, 1) == length(m.outputs) && size(y, 2) == size(x, 2) && ndims(y) >= 2 ||
        throw(DimensionMismatch("expected output channels × batch [× time]"))
    return y, st
end

export Conductance, DifferentialSynapse, Crossbar, PassiveCrossbar, DifferentialCrossbar
export TransconductanceArray, SparseCrossbar, ProgrammableCrossbar, ResistiveMixer, Bias
include("blocks/linear.jl")
include("blocks/differential_crossbar.jl")

export DifferentialPair, Rectifier, SaturatingAmplifier, SoftRectifier, Threshold
export SchmittTrigger, DeadZone, FullWaveRectifier
include("blocks/activations.jl")

export Integrator, LeakyIntegrator, RCBank, RCCascade, Resonator, ResonatorBank
export AnalogStateSpace, DiagonalSSM, CascadeSSM, CoupledSSM, ResonantSSM, NonlinearSSM
export GatedSSM
include("blocks/dynamics.jl")

export AnalogMultiplier, VoltageControlledConductance, GatedIntegrator, SampleAndHold
export AnalogGate
include("blocks/gating.jl")

export AutomaticGainControl, DivisiveNormalization, SoftmaxCurrent, WinnerTakeAll
export LateralInhibition
include("blocks/normalization.jl")

export ResistiveGrid, DiffusionLayer, AnalogConv1D, AnalogConv2D, AnalogPooling
export DifferenceOfGaussians, AnalogGraphLayer
include("blocks/spatial.jl")

export EquilibriumLayer, HopfieldLayer, EnergyBasedLayer, AssociativeMemory
include("blocks/equilibrium.jl")

export IntegrateAndFire, LeakyIntegrateAndFire, AdaptiveLIF, ExcitatorySynapse
export InhibitorySynapse, SynapticFilter, Refractory, SpikeEncoder, SpikeDecoder
include("blocks/spiking.jl")

export Oscillator, CoupledOscillators, PhaseDetector, SynchronizationLayer, Reservoir
export RCReservoir, RLCReservoir, NonlinearReservoir, OscillatorReservoir
include("blocks/oscillators.jl")

export Buffer, Amplifier, Transimpedance, Transconductance, CurrentMirror, VoltageFollower
export LevelShifter, DifferentialEncoder, DifferentialDecoder, CurrentSum, VoltageSum
export Splitter, Clamp, BiasNetwork, PowerRail, Reference
include("blocks/interfaces.jl")

export ThermalNoise
include("blocks/stochastic.jl")

export Sigmoid, SiLU, GLU, SwiGLU, GEGLU, Bilinear, HadamardProduct, MultiplicativeMixer
export RMSNorm, LayerNorm, GroupNorm, ChannelNorm, MeanSubtraction, RMSDetector
export AnalogDivider, SquareRoot, Squarer, DotProduct, CosineSimilarity, OuterProduct
include("blocks/arithmetic.jl")

export WeightedResidual, LayerScale, GatedResidual, Highway, DenseConnectivity, PreNorm
export PostNorm, Concatenate
include("blocks/residual.jl")

export LowRankLinear, DiagonalLinear, BandedLinear, OrthogonalMixer, ButterflyTransform
export HadamardTransform, Permutation, GivensRotation, SkewSymmetricCoupling
include("blocks/structured.jl")

export Downsample, Upsample, InterpolationGrid, AntiAliasingFilter, Decimator
export ChannelProjection, Bottleneck, SkipConnection, FeatureFusion, Pyramid
include("blocks/multiscale.jl")

export Router, TopKCompetition, CurrentSteering, AnalogMultiplexer, AnalogDemultiplexer
export ExpertBank, MixtureOfExperts, BiasGating, PowerGating
include("blocks/routing.jl")

export Clock, PulseGenerator, NonOverlappingClock, Reset, TrackAndHold, SwitchedCapacitor
export ChargeSharing, AnalogRegister, ShiftRegister, MemoryBank, ReadWriteController
export EventDetector
include("blocks/timing.jl")

include("blocks/switched_capacitors.jl")

export DynamicSynapse, PlasticSynapse, HebbianSynapse, OjaSynapse, STDP, EligibilityTrace
export ShortTermDepression, ShortTermFacilitation, MemristiveSynapse, HomeostaticPlasticity
include("blocks/plasticity.jl")

export NoiseSource, ShotNoise, NoiseMixer, StochasticComparator, ProbabilisticBit
export StochasticNeuron, LangevinCell, BoltzmannNetwork, AnnealingControl
include("blocks/probabilistic.jl")

export RecurrentCell, GRUCell, LSTMCell, ForgetGate, UpdateGate, ResetGate, LiquidCell
export LiquidNetwork, ContinuousTimeRNN
include("blocks/recurrent.jl")

export SelectiveSSM, SelectiveReadout, VariableTimeConstant, VariableDamping
export TunableResonator, ComplexSSM, MIMOSSM, LowRankSSM, StateMixer, MultiscaleSSM
include("blocks/selective_dynamics.jl")

export DelayLine, TappedDelayLine, AnalogFIR, AnalogIIR, CausalConv1D, DilatedConv1D
export DepthwiseConv, PointwiseConv, SeparableConv, TemporalConv, FilterBank, Biquad
include("blocks/temporal.jl")

export QuadratureOscillator, IQMixer, IQDemodulator, EnvelopeDetector, PhaseShifter
export AllPassFilter, BandPassBank, SpectralProjection, SpectralMixer, WaveletBank
export LockInAmplifier
include("blocks/spectral.jl")

export TimeEncoding, SinusoidalEncoding, RotaryEmbedding, PhaseEncoding, DelayEncoding
export QuadratureRotation
include("blocks/encoding.jl")

export CapacitorArray, AnalogMemoryCell, OuterProductWriter, MatrixIntegrator, MatrixMemory
export LinearAttention, FastWeightMemory, DeltaRuleMemory, GatedDeltaMemory
include("blocks/associative_memory.jl")

export Correlation, QueryProjection, KeyProjection, ValueProjection, AttentionHead
export LocalAttention, MultiHeadAttention, CrossAttention, KVMemory
include("blocks/attention.jl")

export Sequential, Parallel, Feedback, Residual, ArrayBlock, Network, compose_electrical
export rlc_layer, crossbar_layer
include("composition.jl")

export ports, check_connection, adapters
include("ports.jl")

export realize, map_parameters, compare_realizations
include("fidelity.jl")

export LogUniformTimeConstants, BalancedConductances, ConstantTotalConductance, UnityGain
export CriticalDamping, FrequencySpacing, OperatingPointInit, StableRecurrentInit
include("initialization.jl")

export PositiveValues, ConductanceBounds, PreferredValues, ProgrammingLevels, CurrentBudget
export SupplyLimits, SymmetricCouplings, ProgrammingLimits
include("constraints.jl")

export EnergyPenalty, SettlingTimePenalty, AreaPenalty, SensitivityPenalty
include("regularization.jl")

include("circuits.jl")
include("training.jl")
include("amber_layer.jl")
include("readout.jl")
include("adjoint.jl")
include("events.jl")
include("small_signal.jl")

"""
    compile_inference(model, ps, x)

Compile (ps, x) -> predictions on the current Reactant backend. Pass device
arrays, e.g. Reactant.to_rarray(x), using the same precision for ps and x.

For AmberLayer use a fixed topology and independent source inputs (.dc).
Pass channels × batch for constant drives or channels × batch × steps
for values at BDF1 step ends. Transient outputs include the initial state.
Choose DC or fixed BDF1 from zero with every step saved and voltage/state
probes. Amber.residual_program records native current and charge equations
with the selected SI parameters. Component values, model fields and gains
may be trained, including additive offsets. Equations must use traceable
scalar arithmetic. Custom callbacks cannot branch on a host Bool derived
from an unknown. Use finite transition widths when physically appropriate.

Linear circuits share a dense factorization. Nonlinear circuits use a dense
Jacobian per sample, Enzyme forward derivatives and an implicit adjoint.
A failed Newton solve returns NaN for that column. Check finite predictions
before training. Use threaded CPU simulation for adaptive steps, events,
AC or unsupported devices.
The same limits apply to compile_gradient and compile_step on AmberLayer.
"""
function compile_inference end
"""Compile (ps, x, target) -> (loss, gradient) on the current Reactant backend."""
function compile_gradient end
"""Compile (ps, opt, x, target) -> train_step result for device arrays."""
function compile_step end

end
