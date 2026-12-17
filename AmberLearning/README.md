# AmberLearning

AmberLearning connects trainable neural models to analog circuits in Julia.
Use Lux to compose supported layers, Enzyme to differentiate the ideal model
and Reactant to run batches in parallel. Amber simulates the electrical
network, including the signals used to form gradients at individual cells.

| Goal | Start here |
|---|---|
| Map a Lux network to conductances and inspect a device | [Lux and audited circuits](#from-a-lux-model-to-an-audited-circuit) |
| Run sequences in parallel and carry state between chunks | [State-space sequences](#state-space-sequences) |
| Measure gradients inside a simulated circuit | [Local gradients](#local-gradients) |
| Calibrate a device from measurements | [Calibration](#stateful-simulation-and-measurement-based-calibration) |
| Connect reusable components to an Amber circuit | [Circuit blocks](#circuit-blocks-and-experiments) |

The French research guide [Apprendre dans le circuit](../docs/analogique/analogique.pdf)
covers electrical interfaces, learning rules and physical implementations of
Kolmogorov–Arnold networks. The shared-basis implicit KAN and the two-phase
implicit crossbar are design proposals. The [Typst source](../docs/analogique/analogique.typ)
and [standalone Julia basis comparison](../docs/analogique/banc.jl) accompany
the guide. See the [roadmap](ROADMAP.fr.md) for the status of each research direction.

From the repository root, install and test with Julia 1.11 or later:

```sh
julia --project=AmberLearning -e 'using Pkg; Pkg.instantiate(); Pkg.test()'
julia --project=AmberLearning AmberLearning/examples/adjoint_mlp.jl
```

With Julia 1.10.8, register the local Amber path first with
`Pkg.develop(path="Amber")` from the repository root in the AmberLearning project.

## Software model and training

A differential pair of nonnegative conductances represents each weight. With
transresistance `R` in ohms and conductances in siemens,
`W = R * (G⁺ - G⁻)`. An optional last column is driven by a 1 V reference.
`conductance_parameters` converts floating-point weights into this physical
parameter tree. An optional common conductance floor contributes loading in
the circuit model.

```julia
using AmberLearning, Optimisers

model = Sequential(
    DenseCrossbar(2, 2; bias=true),
    DenseCrossbar(2, 1; activation=LinearActivation()),
)
p = conductance_parameters(model, (
    Float32[0.2 -0.3 0.1; -0.1 0.4 -0.2],
    Float32[0.6 -0.25],
))
x = Float32[0.5 -0.3; -0.2 0.7]    # samples are columns
targets = Float32[0.7 -0.1]

prediction = forward(model, p, x)
step = software_gradient(model, p, x, targets)
state = optimizer_state(Descent(1f-7), p)
state, p = ideal_update(state, p, step.gradient)
```

`software_gradient` differentiates the half-squared error averaged across
samples. `ideal_update` applies the configured Optimisers.jl rule to the
conductances and projects them to nonnegative values. Its learning rate acts
in conductance coordinates. Replace the projection or the update by modelling
a particular programming mechanism when studying hardware training.

### Reactant batches

The examples environment includes Reactant, Lux and MLUtils. Run a Lux
dense layer as an ideal differential crossbar on four fixed-size batches,
reusing one Reactant compilation. Append `cuda` to the second command for GPU execution.

```sh
julia --project=AmberLearning/examples -e 'using Pkg; Pkg.instantiate()'
julia --project=AmberLearning/examples AmberLearning/examples/reactant_batches.jl
```

Loading Lux enables `block, p = DenseCrossbar(layer, ps)` for `Lux.Dense`
with `identity` or `tanh` and an optional bias. The standard package tests
exercise both the Lux mapping and Reactant CPU forward and gradient paths.

Install Reactant in the application environment alongside AmberLearning. For
example, from the repository root with a fresh environment:

```julia
using Pkg
Pkg.develop([PackageSpec(path="Amber"), PackageSpec(path="AmberLearning")])
Pkg.add("Reactant")
```

```julia
using Reactant
Reactant.set_default_backend("cuda") # use "cpu" for a host run

device_p, device_x, device_targets = map(Reactant.to_rarray, (p, x, targets))
predict = compile_batch(model, device_p, device_x)
differentiate = compile_batch_gradient(model, device_p, device_x, device_targets)
device_prediction = predict(model, device_p, device_x)
device_step = differentiate(model, device_p, device_x, device_targets)
```

Reuse the compiled functions with the same model configuration, array shapes,
types and backend. Convert results with `Array` for host arrays or with the
appropriate scalar constructor for the loss. Reactant compiles the ideal
batched model and its Enzyme gradient. The Amber MNA transient uses the CPU.
Run `julia --project=<environment> AmberLearning/test/reactant.jl [cpu|cuda]`
to compare compiled results with the software reference.
[Reactant automatic differentiation](https://enzymead.github.io/Reactant.jl/stable/tutorials/automatic-differentiation)
· [Enzyme Julia documentation](https://enzymead.github.io/Enzyme.jl/stable/)

## From a Lux model to an audited circuit

Load Lux in the [examples environment](examples/Project.toml). The optional
extension accepts nested `Lux.Chain`, additive `Lux.SkipConnection` and
`Lux.Dense` with `identity` or `tanh`. Unsupported layers report their path.

```julia
using AmberLearning, Random
import Lux

model = Lux.Chain(; hidden = Lux.SkipConnection(Lux.Dense(2 => 2, tanh), +),
    readout = Lux.Dense(2 => 1))
ps, st = Lux.setup(Xoshiro(41), model)
block, p = realize(model, ps; floor = 1f-6)
x = Float32[0.2; -0.3;;]
@assert forward(block, p, x) ≈ first(Lux.apply(model, x, ps, st))
circuit = generate_adjoint(block, p, vec(x); target = [0.1])
@assert audit(circuit).valid
```

Use the same path to inspect the mapped parameter tree, the audited devices
and the transient. Repeated anonymous layers require a one-based physical
index. Bias occupies the final column when enabled.

```julia
path = "model.hidden.layers"
info = layer_info(circuit, path)
cell = info.devices.gplus[1, 2]
@assert device_origin(circuit, cell).path == Symbol(path)
pair = layer_parameters(circuit, p, path)
trial = simulate_adjoint(circuit)
gradient = layer_parameters(circuit, trial.gradient, path)
signals = observe_layer(circuit, trial, path)
```

The signals include forward column voltages, differential preactivations and
reverse deltas. The parameter selector returns references into the supplied
tree. Regenerate the circuit after changing conductances.

The layers supported by `realize` are stateless. The mapping creates a new conductance
tree in traversal order. The audit receipt pairs each entry of
`layer_paths` with the same index in `conductance_devices`. Updating the tree does not mutate Lux parameters.
The [depth experiment](examples/adjoint_depth.jl) compares Enzyme,
electrical gradients and centered differences of the simulated loss.
A small run from the repository root is

```sh
julia --project=AmberLearning -e 'include("AmberLearning/examples/adjoint_depth.jl"); depth_sweep(widths=(2,), depths=(1,2), phases=(1e-4,), samples=1, directions=1)'
```

Pass `solver = (; max_step = 5e-7)` to refine integration. The default
sweep is much larger. Use `switches` (Ω), `limits` (V) and `csv` to vary
routing resistance and TIA saturation separately. Pass `levels = 256` for
a single adjacent-level write on a feasible cell. Each continuous direction and step requires two new circuit
runs per sample. Writes here are continuous, with a bounded step.

## State-space sequences

`RCStateSpace` models independent low-pass modes driven by one input,
with a signed linear readout. Time constants and sample durations are in
seconds. Each row of the input matrix is an independent sequence. Each
column holds a constant input for one interval.

```julia
using AmberLearning

bank = RCStateSpace([1e-3, 3e-3], [0.8, -0.2])
dt = 1e-3
x = Float32[0.2 -0.3 0.1; -0.5 0 0.1]
a = run_sequence(bank, dt, x)
b = run_sequence(bank, dt, x; state = a.state)
whole = run_sequence(bank, dt, hcat(x, x))
@assert hcat(a.output, b.output) ≈ whole.output
```

For parallel execution, run both snippets in the
[examples environment](examples/Project.toml). The compiled function accepts
new inputs and initial states with the same shapes and types. Recompile
when the time constants, weights or sampling interval change.

```julia
import Reactant
Reactant.set_default_backend("cpu")
u, initial = map(Reactant.to_rarray, (x, zeros(Float32, 2, size(x, 1))))
predict = compile_sequence(bank, dt, u, initial)
first_chunk = predict(u, initial)
second_chunk = predict(u, first_chunk.state)
@assert Array(second_chunk.output) ≈ b.output
```

The state has one row per mode and one column per sequence. Reuse the
initial state for unrelated examples. The reduced model samples the exact
response at the end of each hold. A physical loss accumulator also sees
the trajectory **between** samples.

## Local gradients

The following Amber simulations return gradients without applying an
optimizer or programming weights. Each transient starts discharged.

```julia
using AmberLearning

stimulus = [0.2, -0.3, 0.1]
target = [0.0, 0.1, -0.1]
bank = RCStateSpace([1e-3, 3e-3], [0.8, -0.2])
rc = sequence_gradient(bank, stimulus, target, 1e-3; substeps = 400)
rc.gradient.weights, rc.gradient.logtau

cell = LiquidCell(leak = 0.6, gain = 1.2, feedback = 0.8)
liquid = liquid_gradient(cell, [1.0, -2.0, 0.5], [0.2, 0.1, 0.4]; duration = 0.5)
liquid.gradient.leak, liquid.gradient.gain, liquid.gradient.feedback

net = HopfieldCrossbar(1, (2, 2), 2; centered = true, probes = [9, 2])
eq = deq_gradient(net, [0.4], [0.14, -0.07])
@assert eq.cells == [9, 2]
```

| Model | Objective and gradient convention |
|---|---|
| [RC bank](Sequences.fr.md) | Time average of half the squared error. Divide each log-time gradient by its time constant to obtain the derivative per second. |
| [Liquid Neural ODE](Liquid.fr.md) | Integral of squared error. Julia encodes the sigmoid gate. The circuit integrates the state and forward sensitivities. |
| [Reciprocal DEQ](DEQ.fr.md) | Half squared error at equilibrium. The zero-frequency small-signal response of local squarers gives derivatives in probe order with respect to normalized conductances. |

For the DEQ, divide by `net.reference_conductance` for derivatives per siemens.
Pass `diagnostics = true` to reconstruct the complete gradient independently
from internal node voltages. This method relies on reciprocity and an ideal
small-signal analysis. A physical demodulator and its measurement noise
remain to be modeled.

## Stateful simulation and measurement-based calibration

`RCStep(BufferedRC(), dt)` is a LuxCore layer for a single time step.
It accepts feature × batch matrices and can be inserted directly into
`Lux.Chain`. Keep the returned state for the next sample. Restore the initial
state between independent sequences. This reduced model uses fixed component
values. Use `compile_rc_batch` for full trajectories with device variation.

`calibration_step!(program!, measure, rng, levels, lower, upper)` runs a
bounded SPSA update using only two scalar costs. The programmer receives
a phase and a tuple of levels. The measurement callback reads the current
device on the same stimulus for both probes. Set `cost` for structured
observations, pass the next `step` and returned `levels` to continue, or use
`method = :random` for a matched baseline. A successful step issues four
commands including restoration and commit. Pass `readback` to extract measured levels from a programming receipt.
SPSA uses their actual separation and rejects coincident probes. The result
distinguishes the proposed `requested` levels from the committed `levels`.

For a Hopfield array, use
`calibration_step!(device, writer, measure, rng, levels; cells, perturbation, gain)`.
Here `device = Ref(network)`, `writer` is a `PulseWriter`, and `measure()`
acquires the objective on the current `device[]`. Supply the initial readings
and perturbation in siemens, with levels ordered like the selected cell
indices. Unselected cells receive no read or write commands. The receipt
reports pulse and read counts, including the restoration command. Verification
uses rounded, potentially noisy readings. A failed command aborts the update.
Inspect the array before retrying because restoration can also exhaust its
pulse budget.

`compile_spike_order` retains the paths of both instantiated neurons.
`spike_overrides(detector, levels)` converts four conductances in siemens
into overrides accepted by `spike_order_trial`.

## Circuit blocks and experiments

Use `ports(block)` to inspect connections and `instantiate!(builder, block;
name, ...)` to allocate independent components. The same stamps implement
the audited adjoint and the standalone readout blocks. See the [loaded
circuit test](test/readout.jl) for a complete wiring example.

| Block | Connections besides ground | Electrical behavior |
| --- | --- | --- |
| `Transimpedance(R)` | `input` | Zero-volt clamp, output in V for input current × R in Ω |
| `SampleHold()` | `input`, `clock` | 10 nF storage, 100 Ω on resistance, buffered output |
| `AnalogSum()` | `left`, `right` | Series source, left input carries the load current |
| `QuadratureOscillator()` | `unity` (1 V), initial `phase` in radians | Exposes x and y capacitor nodes |
| `ReciprocalCoupler(g)` | `left`, `right` quadrature pairs | Bidirectional, signed g in S, ideal transformer for negative g |
| `PhaseReadout()` | `signal`, `reference` quadrature pairs | Dot product scaled by both amplitudes, no normalization |

Run these experiments from the repository root.

```sh
julia --project=AmberLearning/examples AmberLearning/examples/rc_batch.jl
julia --project=AmberLearning AmberLearning/examples/spike_training.jl
julia --project=AmberLearning AmberLearning/examples/spike_assignment.jl
julia --project=AmberLearning AmberLearning/examples/spike_sweep.jl
julia --project=AmberLearning AmberLearning/examples/profile_trials.jl
julia --project=AmberLearning AmberLearning/examples/hopfield_iris.jl --pulsed 1
julia --project=AmberLearning AmberLearning/examples/phase_pair.jl
julia --project=AmberLearning AmberLearning/examples/temporal_memory.jl
```

- **Reactant trajectories.** `compile_rc_batch(block, dt, x, scales)` compiles
  a backward Euler simulation of a discharged `BufferedRC`. Rows of `x` are
  stimuli sampled at step ends. Positive `scales` multiply the nominal RC
  constant. The returned callable takes device arrays of the same shapes and
  types and returns volts indexed by stimulus, component variation and time.
  The time loop is sequential. This reduced model assumes ideal buffers.
  The example reports transfers, compilation and execution separately.
- **Spike calibration.** SPSA tunes four synaptic conductances from simulated
  membrane peaks. Compare against hand tuning, frozen weights and random
  search on paired AB/BA trials with unseen gaps and component draws.
  Scores distinguish peak order from spike decisions. Counts are attempted
  writes to ideal cells. The direction-selective wiring is fixed.
  The separate assignment experiment connects both neurons to the same
  two direct and two delayed paths. Paired perturbations select conductance
  contrasts using supervised peak margins, with a fixed total per path type.
  The output labels are randomly assigned. Tests reverse the assignment.
  The sweep repeats three training steps with and without a 40 mV penalty
  per invalid decision, over seeds 41–43, exporting CSV. The profiling
  example measures construction, compilation, programming, solving, readout
  and CSV encoding separately. Its first iteration includes Julia compilation.
- **Pulse programming.** `write_verify(PulseWriter(), network, targets)`
  returns a new Hopfield network and per-cell counts, signed normalized
  durations, clipping flags and convergence. The default writer assumes
  ideal readback, retention and selectable fractional pulse widths. It
  models neither switching physics nor energy. Iris starts with ideal
  programming and reports subsequent training writes separately.
- **Phase and temporal memory.** The pair experiment measures analog
  correlation under signed coupling. The memory experiment fits ridge
  readouts on independent training streams and tests delayed bit recovery
  on unseen streams. The parity task predicts XOR of the current and delayed
  bits, using a fixed 0.3 offset before each nonlinear limiter to break odd
  symmetry. All readouts include an intercept. Compare an instantaneous baseline, a linear RC
  cascade and two six-state nonlinear reduced models with equal total RC
  time constants. Only the readout is trained.

## Learning inside one transient

```sh
julia --project=AmberLearning AmberLearning/examples/local_learning.jl
```

[The two-cell example](examples/local_learning.jl) drives a single output
from opposite 0.4 V rails. Two sample-and-hold blocks per cell store the
squared terminal drop before and during the nudge. A gated transconductor
integrates the free value minus the nudged value onto the cell's state
capacitor. Its voltage directly controls a smooth 5–35 kΩ resistor.
During writing, the two samples are held, so the evolving resistance
does not alter the correction until the next trial. The host generates
clocks and a fixed target, then measures the trace after six cycles.
No correction matrix is read or programmed between cycles.

This is a volatile behavioral model with ideal multipliers, sources and
buffers. A shunt discharges each state capacitor over time. The exercise
tests tracking of one fixed target and its opposite polarity. It does
not measure generalization, nonvolatile retention or total system energy.

## Layered equilibrium propagation and local measurements

```julia
using AmberLearning

net = HopfieldCrossbar(1, (2, 2), 1; beta = 0.03, centered = true,
    probes = 1:14, accumulate = true)
result = acquire(GradientReadout(); diagnostics = true) do
    equilibrium_trace(net, [0.35], [0.14]; initial = :discharged)
end
obs = result.observation
request = net.conductances .- net.reference_conductance .* obs.gradient
receipt = write_verify(PulseWriter(), net, request)
```

A tuple of widths selects a strictly layered graph with reciprocal connections
between neighbors. An integer preserves the original extra input-to-output
connections. Each conductance contributes `g*(vi-vj)^2/2` to the energy.
Positive shunts and monotone diodes keep the free-node Hessian positive
even in the negative phase when `beta < 1`. The bound assumes the ideal
reciprocal model. [The deep EP experiment](examples/deep_equilibrium.jl)
compares both estimators with centered finite differences of the free loss,
holding total duration and integration step count equal. The
[reference CSV](examples/results/deep_equilibrium.csv) records three seeds,
two nudge strengths, two durations and two measurement noise levels.
Errors are relative L2 norms within each group of connections.

With `accumulate=true`, one gated transconductor and capacitor per probe
integrate its local signal over the last quarter of the last phase. A
reference capacitor integrates the clock for calibration. The stored signals
are available in `result.diagnostics.stored`. Julia still reads the updates
and programs the cells. The capacitors start afresh on each trial.

The shared `acquire` wrapper hides the raw trial by default. Pass only
`result.observation` to the learning rule. `GradientReadout()` copies the
output and gradient. `SpikeReadout(stop)` reads membrane peaks through
`stop` seconds and the full-trial spike decision. Custom instruments extend
`AmberLearning.measure(readout, trial)`.

### Nonideal programming

`PulseWriter(read_noise = 1, write_noise = 0.15)` models one level RMS
read noise and 15% fractional pulse scatter. Pass fixed per-cell `gains`
to `write_verify` to model fabrication mismatch. Reuse an explicit Julia RNG
for reproducible trials. A Boolean `selected` mask leaves inactive cells
untouched, with missing readback. `verified` reflects the last measured
level. `converged` is a simulator diagnostic for the true cell state.
Iris uses the measured levels for subsequent requests. The `--noisy`
preset also draws fixed gains uniformly from 0.9 to 1.1.

```sh
julia --project=AmberLearning AmberLearning/examples/hopfield_iris.jl --noisy 1
julia --project=AmberLearning AmberLearning/examples/hopfield_iris.jl --accumulate --pulsed 1
julia --project=AmberLearning AmberLearning/examples/deep_equilibrium.jl
```

### Block composition and electrical limits

A `CoincidenceNeuron` consists of two `ProgrammableSynapse` instances, a
`LeakyIntegrator` and a `ThresholdReset`. Its returned `parameters` contain
the two Amber programming paths. Use `parameter_specs(block)` for the
declared programmable values and units. `ReciprocalArray(G)` connects
each left and right terminal pair using `G[i,j]` siemens. `NudgePort`
implements the switched or signed output load. `LocalAccumulator` stores a
gated voltage integral.

```julia
check_drive(BufferedRC(), LoadedRC(); swing = (0., 1.), accepted = (0., 1.),
    max_current = 3e-6)
```

This optional DC check uses declared ranges, a grounded load reference
and the known load models. It cannot certify dynamic drive or settling.
`LoadedRC` uses two passive sections and a resistive load. Its Reactant
model solves the coupled two-node equations at each step. The variation
axis scales both capacitances, and the voltage source is ideal.

### Further experiments

```sh
julia --project=AmberLearning/examples AmberLearning/examples/loaded_rc.jl
julia --project=AmberLearning AmberLearning/examples/signal_codes.jl
julia --project=AmberLearning AmberLearning/examples/phase_learning.jl
```

The signal experiments compare a four-resonator bank against a DFT with
the same acquisition time, and inject equal charge with one or four pulses.
Julia computes the RMS envelopes. Phase learning fits a ridge readout on
measured phase cosines and adjusts a reciprocal coupling by two-sided
perturbations. Test cues have unseen phase errors.

## In-circuit pullback

```julia
circuit = generate_adjoint(model, p, x[:, 1]; target=targets[:, 1])
receipt = audit(circuit)
result = simulate_adjoint(circuit)

result.output
result.input_cotangent
result.gradient
result.trace
```

The generated controller exposes input voltages, the phase and sampling
clocks, and the optional bias reference. Pass either `target` to compute the
output error using a controlled source on the held output, or `cotangent` to
inject an externally supplied output cotangent. Each circuit covers one
sample. An ideal update on the returned gradient can be applied and the
circuit regenerated with the new conductance settings, as in the
[MLP example](examples/adjoint_mlp.jl). Programming pulses and analog
optimisers are outside this model.

During forward evaluation, the column terminals receive the inputs. Row
currents pass through transimpedance stages. Sample-and-hold subcircuits retain
the input and activation voltages before the forward routing opens. The
reverse phase drives each differential row pair from the same signed local
cotangent with opposite polarities and reads the columns through the same
bank of transimpedance stages. The tanh rule uses the held output to construct
`1 - y²` using an ideal multiplier. Further multipliers compute the local
conductance gradients. The cotangents are finite-amplitude reverse signals.
The default circuit uses finite switch resistances and ideal controlled-source
models for amplifiers, the limiter and multipliers, so its outputs approximate
the ideal array model. Numerical and voltage ranges depend on conductances,
transresistance and the phase duration.

`audit` checks a digest covering the serialized generated netlist and readout schedule,
checks the independent source inventory and zero-voltage clamp references,
and checks the allowed primitive and behavioral models. It lists the shared
conductance device names and the controller interface. The circuit's declared
data come from sources or from node voltages. The simulator readout only
extracts those voltages and assembles their gradient tree. This establishes
provenance for the generated model within Amber. Transistor-level realizability
and the accuracy of the ideal primitives require separate validation.

## Continuous Hopfield circuit on Iris

```sh
julia --project=AmberLearning AmberLearning/examples/hopfield_iris.jl
julia --project=AmberLearning AmberLearning/examples/hopfield_iris.jl --clocked 50
```

The [Iris demonstration](examples/hopfield_iris.jl) uses four feature voltages,
three hidden nodes, and three output nodes. Each feature and the bias have
opposite-polarity DAC rails. A 10 × 6 input crossbar connects those rails to
the six free nodes. A 3 × 3 recurrent crossbar connects the hidden and output
populations. Each recurrent cell conducts in both directions. The nonlinear
neurons use capacitor storage, a shunt conductance and an antiparallel diode
pair. The recurrent loop uses the physical reciprocity of the crosspoints
and requires no bidirectional amplifiers. Readout buffers and multipliers
sense the circuit through their high-impedance control ports.

The settling dynamics are `Cᵢ dvᵢ/dt = −∂E/∂vᵢ`, where each crosspoint
contributes `Gₖ(ΔVₖ)²/2` to the electrical energy and the diode terms are
integrals of the device current laws. Positive shunts yield a single
equilibrium for the clamped inputs. In the free phase, the target load is
switched off. In the nudged phase, a switch and resistor connect each output
to its target DAC with conductance `β Gref`. This adds
`β Gref · Σ(vout − target)²/2` to the energy in the ideal switch limit.
For each cell, the EqProp estimate of the derivative in coordinates
`Gₖ/Gref` is

```text
gradientₖ = ((ΔVₖ,nudged)² − (ΔVₖ,free)²) / (2β)
```

Both equilibria use the same programmed conductances. The Iris training
loop uses two Amber operating-point solves per sample to measure these
voltages and computes the local differences and the minibatch updates in
the control program. A separate clocked transient uses voltage-controlled
sources, analog multipliers, and one sample-and-hold per cell to measure
the full array of local differences in the circuit. The example verifies
all 69 readouts against the DC measurements and applies a write/verify step
using only those clocked signals on a training sample. With `--clocked`,
each sample's gradient comes from the analog readouts in a new two-phase
transient. The external controller provides voltages and clocks, averages the
readouts across minibatches and requests write/verify updates. [Kendall et al., *Training End-to-End Analog Neural Networks with Equilibrium Propagation*](https://arxiv.org/abs/2006.01981)

The memristor abstraction is a reciprocal, nondestructive read conductance
with 4,096 programmable levels between 1 and 500 µS. Programming selects
the closest supported level and updates the existing devices in the compiled
topology. Device switching kinetics, programming-pulse waveforms and line
parasitics are outside the abstraction. The demonstration is a circuit
simulation in Amber.

The default run uses 120 stratified training samples and 30 held-out samples
from the [bundled UCI data](examples/data/README.md). Feature normalization is
fit on the training partition, and inference selects the largest free
output voltage. With seed 41 on Julia 1.13.1, both the DC and clocked runs
give 25/30 correct held-out predictions after 50 epochs, up from 5/30.
The mean held-out half-squared voltage error goes from 0.03883 to 0.01768.

### Centered Equilibrium Propagation

```sh
julia --project=AmberLearning AmberLearning/examples/hopfield_iris.jl --centered --clocked 10
```

With `centered=true`, a multiplier and transconductor at each output inject
current `β Gref · s(t) · (vout − target)`, for signed clock `s(t) ∈ {0,+1,−1}`.
The negative phase uses an active current stage. The restriction `0 < β < 1`
keeps the combined output shunt positive. The crosspoint conductances stay
fixed across the three estimates. The transient adds a free recovery interval
between the positive and negative nudges. A capacitor holds each observed
crosspoint’s positively nudged squared terminal drop, and the differential
readout subtracts its negative-phase value.

```text
gradientₖ = ((ΔVₖ,+β)² − (ΔVₖ,−β)²) / (4β)
```

The two-sided difference cancels the leading finite-nudge bias when the
equilibrium branch is smooth. Its truncation error is quadratic in `β`.
[Laborieux et al., *Scaling Equilibrium Propagation to Deep ConvNets by Drastically Reducing Its Gradient Estimator Bias*](https://arxiv.org/abs/2101.05536)

The [gradient comparison](examples/figures/iris_ep_centre.png) checks all 69
cells on one training flower per class. It uses centered finite differences
of the circuit's free-state loss as the reference and compares both
estimators at the same conductances and nudging amplitudes.

### Makie figures

The [training figure](examples/figures/iris_apprentissage.png) shows the
training loss and the held-out confusion matrices. The
[circuit figure](examples/figures/iris_phases.png) shows the phase clocks,
output voltages and local update signals from the input and recurrent
crosspoints with the largest absolute final signal in their respective
crossbars. Regenerate both with CairoMakie from the repository root:

```sh
julia --project=AmberLearning/examples/plotting -e 'using Pkg; Pkg.instantiate()'
julia --project=AmberLearning/examples/plotting AmberLearning/examples/plotting/hopfield_iris_figures.jl --clocked 50
```

The [relaxation video](examples/figures/iris_relaxation.mp4) follows the
signed crosspoint currents relative to the free equilibrium. The movie
starts from discharged neurons and slows down the onset of each transition.
To reproduce it and the gradient comparison, run:

```sh
julia --project=AmberLearning/examples/plotting AmberLearning/examples/plotting/hopfield_relaxation.jl
```

Pass an output folder and a second folder for the individual PNG frames to
export both the movie and its frame sequence.

## Oscillatory associative memory

The [digit example](examples/oscillatory_digits.jl) stores three hand-built
3 × 5 patterns (0, 1 and 7). The circuit has 15 pixel oscillators and one
phase reference. A pixel at relative phase 0 represents a foreground pixel.
Relative phase π represents a background pixel. Capacitor initial voltages
encode the degraded input, with a small deterministic phase spread. The
circuit then runs autonomously.

```sh
julia --project=AmberLearning AmberLearning/examples/oscillatory_digits.jl
```

`oscillatory_conductances` programs the symmetric couplings with a projection
rule. It appends a common reference bit to the pattern vectors, forms
`P = X (X'X)⁻¹ X'`, and maps the positive and negative off-diagonal entries
to two nonnegative conductance banks. The positive branches connect the
oscillators directly. The negative branches use reversed 1:1 ideal
transformers, which preserve reciprocal loading with opposite polarity.
Each bank is repeated on the two quadratures. Capacitors, transconductors
and analog multipliers implement the quadrature rotation and amplitude
control in Amber. The conductances stay fixed during recall.

The final readout thresholds the measured phase cosine relative to the
reference oscillator. It can recover both foreground and background
polarities from the physical phase relations. The three selected cues each
have three inverted pixels. Each recalls its corresponding stored pattern
in the simulation. The uncoupled control on the same initial conditions
for 7 retains all three errors. The model uses ideal phase-inverting
transformers and behavioral amplifiers. The selected cues illustrate
recall on a small memory. [Experimental differential oscillators with resistive coupling](https://pmc.ncbi.nlm.nih.gov/articles/PMC10725936/)

[Makie figure with recalled digits and phase trajectories](examples/figures/oscillatory_digits.png).
Regenerate with the plotting environment described above:

```sh
julia --project=AmberLearning/examples/plotting AmberLearning/examples/plotting/oscillatory_digits_figure.jl
```

## Reusable temporal blocks

Use a delay directly in the detector or insert it into an Amber circuit.
This changes only the path from A to the AB neuron.

```julia
using AmberLearning
import Amber

delay = BufferedRC(stages = 2, resistance = 80e3, capacitance = 5e-9)
detector = spike_order_circuit(delay_a = delay)

b = Amber.CircuitBuilder(:OnePath)
g = Amber.ground!(b)
x = Amber.node!(b, :x)
Amber.add!(b, Amber.voltage_source(x, g; dc = 0.1); name = :Source)
path = instantiate!(b, delay; name = :delay, input = x, ground = g)
Amber.add!(b, Amber.resistor(path.output, g; value = 10e3); name = :Load)
design = Amber.finish(b)
```

Each call creates independent components. Choose a unique symbolic name
per instance. The built-in blocks register the output voltage under this
name for `Amber.observation(result, name)`. Use the returned Amber node
handles for wiring. `ports(block)` describes the required connections and
signal outputs.

| Block | Inputs | References | Returned nodes |
| --- | --- | --- | --- |
| `BufferedRC` | `input` | `ground` | `output` |
| `CoincidenceNeuron` | `direct`, `delayed` | `ground`, `threshold`, `supply` | `output` and probes `membrane`, `trigger`, `hold` |

Each RC stage has time constant R × C (Ω, F) and an ideal unity buffer.
The neuron uses positive conductances in siemens. The detector supplies a
0.19 V threshold and a 1 V reset supply by default. Its comparators are
behavioral models with a 1 V high level. Port checks cover names and roles.
The caller is responsible for voltage ranges, loading and reference levels.

To provide your own delay, extend `AmberLearning.ports` and
`AmberLearning.instantiate!` as in [the passive delay example](examples/passive_delay.jl).
It replaces only A's delay with an unbuffered RC stage and measures the
membrane peak under synaptic load.

```sh
julia --project=AmberLearning AmberLearning/examples/passive_delay.jl
```

## Analog spike-order detector

The [spike-order example](examples/spike_order.jl) presents one pulse to A
and one pulse to B. The two nominal experiments swap their order while
keeping their amplitudes and absolute arrival times identical. The AB neuron
sums delayed A and direct B. The BA neuron sums delayed B and direct A. Each
delay uses two buffered RC stages. The synapses are conductances, and each
membrane uses a capacitor and a leak conductance.

A smooth comparator at the membrane threshold controls a switch that charges
a hold capacitor. The hold voltage generates the output spike and activates
a separate reset switch on the membrane. The hold capacitor discharges
through a resistor, setting the finite duration of the reset. Julia applies
input pulses, measures output edges and reports the decision from the
transient. Conductances are hand-set for this circuit example.

```sh
julia --project=AmberLearning AmberLearning/examples/spike_order.jl
julia --threads=auto --project=AmberLearning/examples/plotting AmberLearning/examples/plotting/spike_order_figures.jl
```

The [waveforms and timing sweep](examples/figures/spike_order.png) compare
the two orders and sample five relative-time offsets at each nominal gap.
The timing sweep uses deterministic offsets. It estimates the response on
that grid. The [AmberSchematics drawing](examples/figures/schema_spike_order.png)
shows the delayed path, membrane and reset for the AB direction.

## Circuit schematics

The [centered Equilibrium Propagation schematic](examples/figures/schema_equilibrium_propagation.png)
shows the two crossbars, a diode-capacitor neuron, the signed output nudge and
one local square-and-hold measurement. The
[oscillatory memory schematic](examples/figures/schema_oscillatory_network.png)
shows the programmed coupling matrix, representative positive and negative
branches, and one quadrature oscillator. AmberSchematics reads the displayed
components and their nets from the same Amber designs used in the simulations.

```sh
julia --project=AmberLearning/examples/plotting -e 'using Pkg; Pkg.instantiate()'
julia --project=AmberLearning/examples/plotting AmberLearning/examples/plotting/circuit_schematics.jl
```

### Where automatic synthesis ends

For a differentiable static equilibrium `F(z, x, θ) = 0` with a locally
invertible state Jacobian, a mathematical adjoint can be obtained from a
transposed linear system and products with the other partial derivatives.
That construction gives the derivative of the model. A separate analog
circuit needs realizations of those operations at the chosen design level, a
way to retain the required operating values, and a phase schedule. For a
switched or time-dependent circuit, stored states and event timing may also
contribute to the derivative. Non-differentiable or singular operating points
can make the pullback undefined or branch-dependent.

AmberLearning generates circuits from explicit rules for its supported blocks
at ideal amplifier level. Generic Amber netlists, including transistor-level
blocks, need their own derivative realizations and routing rules at the
desired level. Rules for feed-forward MLPs and residual blocks are available
through `generate_adjoint`. The continuous Hopfield circuit uses its reciprocal
equilibria for learning. Convolutions, detailed memristor switching, deep
equilibrium models and learning rules for spiking circuits
remain separate research directions.
