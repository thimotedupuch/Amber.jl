# AmberLearning

AmberLearning provides software and circuit models for analog neural networks. The software model
evaluates batches of an ideal crossbar network and differentiates them with
Enzyme. The circuit model generates an Amber netlist with separate forward and
reverse signal routes and measures its outputs and gradients in a transient
simulation. Both models support dense layers, linear and tanh activations,
bias columns, sequential composition and residual connections. A separate
reciprocal Hopfield circuit supports Equilibrium Propagation.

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
equilibrium models and spiking networks
remain separate research directions.
