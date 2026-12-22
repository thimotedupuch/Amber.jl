# AmberLearning

AmberLearning is a Julia package for training analog circuits with
[Amber](../Amber/). An Amber circuit becomes a differentiable layer whose
predictions are simulated electrical measurements and whose trainable
parameters can include physical component values.

## From circuit to layer

Wrap an Amber design in an `AmberLayer` and select the input ports, output
observables, and parameters to train. Inputs drive selected circuit parameters,
such as independent source amplitudes. Outputs are measured quantities such as
node voltages or branch currents. The chosen analysis determines the mapping
from input to output: an operating point gives a steady-state response, a
transient analysis gives a time trajectory, and a small-signal analysis gives a
frequency response.

The circuit topology stays fixed during training. Positive component values
are typically represented as log ratios relative to their nominal values, so
optimisation preserves their sign. `components` returns the decoded physical
values, and `amber_circuit` applies them to the compiled circuit for simulation
with Amber.

## Training

`LuxCore.setup` initialises the layer parameters and state. A forward pass
simulates independent circuit responses for the inputs in a batch. A scalar
loss compares the measured outputs with the desired response. AmberLearning
propagates the loss gradient through the simulated circuit equations using
adjoints, then `train_step` applies the update. Carry the returned parameters
and optimiser state into the next batch.

The layer can be trained on its own or used as part of a larger differentiable
model. `CircuitLayer` provides the same training interface for circuits with a
dedicated array simulation kernel. Supported fixed-topology computations can
also be compiled with the optional Reactant extension.

## Analog blocks

Every constructor in `src/blocks` returns a circuit recipe. An `AnalogBlock`
has a mandatory builder and cannot evaluate an input signal. `Amber.add!`
connects it to the caller's nodes with explicit inputs, outputs, ground and
instance name. `amber_circuit` or `compose_electrical` builds an Amber design
with independent input drives by default. `AmberLayer` accepts a block
directly and assembles it before selecting probes and trainable parameters.

Sequential, parallel and feedback connections share electrical nodes. Current
outputs need a physical load or current sensor. No automatic isolation is
inserted. Some stages use ideal controlled sources or local behavioral device
laws. Amber solves their coupled equations, including storage and loading.
These abstractions do not by themselves predict transistor area or supply power.

`Resonator(R, L, C)` and `DifferentialCrossbar(plus, minus)` construct
circuits. Dedicated numerical kernels outside the block library are available
separately as `rlc_layer(dt)` and `crossbar_layer(plus, minus)`.
The former functional composition API has been removed.

## Parameter sharing

Electrical arrays have separately named components. Equal nominal values do
not tie components during training or fabrication. ArrayBlock rejects implicit
sharing. Use explicit control nets to distribute a common voltage.

The 1D and 2D cross-correlation circuits require an input shape. One
independent voltage source per kernel tap distributes a common control
voltage to all multipliers using that tap. Each output sums transconductance
currents into a 1 kΩ load. The number of control sources scales with kernel
size, while multipliers and routing scale with the number of tap uses.
Each source's adjoint collects contributions from all its uses. Ideal control
buses omit routing resistance, parasitic capacitance, device mismatch,
control input current and the cost of driving the bus.

## Continuous-time architectures

The architecture constructors in `src/blocks` use the same electrical
interface as the elementary stages. Their docstrings specify pin order,
units and approximations. The circuit has no implicit token clock. Stored
voltages evolve throughout a transient, including during readout. Use
explicit control pins for capture, write, reset and phase timing.

- Arithmetic, normalization, residual paths, routing and structured
  projections use controlled sources, multipliers and summing circuits.
  A gated expert output alone does not turn off that expert's power supply.
- Continuous recurrent cells and selective state-space stages model
  charging, leakage and feedback. Their time constants and stimulus duration
  determine retention. They do not reproduce a discrete recurrence exactly.
- Temporal convolutions reuse physical taps on delayed signals. Spectral
  and phase circuits use explicit references, filters and oscillator stages.
- Attention heads read simultaneous key and value voltages. A local head
  uses a finite charge bank with external slot selection. Every slot
  participates in normalization, so initialize the bank before reading.
- Matrix memories use one capacitor per coefficient, isolated sensing and
  physical product stages. Linear attention is unnormalized. Delta memories
  correct the stored matrix continuously while the write gate is active.
- Stochastic circuits accept external noise or a seeded piecewise-linear
  excitation. The waveform knot spacing controls its spectrum independently
  of the adaptive solver step. The excitation has a finite duration.

The [training roadmap](docs/entrainement.md) records future work on
optimization, calibration and robustness. Local plasticity circuits model
electrical changes of state during an experiment.
