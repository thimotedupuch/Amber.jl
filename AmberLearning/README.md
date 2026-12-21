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

All blocks belong directly to AmberLearning. The series RLC layer is
`Resonator(dt; R, L, C)` and the signed conductance array is
`DifferentialCrossbar(plus, minus)`. Use `TeacherReference` for training
targets. `Reference` denotes an electrical reference.

Blocks are callable models. The individual docstrings specify signal conventions,
state updates and units. Physical values use SI units unless otherwise specified.
Functional composition evaluates models independently. Electrical composition
requires a circuit builder for every stage and preserves shared nodes and loading.
A model without a builder supports functional evaluation only. Detailed device
and fabrication models require a circuit-specific realization factory.

## Parameter sharing

A functional array can reuse the same block object. Electrical array assembly
creates separately named components. Equal nominal values alone do not keep
those components tied during training or fabrication.

For 1D and 2D cross-correlation, specify the input shape to assemble an
electrical model. One independent voltage source per kernel tap distributes a
common control voltage to the multipliers at every applicable position. Each
output sums the resulting transconductance currents into a 1 kΩ load. The
number of control sources scales with kernel size, while the multipliers and
routing scale with the number of tap uses. The adjoint of each source collects
contributions from all those uses. The functional calculation assumes unloaded
outputs. Ideal control buses omit routing resistance, parasitic capacitance,
device mismatch, control input current and the cost of driving the bus.
