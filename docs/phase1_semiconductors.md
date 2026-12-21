# PNP, JFET, and power MOSFET models

`pnp(collector, base, emitter; model=GummelPoonBJT())` mirrors the NPN
model's voltage and current polarities. It supports the same base resistance,
linear base junction capacitances, and noise model. Terminal currents are
positive into the device. PNP matched groups and transit-time storage are
outside this increment.

`njfet(drain, gate, source)` and `pjfet(drain, gate, source)` use a bidirectional
square-law channel. Set `idss`, negative normalized `pinch_off`, and
`channel_length_modulation` to fit it. Set `gate_source` and `gate_drain` to
`JunctionDiode` models to configure leakage, breakdown, depletion charge,
and diffusion charge. Their illustrative zero-bias capacitances are 2 pF
and 1 pF, respectively. The channel has no intrinsic storage.
The three optional contact resistances default to zero. The channel includes
thermal noise and optional flicker noise with PSD `flicker_coefficient * Id²/f`.
Contact resistors contribute their own thermal noise. The instantaneous
channel parameters remain fixed with temperature.

`power_nmos(drain, gate, source)` and `power_pmos(drain, gate, source)` use
a source-tied bulk, a `Level1MOSFET` or `ChargeBasedMOSFET` channel, and a `JunctionDiode` body diode.
Configure these with `model` and `body_diode`. The external leads support
`drain_resistance`, `gate_resistance`, and `source_resistance`, in ohms or
Unitful quantities. The body diode stores depletion and diffusion charge.
The default Level 1 channel has fixed gate capacitances. Quasi-saturation
and distributed reverse recovery remain outside the model. Default values
are illustrative.

JFETs and power MOSFETs elaborate into primitives. A device named `Q`
exposes intrinsic channel current at `current(result, :Q)`. Read the diode
currents and charges at `Q.gate_source`, `Q.gate_drain`, or `Q.body_diode`
as applicable. For total external terminal currents, use the surrounding
circuit branch currents, such as a series voltage source.

Run the standalone checks with
`julia --project=Amber Amber/test/Devices/power_semiconductors.jl`.

## Charge-based MOSFET characterization

```julia
using Amber
m = ChargeBasedMOSFET(width=10μm, length=0.25μm,
    mobility_degradation=0.15, saturation_velocity=1e5, dibl=0.025)
bias = mosfet_operating_point(m, :nmos, 1.8V, 1.2V, 0V, 0V)
hot = self_heated_operating_point(m, :nmos, 1.8V, 1.2V, 0V, 0V;
    ambient=300K, thermal_resistance=100.0)
```

All three field corrections default to zero (disabled). Fit them to data
for the intended geometry and temperature range. For normalized endpoint
inversion charges qs and qd and thermal voltage Ut, the implementation uses

- threshold reduction `dibl * (sqrt(Vds² + Ut²) - Ut)` in volts,
- mobility divisor `D = 1 + mobility_degradation * n * Ut * (qs + qd)`,
- combined divisor `sqrt(D² + (μ * 2Ut * (qs - qd) / (L * saturation_velocity))²)`
  when the velocity parameter is positive.

The mobility coefficient uses inverse volts and the velocity uses m/s.
The effective longitudinal field follows the inversion-charge drop so that
the current remains finite in pinch-off. These empirical corrections share
the analytic derivatives used by the circuit solver. DIBL changes inversion
and terminal charges. The other two corrections act on transport and thermal
noise. These equations do not include ballistic transport, a substrate
network or non-quasi-static channel dynamics.

The thermal helper solves `T = ambient + thermal_resistance * sum(Vi * Ii)`
by bisection with fixed electrical voltages. It uses intrinsic DC currents,
including the model's own junctions. Supply thermal resistance in K/W and
choose a valid upper bound with `maximum_temperature`. The solver assumes
one stable root and rejects a missing bracket. Derivatives at the resulting
bias are isothermal. This calculation excludes package lead losses, external
body diodes, transient temperature and feedback from the surrounding circuit.

## Miller charge in power devices

```julia
extra = MillerCapacitance(minimum=10pF, maximum=100pF, midpoint=-1V, width=0.5V)
# Given the circuit nodes d, g, s
power_nmos(d, g, s; model=m, miller=extra)
```

The added differential capacitance transitions between its limits as
`(1+tanh((Vgd-midpoint)/width))/2`, with reversed polarity for PMOS.
The solver integrates the corresponding charge analytically and uses
its first two derivatives. Subtract the intrinsic and overlap contributions
when fitting additional capacitance. A power MOSFET always has a separate
body diode. Keep the charge model's drain junction area and perimeter at
zero when that diode already represents the full junction.

## Noise and verification

In the long-channel square-law approximation, Level 1 and JFET channel
thermal noise approaches the resistor limit at zero drain bias and the
two-thirds transconductance limit in saturation with zero length modulation.
The Level 1 coefficient scales the saturation value. Charge-model junction
shot noise sums both carrier streams at each junction, including equilibrium.
Its saturation current density must be supplied at the analysis temperature.

Run `julia --project=Amber Amber/test/Devices/fet_accuracy.jl`. The
[reference deck](../Amber/test/reference/fet/dc.cir) uses generic models.
Run `ngspice -b dc.cir` in its folder and take column two of each generated
raw text file to regenerate the current fixtures. The 130 points compare
the JFET square-law and Level 1 MOS channels with ngspice 41. The independent
checks of field corrections cover derivatives, symmetry and limiting behavior.
They do not establish accuracy for a real fabrication process.

[AC reference](../Amber/test/reference/fet/ac.cir) checks the complex gate
and drain source currents from 1 kHz to 1 GHz at Vgs = −0.5 V and Vds = 3 V.
Keep columns 1, 2, 3, 5 and 6 of `jfet_ac.raw` to regenerate the fixture.
Agreement in this sweep checks two quasi-static implementations against each
other. Measured RF performance also depends on package and channel dynamics.
