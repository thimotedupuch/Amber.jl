# Generic electronic networks

Use the constructors directly with Amber or inspect their pin order with
`component_spec(kind).pins` in AmberComponents. Named pins and the same
keyword parameters are available through `component`. For example,

```julia
using Amber, AmberComponents
builder = CircuitBuilder()
input = node!(builder, :input)
output = node!(builder, :output)
ref = ground!(builder)
pad = component(:pi_attenuator;
    pins=(input=input, output=output, reference=ref),
    parameters=(impedance=50Ω, loss_db=6.0))
add!(builder, pad; name=:Pad)
```

## Transistor networks

| Constructors | Pins in order | Operation |
|---|---|---|
| `npn_darlington`, `pnp_darlington` | collector, base, emitter | Two devices with shared collectors |
| `npn_mirror`, `pnp_mirror`, `nmos_mirror`, `pmos_mirror` | reference, output, common | A diode-connected reference and a matched output |
| `npn_differential_pair`, `pnp_differential_pair`, `nmos_differential_pair`, `pmos_differential_pair` | input_p, input_n, left, right, tail | External tail bias and loads |
| `cmos_inverter` | input, output, vdd, vss | Complementary MOS pull-up and pull-down |
| `transmission_gate` | a, b, enable, enable_bar, vdd, vss | Parallel N and P channels with external complementary controls |

Pass `nmodel` for NPN/NMOS and `pmodel` for PNP/PMOS. The default models are
Gummel-Poon and Level 1. MOS pairs accept charge-based models too. Mirrors and
differential pairs tie each MOS body to its source. Transmission gate bodies
use the supply rails. Bias sources and loading are supplied by the circuit.
For a composite, the main name identifies one internal device. Measure total
port currents in series with the external terminals.

## Logic and analog functions

- `logic_inverter` and `logic_buffer` take input, output, reference.
- `logic_and`, `logic_nand`, `logic_or`, `logic_nor`, `logic_xor` and
  `logic_xnor` take a, b, output, reference. The gates have continuous
  transitions centered at `threshold`, defaulting to the midpoint of
  `low` and `high`. The default levels are 0 and 5 V with `width=0.1V`.
  Outputs are ideal voltage sources. There is no propagation delay, supply
  current or event-driven digital engine.
- `analog_mux(a,b,select,output,reference)` blends from a to b near
  `threshold` with transition scale `width`. Its output is buffered.
- `precision_rectifier(input,output,reference)` computes a smoothed
  full-wave magnitude with zero output at zero input.
- `constant_power_load(a,b)` draws `power * V / (V²+knee²)`. Power tends
  to the requested value above the knee and vanishes at zero voltage.
- `current_limiter(a,b)` is bidirectional with small-signal `resistance`
  and smooth saturation at ±`limit`.

## Passive, protection and power devices

- `varicap(anode,cathode)` uses junction depletion charge specified by
  zero-bias `capacitance`, junction `potential` and `grading`.
- `bidirectional_tvs(a,b)` connects two opposing Zeners with a common cathode.
  The terminal clamp includes one forward drop.
- `three_phase_bridge(a,b,c,dc_p,dc_n)` connects six identical junctions.
- `wheatstone_bridge(top,bottom,left,right)` accepts four `resistances` in
  upper-left, lower-left, upper-right, lower-right order.
- `pi_attenuator` and `t_attenuator` take input, output, reference. The
  specified positive `loss_db` assumes matching at `impedance`.
- `ferrite_bead(a,b)` uses series DC resistance and a parallel RLC core.
  Fit `loss`, `inductance`, and `capacitance` within one resonance band.
- `supercapacitor(a,b)` adds series `esr` and parallel `leakage` resistance.
- `battery(a,b)` uses a fixed open-circuit `voltage` and series `resistance`.
  It has no state of charge.
