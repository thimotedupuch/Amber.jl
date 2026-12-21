# Charge, flux, and coupled windings

`StorageLaw(value, slope, curvature)` supplies a scalar constitutive relation
and its first two derivatives. Each callable takes `(x, temperature)`, using
SI scalars and temperature in kelvin. Use voltage as the input and coulombs
as the output for a capacitor, or current and weber-turns for an inductor.

```julia
law = StorageLaw(
    (v, T) -> 1e-6 * (v + 0.1v^3),
    (v, T) -> 1e-6 * (1 + 0.3v^2),
    (v, T) -> 1e-6 * 0.6v,
)
C1 = charge_capacitor(p, n; law)
L1 = saturable_inductor(p, n; inductance = 10mH,
    saturated_inductance = 1mH, saturation_current = 2A)
K1 = coupled_inductors(p1, n1, p2, n2;
    primary = 10mH, secondary = 40mH, coupling = 0.95)
```

`flux_inductor(p, n; law)` accepts a custom flux linkage. For
`saturable_inductor`, the flux linkage is
`Lsat*i + (L0-Lsat)*Is*tanh(i/Is)`. Its differential inductance decreases
smoothly from `L0` toward `Lsat`. The current scale `Is` sets the transition.

Transient integration differences the stored charge or flux linkage at
successive states. Small-signal analysis evaluates its slope at the DC
operating point. The curvature callback supplies the continuous residual
Jacobian when the state has a nonzero rate. Custom laws should be smooth over
the range used in simulation. Their derivatives and physical passivity are
the caller’s responsibility.

Each winding’s positive terminal is its dotted end. The mutual inductance is
`k*sqrt(L1*L2)` and appears symmetrically in both flux equations. Either
coupling sign is accepted, with `abs(k) < 1` and both self-inductances positive.
Use `current(result, :K1, :secondary)` to read the secondary current. The primary
current is the default, and `power(result, :K1)` sums both terminal powers.

These models cover scalar two-terminal laws and one linear winding pair per
coupled device. Winding resistance and core loss can be modeled with external
elements. The built-in saturation law is memoryless and serializable. Arbitrary multi-winding coupling,
hysteresis, and serialization of callback-backed laws are outside this scope.
