# Device model first increments

Implemented for roadmap items 1, 2, and 4:

- `TemperaturePolicy` defines nominal/ambient/absolute-instance/offset semantics,
  accepts Unitful kelvin inputs and rejects invalid resolved temperatures.
  `device_temperature(policy)` resolves absolute-instance precedence. This is
  currently an explicit analysis-input helper, not per-device kernel plumbing.
- `CompactModelCallback` and `compact_model_point` establish an optional Julia
  callback characterization contract for terminal currents, charges and their
  Jacobians, with shape, finiteness, conservation and reference-invariance checks.
  A callback can wrap an external library without SPICE syntax or compatibility.
  It is not yet a circuit primitive or a foreign-library loader.
- Behavioral amplifier dominant-pole slew and symmetric output current limits
  now affect residuals and Jacobians. Positive finite output resistance is
  required for finite current limiting; ideal zero resistance remains supported
  with unlimited output current. Infinite limits preserve previous equations. Nonzero saturation
  recovery is still rejected. Hard limit knees are nondifferentiable; AC/noise
  behavior at these knees is not qualified, and noise injection clipping is
  not yet modeled.

Validation: standalone `julia --project=Amber Amber/test/Devices/model_extensions.jl`
checks callback conservation/errors, temperature precedence, loaded-follower
current limiting and transient slew bounds. Existing hardening expectations
were updated for newly supported parameters. All 13 extension assertions and
all 7 existing device-reference assertions pass (including ideal-output AC/DC).

Next substantial steps: propagate per-instance resolved temperature through all
current/charge/noise kernels; implement and verify nominal-temperature parameter
scaling per device; add external callback stamping with arbitrary terminal/state
counts and sparse derivatives; characterize a real external compact model;
qualify limit-region AC/noise, supply currents and saturation recovery. These
remain work, not completed capabilities.

## Phase 1 sources and switching

- `PWL([(0s, 0V), (1ms, 1V), (2ms, 0V)])` interpolates linearly
  between time-ordered points and holds the nearest endpoint outside the range.
  `PWL(times, levels)` also accepts separate collections.
- `Exponential(low=0V, high=1V, rise_delay=1ms, rise_tau=2ms,
  fall_delay=5ms, fall_tau=3ms)` adds a delayed exponential rise and subtracts a
  delayed exponential fall. Omitting `fall_delay` gives a rise only. Both
  waveforms work with voltage and current sources. Their corners are scheduled
  by the transient solver. DC analyses use the source's separate `dc` setting.
- `current_controlled_switch(Sense, a, b; threshold=1mA, ron=1Ω, roff=1MΩ)`
  uses signed current through a local branch-current primitive such as a
  zero-volt sensing source. It lowers to an unloaded transresistance sensor and
  an event switch. The threshold is inclusive and the switch has no hysteresis.
- `hysteretic_comparator(cp, cn, a, b; lower=0.4V, upper=0.6V,
  low=0V, high=5V, tau=1μs)` stores a normalized state in an internal
  capacitor. The output follows this state between its two rails. The state
  moves toward the selected rail outside the input band and toward the nearer
  rail inside it. A brief excursion can leave the state in its original basin.
  Use a transient step small enough to resolve the input excursions and the
  response time. DC inside the band can have multiple equilibria. The
  comparator has an ideal output and no explicit output noise model.

Validate the waveform values, serialized circuits, and comparator memory with
`julia --project=Amber Amber/test/Devices/phase1.jl`.
