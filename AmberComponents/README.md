# AmberComponents

AmberComponents maps stable electronic component kinds and named pins to Amber
drafts. The registry uses the exported Amber constructor names as kind symbols.

```julia
using Amber, AmberComponents

builder = CircuitBuilder()
input = node!(builder, :input)
reference = ground!(builder)
spec = component_spec(:resistor)
spec.pins                         # (:a, :b), in Amber constructor order
part = component(:resistor; pins = (b = reference, a = input),
                 parameters = (value = 1kΩ,))
add!(builder, part; name = :R1)
```

Integration API:

- `component_specs()` returns all registered `ComponentSpec` values.
- `component_spec(kind::Symbol)` returns a spec with `kind`, `pins`,
  `default_model`, and `models` fields.
- `select_model(kind; technology=nothing, model=nothing, fidelity=nothing,
  capabilities=())` returns the selected model descriptor.
- `component(kind; pins, parameters=(;), technology=nothing, model=nothing,
  fidelity=nothing, capabilities=())` returns the Amber draft. Pin names
  must match the spec regardless of ordering. Behavioral sources additionally
  take `parameters.controls` (a tuple of node pairs), and current-controlled
  sources take `parameters.control` (an Amber branch reference).
- `ComponentRequest(kind; ...)` stores the same inputs for later
  `component(request)`. `serialize_component(request)` and
  `deserialize_component(text)` round-trip portable requests.

Technology identifies a device family or construction. Model identifies its
Amber implementation. Fidelity is a model tier, and requested capabilities must
all be present on the selected model. If several models match, the registered
default wins when it is among them. Otherwise, multiple matches or no matches
raise `ComponentSelectionError`.

The default model matches the corresponding Amber constructor. Fidelity tiers
are `:basic` and `:detailed`. Capability tags describe effects the implementation
can represent with suitable parameters. For example, choose `:thin_film`
technology for a resistor with configurable excess noise, or require
`:terminal_charge` to select the charge-based MOSFET implementation. Pass a
configured Amber object as `model` to set its model parameters.

Use symbolic net names for a portable request and bind them when creating the
draft.

```julia
request = ComponentRequest(:capacitor; pins = (a = :input, b = :gnd),
    parameters = (value = 10nF,), technology = :c0g)
restored = deserialize_component(serialize_component(request))
nets = Dict(:input => input, :gnd => reference)
add!(builder, component(restored; resolve_pin = name -> nets[name]); name = :C1)
```

The versioned TOML format uses Amber's parameter encoding for quantities,
waveforms, and supported model objects. Use net names and branch names in saved
requests. Live builder references and user-supplied callbacks are in-memory
inputs. For behavioral sources, the resolver also binds nodes in
`parameters.controls`.

From the repository root, install the local dependency and run the tests.

```sh
julia --project=AmberComponents -e 'using Pkg; Pkg.develop(path="Amber"); Pkg.test()'
```

### Selecting an analysis

The catalogue covers 78 electronic constructors. Use `capabilities` to require
a supported analysis or a specific model feature.

```julia
select_model(:coupled_inductors; capabilities = (:small_signal, :mutual_inductance))
select_model(:ideal_transmission_line; capabilities = (:transient, :delay))
```

The baseline analysis tags are `:operating_point`, `:transient` and
`:small_signal`. Linearization requires a valid bias point and meaningful
local derivatives. Additional tags are conservative. For example, the
catalogue declares `:noise` for resistors and rejects it for ideal delay
lines. An undeclared capability cannot be selected through the registry.
Use `parameters.control` for a current-controlled switch. Its value must
identify a local branch. See the [storage laws](../docs/phase1_storage.md),
[semiconductor models](../docs/phase1_semiconductors.md) and
[schematic integration](../AmberSchematics/README.md#use-component-catalogue-pins).

See [generic networks](NETWORKS.md) for the 33 additional families, pin order, parameters and modeling limits.
