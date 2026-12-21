# AmberSchematics

Generate circuit diagrams from a finished Amber design. The same design supplies the simulator and the schematic, so you can check terminal indices and nets before exporting an SVG, PDF, or PNG. CairoMakie renders the diagram headlessly.

From the Amber repository root, install the companion package into your active Julia environment.

```julia
using Pkg
Pkg.develop(path = "Amber")
Pkg.develop(path = "AmberSchematics")
```

```julia
using Amber, AmberSchematics

@circuit LowPass() begin
    input = node(); output = node(); gnd = ground()
    V = voltage_source(input, gnd; dc = 1)
    R = resistor(input, output; value = 1000)
    C = capacitor(output, gnd; value = 1e-6)
end

design = LowPass()
drawing = schematic(design)
save_schematic("low-pass-overview.svg", drawing)
```

## Refine a diagram

Start with `connectivity(drawing)`. Each row identifies a component, its terminal index and pin name, and the Amber net and ground status. Use those identifiers to place symbols and route selected nets. Rotation is counterclockwise in 90° increments. Use `anchor(drawing, :R, 2)` to get the endpoint in drawing coordinates. Rebuild the drawing after editing the placements or routes.

```julia
placements = Dict(
    :V => Placement(0, 0; rotation = 270),
    :R => Placement(3, 2),
    :C => Placement(6, 0; rotation = 270),
)
drawing = schematic(design; placements, labels = Dict(:R => "R  1 kΩ", :C => "C  1 μF"),
    wires = [
        Wire((:V, 1), (:R, 1); via = [(0, 2)]),
        Wire((:R, 2), (:C, 1); via = [(6, 2)]),
    ])
save_schematic("low-pass.svg", drawing)
```

Use a newline in a component label to set its reference above its value, for example `"R1\n1 kΩ"`. The first line is bold and subsequent lines use smaller type.

The [complete low-pass example](examples/low_pass.jl) also routes the ground return and uses `net_markers` to place signal labels and a ground symbol on their conductors. Ground symbols require clearance from component bodies and conductors on other nets.

Routes must use horizontal and vertical segments. The package rejects routes between distinct Amber nets and detects touching or crossing conductors on distinct nets by default. A completely wired signal net can be read from its wires. Partially routed nets show one caption per connected group unless a marker identifies it. Unmarked ground groups retain a caption. Layout changes have no effect on electrical behavior. The renderer measures text and adjusts external labels to clear symbols, wires, and other labels. Multiline captions move as a group. In dense custom layouts, review the resulting label positions before publishing.

The diagram represents the top-level design before solver compilation. Amber may already have expanded device packages or catalog components into primitives during circuit construction, and those primitives can appear in the diagram. Subcircuit instances appear as blocks with named ports. Sixteen Amber primitive kinds have dedicated symbols, with visual variants for common drawing conventions and device markings. Other primitives appear as blocks with their kind and terminal indices. Layout is a grid by default.

## Symbol conventions and mathematical labels

Install LaTeXStrings in your application to supply mathematical labels.
CairoMakie renders formulas with MathTeXEngine. Supported commands follow
that engine's math syntax. Use an ordinary string for a multiline caption.

```julia
using LaTeXStrings
drawing = schematic(design; convention = :iec, layout = :flow, autoroute = true,
    math_labels = true, labels = Dict(:R => L"R=\frac{V}{I}"),
    net_aliases = Dict(:input => L"V_{\mathrm{in}}"))
```

With `math_labels=true`, references like M12 receive mathematical indices.
Explicit labels take precedence. `show_values=true` adds the value below
generated references. Use `net_markers` to label fully routed signals.

| Convention | Selected symbols |
| --- | --- |
| `:default` | Original symbol library |
| `:iec` | Rectangular resistor and three-arc inductor |
| `:ansi` | Zigzag resistor and conductance |
| `:analog` | Continuous MOS channel with source arrow |
| `:logic` | Continuous MOS channel with PMOS gate bubble |
| `:teaching` | Rectangular resistor, wider capacitor plates and internal body ties |

These are style presets inspired by drawing conventions. A separate bulk
connection always retains the four-terminal MOS symbol. Explicit `symbols`
overrides take precedence and must be electrically compatible.

## Automatic layout and diagnostics

```julia
drawing = schematic(design; layout = :flow, autoroute = true, show_values = true)
issues = layout_report(drawing)
isempty(issues) && save_schematic("filter.svg", drawing; check_layout = true)
```

Use `layout = :structure` for MOS circuits. The placement pass looks for
shared-source pairs with a tail device, folded branches, cross-coupled
clocked latches, current mirrors, CMOS inverters and two-device stacks.
It uses drain, gate and source identities within the selected devices.
Choose a stage with `devices` when several groups share nodes. The first
pinned member translates a group and all explicit placements take priority.
Unmatched devices use flow placement. Recognition is heuristic and ambiguous
branches may require explicit placement. The StrongARM example uses this
placement pass and provides explicit routes and signal markers.

Flow layout follows connectivity from sources and input ports, placing grounded
branches vertically. Explicit placements take priority. Routing tries short
orthogonal paths with up to two bends after applying manual wires. It leaves
net labels where a connection cannot be completed and adds ground symbols
to clear downward-facing terminals. Review dense or feedback-heavy circuits
and adjust selected placements and wires as needed.

Automatic values use up to four significant digits and SI prefixes for
supported passives and sources. Explicit labels take priority. To inspect
the woofer in the crossover example, use
`detail = schematic(SpeakerCrossover(); instance = :XW, show_values = true, layout = :flow, autoroute = true)`.
Use `schematic_ports(detail)` to read the port names and parent nets, and
qualified names such as `"XW.Re"` for overrides.

To diagnose a draft with overlapping components, pass `check_wiring = false`
to `schematic`. Each entry from `layout_report` has a `kind`, an `at` coordinate
in drawing units and a `message`. Electrical endpoint and orthogonality checks
still apply. Use `check_layout = true` when exporting to reject conflicts.

## What the Schemdraw reference informed

- Schemdraw's symbol catalog, named anchors, and cursor-relative placement make it quick to draw a circuit whose visual topology the author already knows. Its SVG backend and optional Matplotlib renderer make it practical for documentation.
- In the local reference, `Drawing.add` places the next element using the preceding cursor position and angle. Explicit coordinates and anchors can override that behavior. Cursor-dependent layouts can shift when an earlier element changes. AmberSchematics uses placements keyed by component and routes keyed by terminal, so agents can revise the diagram without editing a sequence of cursor commands.
- Schemdraw serializes drawing elements and placement parameters. Its electrical drawing primitives do not check the diagram against an Amber circuit or provide an Amber net identity for each terminal. AmberSchematics derives connections from the design and checks proposed wire endpoints against it. A named-net overview can be exported before any manual routing.
- Schemdraw also serves logic, flow, and timing diagrams and has a much larger symbol catalog. AmberSchematics starts with circuit documentation and uses CairoMakie for the same headless export formats available to AmberMakie users.

## Symbol library

The library covers passives, independent and controlled sources, diodes,
NPN transistors, four-terminal NMOS and PMOS, op-amps with supply pins,
and voltage-controlled switches. Pin names in `connectivity` follow Amber's
constructor order. Symbol rotation carries the pins with the geometry.

Choose compatible variants with `symbols`, keyed by component name.

```julia
drawing = schematic(design; symbols = Dict(
    :R1 => :iec_resistor, :C1 => :polarized_capacitor, :D1 => :led,
))
```

| Amber kind | Visual variants |
| --- | --- |
| Resistor or conductance | `:iec_resistor`, `:variable_resistor` |
| Capacitor | `:polarized_capacitor`, `:variable_capacitor` |
| Diode | `:zener`, `:schottky`, `:led`, `:photodiode` |
| Voltage source | `:sine_source` |
| NMOS or PMOS | `:mos_body_tied`, `:mos_logic`, `:mos_analog` |

The first terminal of a polarized capacitor carries the positive mark.
Variants change the drawing only. Use the corresponding Amber model to
represent electrical behavior. Some catalog devices are expanded into several
primitives during construction, so the top-level view draws those primitives
individually.

MOSFETs default to the four-terminal symbol with a visible bulk terminal.
Use `:mos_body_tied` to show the tie inside the symbol, or `:mos_logic` to
use three visible terminals and a bubble on the PMOS gate. Use `:mos_analog` for a continuous channel with a source arrow pointing toward the channel on PMOS devices and away on NMOS devices. All three compact
styles require Amber's source and bulk to share a net. The bulk retains its
original terminal index in `connectivity` and shares the source's anchor.

Pass `compact = true` to `figure` or `save_schematic` to shorten large gaps
in the rendered layout. Compaction keeps component and label sizes, routing
order, and alignment. It shortens straight wire runs where there is clearance
and leaves the original `Schematic` available for subsequent exports.

Pass `check_layout = true` to either rendering function to check wiring and
label clearance before export. A label clearance error names the two labels
involved so you can adjust a placement or caption.

Pass `theme = :dark` to `figure` or `save_schematic` for a dark background
and a matching wire, symbol, and label palette.

To document a dense design, pass `devices` with the top-level paths to
display. `net_aliases` provides shorter captions for the displayed nets.
`connectivity` and wire validation still use the original Amber net
identities.

## Differential circuits

Use `Placement(x, y; mirror = true)` to reflect a symbol and its anchors
left to right before rotation. Text stays readable. Set `subscripts = true`
to typeset trailing digits in generated component references as indices.
Explicit labels and Amber identifiers retain their original spelling.

Set `bridges = true` to draw an insulated arc where two perpendicular
manual routes cross with enough clearance. The horizontal wire passes
over the vertical wire. Endpoints, T contacts and collinear overlaps on
different nets remain errors. Junction dots denote connected branches.

The [StrongARM example](examples/strongarm.jl) exports two views of a
single 22-transistor design. A− and A+ connect the folded-cascode stage
to the clocked latch. The source and bulk of each MOSFET are tied in
this illustrative model. Bias voltages are external and the example
demonstrates drawing only.

```sh
julia --project=AmberSchematics AmberSchematics/examples/strongarm.jl figures
```

## More examples

- [Five-stage RC ladder](examples/rc_ladder.jl) builds a repeated circuit and routes its shared return.
- [CMOS inverter](examples/cmos_inverter.jl) uses four-terminal MOSFET symbols with explicit source-to-body ties.
- [Symbol library sheet](examples/symbol_library.jl) renders every supported symbol and visual variant.

### Use component catalogue pins

With AmberComponents and AmberSchematics in the same environment, pass
descriptors by device path. The pin names appear in `connectivity` and can
be used to address anchors. The circuit still determines terminal order.

```julia
using Amber, AmberComponents, AmberSchematics

@circuit Clamp() begin
    input = node()
    ref = ground()
    D1 = zener(ref, input; breakdown_voltage = 5.1)
    R1 = resistor(input, ref; value = 10kΩ)
end

drawing = schematic(Clamp(); catalog = Dict(
    :D1 => component_spec(:zener),
    :R1 => component_spec(:resistor),
))
connectivity(drawing)
```

This opt-in mapping works on retained primitives. A component expanded into
several primitives requires individual entries for those primitives. Zener,
LED and Schottky descriptors select the corresponding diode symbol unless
an explicit `symbols` override takes precedence.
