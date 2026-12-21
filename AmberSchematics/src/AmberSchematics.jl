module AmberSchematics

import Amber
using LaTeXStrings: LaTeXString, latexstring
import MathTeXEngine as TeX
import CairoMakie as CM

export schematic, connectivity, schematic_ports, anchor, Placement, Wire, figure, save_schematic
export layout_report, LayoutIssue

const Caption = Union{String, LaTeXString}
_caption_lines(value::LaTeXString) = [value]
_caption_lines(value) = split(value, '\n')
_caption_lines(value::Tuple{LaTeXString, String}) = value

function _reference(name)
    parts = match(r"^([a-zA-Z]+)([0-9]+)$", name)
    isnothing(parts) && return name
    return latexstring(parts[1], "_{", parts[2], "}")
end

function _default_symbol(kind, terminals, convention)
    if kind in MOSFETS && terminals[3] == terminals[4]
        convention === :analog && return :mos_analog
        convention === :logic && return :mos_logic
        convention === :teaching && return :mos_body_tied
    elseif kind === :resistor && convention in (:iec, :teaching)
        return :iec_resistor
    elseif kind === :conductance && convention === :ansi
        return :zigzag
    elseif kind === :capacitor && convention === :teaching
        return :wide_capacitor
    elseif kind === :inductor && convention === :iec
        return :iec_inductor
    end
    return kind
end

const Coordinate = NTuple{2, Float64}
const Terminal = Tuple{String, Int}
const MOSFETS = (:nmos, :pmos)
const MOS_VARIANTS = (:mos_body_tied, :mos_logic, :mos_analog)
const DIODE_VARIANTS = (:zener, :schottky, :led, :photodiode)
const CAPACITOR_VARIANTS = (:polarized_capacitor, :variable_capacitor, :wide_capacitor)
const RESISTOR_VARIANTS = (:iec_resistor, :variable_resistor, :zigzag)
const TWO_PIN_SYMBOLS = (:resistor, :conductance, :capacitor, :inductor, :iec_inductor, :diode,
    :voltage_source, :sine_source, :current_source, :ccvs, :cccs, DIODE_VARIANTS...,
    CAPACITOR_VARIANTS..., RESISTOR_VARIANTS...)
# Public constructor names that differ from their retained Amber kernel.
const CATALOG_KERNELS = Dict(
    :zener => :diode, :led => :diode, :schottky => :diode,
    :analog_switch => :switch, :transconductance => :vccs,
    :voltage_controlled_voltage_source => :vcvs,
    :current_controlled_current_source => :cccs,
    :current_controlled_voltage_source => :ccvs,
)
const NAMED_PINS = Dict(
    :diode => ["A", "K"], :voltage_source => ["+", "−"],
    :current_source => ["+", "−"], :ccvs => ["+", "−"], :cccs => ["+", "−"],
    :npn => ["C", "B", "E"], :pnp => ["C", "B", "E"], :nmos => ["D", "G", "S", "B"],
    :pmos => ["D", "G", "S", "B"], :opamp => ["IN+", "IN−", "OUT", "V+", "V−"],
    :switch => ["A", "B", "CTRL+", "CTRL−"],
    :vccs => ["CTRL+", "CTRL−", "OUT+", "OUT−"],
    :vcvs => ["CTRL+", "CTRL−", "OUT+", "OUT−"],
)
const MULTI_PIN_SYMBOLS = (MOSFETS..., MOS_VARIANTS..., :npn, :pnp, :opamp, :switch, :vcvs, :vccs)

function _select_symbol(kind, requested)
    requested isa Symbol || throw(ArgumentError("symbol overrides must be Symbols"))
    compatible = kind === :diode ? DIODE_VARIANTS :
        kind === :capacitor ? CAPACITOR_VARIANTS :
        kind === :inductor ? (:iec_inductor,) :
        kind in (:resistor, :conductance) ? RESISTOR_VARIANTS :
        kind in MOSFETS ? MOS_VARIANTS :
        kind === :voltage_source ? (:sine_source,) : ()
    requested == kind || requested in compatible ||
        throw(ArgumentError("symbol `$requested` is incompatible with Amber device kind `$kind`"))
    return requested
end

"""Place a component at `(x, y)` in schematic units, with counterclockwise rotation."""
struct Placement
    center::Coordinate
    rotation::Int
    mirror::Bool
    function Placement(x::Real, y::Real; rotation::Integer = 0, mirror::Bool = false)
        all(isfinite, (Float64(x), Float64(y))) || throw(ArgumentError("placement must be finite"))
        rotation % 90 == 0 || throw(ArgumentError("rotation must be a multiple of 90 degrees"))
        return new((x, y), mod(rotation, 360), mirror)
    end
end

"""Connect two Amber terminals, identified by `(device, terminal_index)`, through optional bends."""
struct Wire
    from::Terminal
    to::Terminal
    via::Vector{Coordinate}
    function Wire(from, to; via = ())
        return new((string(from[1]), Int(from[2])), (string(to[1]), Int(to[2])),
            Coordinate[(x, y) for (x, y) in via])
    end
end

struct Component
    name::String
    kind::Symbol
    symbol::Symbol
    label::Union{Caption, Tuple{LaTeXString, String}}
    nets::Vector{Int}
    pins::Vector{String}
    placement::Placement
end

struct Schematic
    components::Vector{Component}
    nets::Dict{Int, String}
    net_aliases::Dict{Int, Caption}
    ground::Int
    routes::Vector{Tuple{Int, Vector{Coordinate}}}
    unlabelled::Set{Terminal}
    bridges::Vector{Coordinate}
    markers::Vector{Tuple{Int, Coordinate}}
    ports::Vector{NamedTuple{(:pin, :net, :ground), Tuple{String, String, Bool}}}
end

include("design.jl")

_keyed(values) = Dict(string(name) => value for (name, value) in pairs(values))

"""
    schematic(design; layout=:grid, autoroute=false, show_values=false, instance=nothing, ...)

Build a deterministic top-level view of a finished Amber circuit. Placement and
label overrides are keyed by device or instance path. Unrouted connections are
shown with matching net labels. `net_markers` maps Amber net names to points
on their conductors. Ground markers use the earth symbol. Use `symbols` to
select compatible visual variants by component name. Pass `devices` to draw
only the listed top-level paths. `net_aliases` changes the displayed net
labels while preserving the original names in `connectivity`. Set `instance`
to a path for a detail view. Set `show_values=true` to print supported device
values in SI units. `layout=:flow` arranges devices by signal connectivity.
`autoroute=true` adds short orthogonal routes after manual wires.
Use `catalog = Dict(:D1 => component_spec(:zener))` to apply AmberComponents
pin names and the corresponding diode variant to a retained primitive.
Set `check_wiring=false` to build a draft for `layout_report` even if it has
geometric conflicts.
"""
function schematic(design::Amber.CircuitDesign; placements = Dict(), labels = Dict(),
                   wires = Wire[], net_markers = Dict(), symbols = Dict(), catalog = Dict(), columns::Integer = 3,
                   devices = nothing, net_aliases = Dict(), instance = nothing,
                   show_values::Bool = false, layout::Symbol = :grid,
                   convention::Symbol = :default, math_labels::Bool = false,
                   autoroute::Bool = false, bridges::Bool = false, subscripts::Bool = false, check_wiring::Bool = true)
    convention in (:default, :iec, :ansi, :analog, :logic, :teaching) ||
        throw(ArgumentError("unknown symbol convention $convention"))
    layout in (:grid, :flow, :structure) || throw(ArgumentError("unknown layout $layout"))
    columns > 0 || throw(ArgumentError("columns must be positive"))
    placements, labels = _keyed(placements), _keyed(labels)
    net_markers, symbols = _keyed(net_markers), _keyed(symbols)
    catalog = _keyed(catalog)
    scope = _drawing_design(design, instance)
    (; body, nets, ground) = scope
    specs = NamedTuple[]
    for primitive in body.primitives
        local_name = Amber._name(scope.names, primitive.name)
        name = isempty(scope.path) ? local_name : "$(scope.path).$local_name"
        kind = typeof(primitive.kernel).parameters[1]
        terminals = scope.mapping[body.terminal_data[primitive.terminals]]
        pins = get(NAMED_PINS, kind) do
            string.(eachindex(terminals))
        end
        default = _default_symbol(kind, terminals, convention)
        if haskey(catalog, name)
            descriptor = catalog[name]
            family = descriptor.kind
            expected = get(CATALOG_KERNELS, family, family)
            expected === kind || throw(ArgumentError("catalog component $family does not match $name ($kind)"))
            pins = collect(string.(descriptor.pins))
            length(pins) == length(terminals) && allunique(pins) ||
                throw(ArgumentError("catalog pin mismatch for $name"))
            family in DIODE_VARIANTS && kind === :diode && (default = family)
        end
        symbol = _select_symbol(kind, get(symbols, name, default))
        if symbol in MOS_VARIANTS && terminals[3] != terminals[4]
            throw(ArgumentError("symbol `$symbol` requires source and bulk on the same net for `$name`"))
        end
        label = symbol in TWO_PIN_SYMBOLS || symbol in MULTI_PIN_SYMBOLS ? local_name :
            local_name * " · " * replace(string(kind), '_' => ' ')
        if math_labels
            label = _reference(label)
        elseif subscripts
            label = replace(label, r"[0-9]+$" => digits -> join(Char(0x2080 + (c - '0')) for c in digits))
        end
        if show_values && !haskey(labels, name)
            value = _value_label(primitive.parameters, kind, scope.values)
            if value !== nothing
                label = label isa LaTeXString ? (label, value) : string(label, "\n", value)
            end
        end
        push!(specs, (; name, kind, symbol, terminals, pins, label))
    end
    for name in keys(catalog)
        any(spec -> spec.name == name, specs) ||
            throw(ArgumentError("catalog entry requires a retained primitive at $name"))
    end
    for child in scope.children
        record = design.root.records[Int(child.id)]
        template = design.templates.templates[Int(record.template)]
        name = string(child.path)
        pins = [Amber._name(template.names, port.name) for port in template.ports]
        offset = Int(record.connections.start)
        terminals = design.root.connection_data[offset:(offset + length(pins) - 1)]
        label = name * " · " * Amber._name(template.names, template.name)
        symbol = _select_symbol(:subcircuit, get(symbols, name, :subcircuit))
        push!(specs, (; name, kind = :subcircuit, symbol, terminals, pins, label))
    end
    if devices !== nothing
        selected = Set(string(device) for device in devices)
        unknown = setdiff(selected, (spec.name for spec in specs))
        isempty(unknown) || throw(ArgumentError("unknown device paths: $(join(sort!(collect(unknown)), ", "))"))
        filter!(spec -> spec.name in selected, specs)
    end
    isempty(specs) && throw(ArgumentError("the circuit has no components to draw"))
    names = Set(spec.name for spec in specs)
    length(names) == length(specs) || throw(ArgumentError("component names must be unique"))
    for name in union(keys(placements), keys(labels), keys(symbols), keys(catalog))
        name in names || throw(ArgumentError("unknown component `$name`"))
    end
    net_ids = Dict(name => id for (id, name) in nets)
    aliases = Dict{Int, Caption}()
    for (name, alias) in net_aliases
        id = get(net_ids, string(name), nothing)
        id === nothing && throw(ArgumentError("unknown net `$name`"))
        aliases[id] = alias isa LaTeXString ? alias : string(alias)
    end
    for port in scope.ports
        id = net_ids[port.net]
        haskey(aliases, id) && continue
        pins = [p.pin for p in scope.ports if p.net == port.net]
        aliases[id] = join(pins, ", ") * " · " * port.net
    end
    visible_nets = Set(Int(id) for spec in specs for id in spec.terminals)
    captions_by_net = [get(aliases, id, nets[id]) for id in visible_nets]
    allunique(captions_by_net) || throw(ArgumentError("displayed net labels must identify distinct nets"))
    layout === :structure && _structure_placements!(placements, specs, ground)
    components = _place_components(specs, placements, labels, captions_by_net, columns,
        layout, ground, [net_ids[port.net] for port in scope.ports if !port.ground])
    routes = Tuple{Int, Vector{Coordinate}}[]
    drawing = Schematic(components, nets, aliases, ground, routes, Set{Terminal}(), Coordinate[], Tuple{Int, Coordinate}[], scope.ports)
    links = Dict{Terminal, Vector{Terminal}}()
    for wire in wires
        start, stop = _terminal(drawing, wire.from), _terminal(drawing, wire.to)
        start.net == stop.net || throw(ArgumentError("wire joins different Amber nets: $(wire.from) and $(wire.to)"))
        points = Coordinate[start.at, wire.via..., stop.at]
        all(point -> all(isfinite, point), points) || throw(ArgumentError("wire coordinates must be finite"))
        for (a, b) in zip(points, @view points[2:end])
            a != b && (a[1] == b[1] || a[2] == b[2]) ||
                throw(ArgumentError("wire segments must be nonzero and horizontal or vertical"))
        end
        _add_route!(drawing, links, start.net, points, _visible_terminal(drawing, wire.from),
            _visible_terminal(drawing, wire.to))
    end
    bynet = Dict{Int, Vector{Terminal}}()
    for component in components, index in _visible_pins(component)
        push!(get!(bynet, component.nets[index], Terminal[]), (component.name, index))
    end
    autoroute && _route_nearby!(drawing, links, bynet)
    bridges && _find_bridges!(drawing)
    check_wiring && (!isempty(routes) || !isempty(placements) || layout !== :grid) && _validate_wiring(drawing)
    segments = isempty(net_markers) ? () : _segments(drawing)
    for (name, value) in pairs(net_markers)
        point = convert(Coordinate, value)
        net = findfirst(==(string(name)), nets)
        net === nothing && throw(ArgumentError("unknown net `$name`"))
        any(segment -> segment[1] == net && _on_segment(point, segment[2], segment[3]), segments) ||
            throw(ArgumentError("marker for `$name` must be on one of its conductors"))
        check_wiring && net == ground && _validate_ground_marker(drawing, point, segments)
        push!(drawing.markers, (net, point))
    end
    autoroute && !haskey(net_markers, get(nets, ground, "")) && _mark_ground_stubs!(drawing, bynet)
    marked_tips = Set(drawing.markers)
    for (net, points) in routes, (id, point) in drawing.markers
        net == id || continue
        if any(_on_segment(point, a, b) for (a, b) in zip(points, @view points[2:end]))
            push!(marked_tips, (net, first(points)))
        end
    end
    # Each independently wired group needs just one caption or marker.
    for (net, terminals) in bynet
        pending = Set(terminals)
        for terminal in terminals
            terminal in pending || continue
            group = _connected_terminals(links, terminal)
            setdiff!(pending, group)
            union!(drawing.unlabelled, group)
            complete = length(group) == length(terminals) && length(group) > 1 &&
                net != ground && !any(port -> port.net == nets[net], scope.ports)
            complete && continue
            marked = !isempty(marked_tips) && any(group) do (name, index)
                (net, anchor(drawing, name, index)) in marked_tips
            end
            marked || delete!(drawing.unlabelled, terminal)
        end
    end
    sort!(drawing.markers)
    return drawing
end

_is_mosfet(component) = component.kind in MOSFETS
_visible_pins(component) = component.symbol in MOS_VARIANTS ? (1:3) : eachindex(component.pins)
_has_symbol(component) = component.symbol in MULTI_PIN_SYMBOLS ||
    (component.symbol in TWO_PIN_SYMBOLS && length(component.pins) == 2)
_halfwidth(component) = component.symbol in MULTI_PIN_SYMBOLS ? 0.65 : _has_symbol(component) ? 0.60 :
    max(0.85, 0.15maximum(length, component.pins; init = 0) + 0.22)
_halfheight(component) = component.symbol in MULTI_PIN_SYMBOLS ? 0.65 :
    _has_symbol(component) ? 0.55 : max(0.40, 0.21cld(length(component.pins), 2))

# Each anchor is (body edge, wire tip), in Amber terminal order.
_side(side, y = 0.0) = ((0.65side, y), (1.05side, y))
_vertical(side, x) = ((x, 0.65side), (x, 1.05side))
const SPECIAL_ANCHORS = Dict(
    :nmos => (_vertical(1, 0.25), _side(-1), _vertical(-1, 0.25), _side(1)),
    :pmos => (_vertical(-1, 0.25), _side(-1), _vertical(1, 0.25), _side(1)),
    :pnp => (_vertical(1, 0.30), _side(-1), _vertical(-1, 0.30)),
    :npn => (_vertical(1, 0.30), _side(-1), _vertical(-1, 0.30)),
    :opamp => (_side(-1, 0.27), _side(-1, -0.27), _side(1),
               _vertical(1, -0.22), _vertical(-1, -0.22)),
    :switch => (_side(-1), _side(1), _vertical(-1, -0.24), _vertical(-1, 0.24)),
    :vcvs => (_side(-1, 0.25), _side(-1, -0.25), _vertical(1, 0.22), _vertical(-1, 0.22)),
    :vccs => (_side(-1, 0.25), _side(-1, -0.25), _vertical(1, 0.22), _vertical(-1, 0.22)),
)

function _transform(placement, (x, y))
    cx, cy = placement.center
    placement.mirror && (x = -x)
    rotation = placement.rotation
    return (cx + cosd(rotation) * x - sind(rotation) * y,
            cy + sind(rotation) * x + cosd(rotation) * y)
end

function _pin(component, index)
    count = length(component.pins)
    index in 1:count || throw(ArgumentError("invalid terminal $index on $(component.name)"))
    style = _is_mosfet(component) ? component.kind : component.symbol
    if haskey(SPECIAL_ANCHORS, style)
        index = component.symbol in MOS_VARIANTS && index == 4 ? 3 : index
        edge, tip = SPECIAL_ANCHORS[style][index]
        return (; edge, tip)
    end
    left = cld(count, 2)
    side = index <= left ? -1 : 1
    position, total = side == -1 ? (index, left) : (index - left, count - left)
    y = 0.42 * ((total + 1) / 2 - position)
    x = side * _halfwidth(component)
    return (edge = (x, y), tip = (x + side * 0.45, y), side = side)
end

function _component_named(drawing, name)
    match = findfirst(component -> component.name == name, drawing.components)
    match === nothing && throw(ArgumentError("unknown component `$name`"))
    return drawing.components[match]
end

function _visible_terminal(drawing, (name, index))
    component = _component_named(drawing, name)
    return (name, component.symbol in MOS_VARIANTS && index == 4 ? 3 : index)
end

function _terminal(drawing, (name, index))
    component = _component_named(drawing, name)
    pin = _pin(component, index)
    at = _transform(component.placement, pin.tip)
    direction = sign.(at .- _transform(component.placement, pin.edge))
    return (; at, direction, net = component.nets[index])
end

"""Return the world coordinate of an Amber terminal's wire anchor."""
anchor(drawing::Schematic, name, index::Integer) = _terminal(drawing, (string(name), index)).at

"""Return the wire anchor for a pin by its displayed name."""
function anchor(drawing::Schematic, name, pin::Union{Symbol, AbstractString})
    component = _component_named(drawing, string(name))
    index = findfirst(==(string(pin)), component.pins)
    isnothing(index) && throw(ArgumentError("unknown pin `$pin` on `$name`"))
    return anchor(drawing, name, index)
end

"""List terminal indices, pin names and Amber nets in deterministic component order."""
function connectivity(drawing::Schematic)
    return [(device = component.name, kind = component.kind, terminal = index, pin = pin,
        net = drawing.nets[component.nets[index]], ground = component.nets[index] == drawing.ground)
        for component in drawing.components for (index, pin) in enumerate(component.pins)]
end

"""List the detail view's ports in declaration order, with their parent nets."""
schematic_ports(drawing::Schematic) = copy(drawing.ports)

include("structures.jl")
include("layout.jl")
include("render.jl")

end
