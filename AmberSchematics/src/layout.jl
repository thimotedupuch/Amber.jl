const SOURCE_KINDS = (:voltage_source, :current_source)

function _net_depths(specs, ground, inputs)
    neighbors = Dict{Int, Vector{Int}}()
    seeds = copy(inputs)
    for spec in specs
        signal = unique(filter(!=(ground), spec.terminals))
        for net in signal
            get!(neighbors, net, Int[])
        end
        # A star gives a stable traversal for both two-terminal parts and blocks.
        for net in Iterators.drop(signal, 1)
            push!(neighbors[first(signal)], net)
            push!(neighbors[net], first(signal))
        end
        spec.kind in SOURCE_KINDS && !isempty(signal) && push!(seeds, first(signal))
    end
    isempty(neighbors) && return Dict{Int, Int}()
    # Start with driven nets and ports, then cover disconnected groups in net order.
    unique!(filter!(net -> haskey(neighbors, net), seeds))
    depths = Dict(net => 0 for net in seeds)
    pending = copy(seeds)
    cursor = 1
    for root in sort!(collect(keys(neighbors)))
        if isempty(pending) || (cursor > length(pending) && !haskey(depths, root))
            depths[root] = isempty(depths) ? 0 : maximum(values(depths)) + 1
            push!(pending, root)
        end
        while cursor <= length(pending)
            net = pending[cursor]
            cursor += 1
            for other in neighbors[net]
                haskey(depths, other) && continue
                depths[other] = depths[net] + 1
                push!(pending, other)
            end
        end
    end
    return depths
end

function _flow_slot(spec, ground, depths, pitch)
    levels = [depths[net] for net in spec.terminals if net != ground]
    if spec.kind === :subcircuit && length(spec.terminals) == 2 &&
            spec.terminals[2] == ground && !isempty(levels)
        return ((only(levels) + 0.75) * pitch, 0.0, 0)
    end
    if spec.symbol in TWO_PIN_SYMBOLS && length(spec.terminals) == 2
        a, b = spec.terminals
        if xor(a == ground, b == ground)
            return (only(levels) * pitch, -1.8, a == ground ? 90 : 270)
        elseif a != ground && depths[a] != depths[b]
            return ((depths[a] + depths[b]) * pitch / 2, 0.0, depths[a] < depths[b] ? 0 : 180)
        end
    end
    column = isempty(levels) ? 0 : minimum(levels)
    return (column * pitch, 1.8, 0)
end

function _place_components(specs, placements, labels, net_captions, columns, layout, ground, inputs)
    captions = [_caption_lines(get(labels, spec.name, spec.label)) for spec in specs]
    maxlabel = maximum(length, Iterators.flatten(captions))
    maxpins = maximum(spec -> length(spec.pins), specs)
    maxpin = maximum((length(pin) for spec in specs for pin in spec.pins); init = 0)
    maxnet = maximum(length, net_captions; init = 0)
    spacing_x = max(5.0 + 0.32maxnet + 0.28maxpin, 1.0 + 0.23maxlabel)
    spacing_y = max(3.4, 1.8 + 0.42cld(maxpins, 2)) + 0.3 * (maximum(length, captions) - 1)
    component(spec, placement) = Component(spec.name, spec.kind, spec.symbol,
        get(labels, spec.name, spec.label), spec.terminals, spec.pins, placement)
    if layout === :grid
        return [component(spec, get(placements, spec.name, Placement(column * spacing_x, -row * spacing_y)))
            for (index, spec) in enumerate(specs) for (row, column) in (divrem(index - 1, columns),)]
    end

    depths = _net_depths(specs, ground, inputs)
    pitch = max(3.4, 2.5 + 0.18maxpin, 1.0 + 0.13maxlabel)
    occupied = [_footprint(component(spec, placements[spec.name]))
        for spec in specs if haskey(placements, spec.name)]
    components = Component[]
    for spec in specs
        if haskey(placements, spec.name)
            push!(components, component(spec, placements[spec.name]))
            continue
        end
        x, y, rotation = _flow_slot(spec, ground, depths, pitch)
        step = y < 0 ? -2.55 : 2.55
        candidate = component(spec, Placement(x, y; rotation))
        footprint = _footprint(candidate)
        while any(box -> _boxes_overlap(footprint, box; gap = 0.14), occupied)
            y += step
            candidate = component(spec, Placement(x, y; rotation))
            footprint = _footprint(candidate)
        end
        push!(components, candidate)
        push!(occupied, footprint)
    end
    return components
end

function _footprint(component)
    low, high = _component_box(component)
    pins = [_transform(component.placement, _pin(component, index).tip)
        for index in _visible_pins(component)]
    return _path_box([low, high, pins...]; padding = 0.0)
end

function _add_route!(drawing, links, net, points, from, to)
    push!(drawing.routes, (net, points))
    push!(get!(links, from, Terminal[]), to)
    push!(get!(links, to, Terminal[]), from)
end

function _connected_terminals(links, start)
    visited = Set{Terminal}()
    pending = [start]
    while !isempty(pending)
        terminal = pop!(pending)
        terminal in visited && continue
        push!(visited, terminal)
        append!(pending, get(links, terminal, ()))
    end
    return visited
end

function _simplify_route(points)
    path = Coordinate[]
    for point in points
        !isempty(path) && point == last(path) && continue
        if length(path) >= 2 && (path[end-1][1] == point[1] || path[end-1][2] == point[2]) &&
                _on_segment(last(path), path[end-1], point)
            path[end] = point
        else
            push!(path, point)
        end
    end
    return path
end

function _short_route(start, stop, boxes, blocked)
    a, b = start.at, stop.at
    a == b && return nothing
    x, y = (a .+ b) ./ 2
    channels(axis, mid) = unique((mid, a[axis] + 0.38, a[axis] - 0.38,
        b[axis] + 0.38, b[axis] - 0.38))
    options = [
        [a, (a[1], b[2]), b], [a, (b[1], a[2]), b],
        ([a, (at, a[2]), (at, b[2]), b] for at in channels(1, x))...,
        ([a, (a[1], at), (b[1], at), b] for at in channels(2, y))...,
    ]
    paths = unique!(_simplify_route.(options))
    distance(path) = sum(sum(abs, q .- p) for (p, q) in zip(path, @view path[2:end]))
    sort!(paths; by = path -> (length(path), distance(path)))
    for path in paths
        sign.(path[2] .- a) == start.direction || continue
        sign.(path[end-1] .- b) == stop.direction || continue
        segments = zip(path, @view path[2:end])
        all(segments) do (p, q)
            all(box -> !_boxes_overlap(_path_box((p, q); padding = 0.05), box; gap = 0.0), boxes) &&
                all(blocked) do (net, c, d)
                    net == start.net || !_boxes_overlap(_path_box((p, q); padding = 0.065),
                        _path_box((c, d); padding = 0.065); gap = 0.0)
                end
        end || continue
        return path
    end
    return nothing
end

function _route_nearby!(drawing, links, bynet)
    boxes = _component_box.(drawing.components)
    blocked = _segments(drawing)
    for net in sort!(collect(keys(bynet)))
        net == drawing.ground && continue
        terminals = bynet[net]
        anchors = [_terminal(drawing, terminal) for terminal in terminals]
        pairs = [(sum(abs, anchors[i].at .- anchors[j].at), i, j)
            for i in eachindex(terminals) for j in 1:i-1]
        sort!(pairs)
        for (distance, i, j) in pairs
            distance > 8 && break
            from, to = terminals[i], terminals[j]
            to in _connected_terminals(links, from) && continue
            path = _short_route(anchors[i], anchors[j], boxes, blocked)
            path === nothing && continue
            _add_route!(drawing, links, net, path, from, to)
            append!(blocked, ((net, p, q) for (p, q) in zip(path, @view path[2:end])))
        end
    end
end

function _mark_ground_stubs!(drawing, bynet)
    any(port -> port.ground, drawing.ports) && return
    segments = _segments(drawing)
    occupied = Tuple{Coordinate, Coordinate}[]
    for terminal in get(bynet, drawing.ground, ())
        pin = _terminal(drawing, terminal)
        pin.direction == (0, -1) || continue
        isempty(_ground_issues(drawing, pin.at, segments)) || continue
        stem, bars = _ground_paths(pin.at)
        # Keep independent ground symbols clear of each other, even on the same net.
        box = _path_box(collect(Iterators.flatten((stem, bars...))))
        any(other -> _boxes_overlap(box, other), occupied) && continue
        push!(occupied, box)
        push!(drawing.markers, (drawing.ground, pin.at))
    end
end
