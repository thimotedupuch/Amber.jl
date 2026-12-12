# Work on electrical terminals, independent of symbol variants and device names.
_drain(m) = m.terminals[1]
_gate(m) = m.terminals[2]
_source(m) = m.terminals[3]

function _unique_mos(predicate, devices)
    matches = filter(predicate, devices)
    return length(matches) == 1 ? only(matches) : nothing
end

function _differential_group(pair, tail, devices)
    # Columns use drain coordinates. Two rows sharing a column form a stack.
    group = Tuple{String, Float64, Float64, Bool}[]
    put(m, x, y, mirrored) = push!(group, (m.name, x, y, mirrored))
    above = map(pair) do input
        _unique_mos(m -> m.kind == input.kind && _source(m) == _drain(input), devices)
    end
    latch = all(!isnothing, above) && _gate(above[1]) == _drain(above[2]) &&
        _gate(above[2]) == _drain(above[1])
    center = latch ? 8.0 : 4.5
    direction = tail.kind === :nmos ? 1 : -1
    put(tail, center, latch ? 0 : 3, false)
    for (i, input) in enumerate(pair)
        right = i == 2
        side = right ? 1 : -1
        x = center + side * (latch ? 2 : 1.5)
        y = (latch ? 0 : 3) + 3direction
        put(input, x, y, right)
        if latch
            switch = above[i]
            put(switch, x, y + 3direction, !right)
            load = _unique_mos(devices) do m
                m.kind != input.kind && _drain(m) == _drain(switch) && _gate(m) == _gate(switch)
            end
            isnothing(load) || put(load, x, y + 6direction, !right)
            for (offset, net) in ((3, _drain(switch)), (6, _drain(input)))
                reset = _unique_mos(devices) do m
                    m.kind != input.kind && _drain(m) == net && _gate(m) == _gate(tail)
                end
                isnothing(reset) || put(reset, x + side * offset, y + 6direction, right)
            end
            continue
        end
        fold = _unique_mos(m -> m.kind != input.kind && _source(m) == _drain(input), devices)
        load = _unique_mos(m -> m.kind != input.kind && _drain(m) == _drain(input), devices)
        if !isnothing(fold) && !isnothing(load)
            outer = center + side * 4.5
            put(load, outer, y + 3direction, right)
            put(fold, outer, y, right)
            cascode = _unique_mos(m -> m.kind == input.kind && _drain(m) == _drain(fold), devices)
            isnothing(cascode) && continue
            put(cascode, outer, y - 3direction, right)
            sink = _unique_mos(m -> m.kind == input.kind && _drain(m) == _source(cascode), devices)
            isnothing(sink) || put(sink, outer, y - 6direction, right)
        elseif !isnothing(above[i])
            put(above[i], x, y + 3direction, right)
        elseif !isnothing(load)
            put(load, x, y + 3direction, right)
        end
    end
    return group
end

function _structure_placements!(placements, specs, ground)
    devices = filter(m -> m.kind in MOSFETS, specs)
    used = Set{String}()
    offset = 0.0
    function place(group)
        names = first.(group)
        allunique(names) && isdisjoint(names, used) || return
        # A pinned transistor translates its entire group when possible.
        pinned = findfirst(item -> haskey(placements, item[1]), group)
        dx, dy = offset, 0.0
        if pinned !== nothing
            name, x, y, mirror = group[pinned]
            px, py = placements[name].center
            dx, dy = px - x - (mirror ? 0.25 : -0.25), py - y
        end
        for (name, x, y, mirror) in group
            get!(placements, name, Placement(dx + x + (mirror ? 0.25 : -0.25), dy + y; mirror))
        end
        union!(used, names)
        offset = max(offset, dx + maximum(item -> item[2], group) + 4)
    end

    for tail in devices
        tail.name in used && continue
        net = _drain(tail)
        net in (ground, _source(tail)) && continue
        pair = filter(m -> m.kind == tail.kind && _source(m) == net, devices)
        length(pair) == 2 || continue
        _gate(pair[1]) != _gate(pair[2]) && _drain(pair[1]) != _drain(pair[2]) || continue
        place(_differential_group(pair, tail, devices))
    end

    for m in devices
        m.name in used && continue
        if _gate(m) == _drain(m)
            mirror = filter(devices) do other
                other.kind == m.kind && _source(other) == _source(m) &&
                    _gate(other) == _gate(m) && other.name ∉ used
            end
            length(mirror) >= 2 && place([(part.name, 3i, 0, i == 1) for (i, part) in enumerate(mirror)])
        elseif m.kind === :nmos
            p = _unique_mos(devices) do other
                other.kind === :pmos && _gate(other) == _gate(m) &&
                    _drain(other) == _drain(m) && _source(other) != _source(m)
            end
            isnothing(p) || place([(m.name, 0, 0, false), (p.name, 0, 3, false)])
        end
    end

    # Remaining unbranched MOS stacks, including isolated cascodes.
    for m in devices
        m.name in used && continue
        _drain(m) == ground && continue
        next = _unique_mos(devices) do other
            other.kind == m.kind && _source(other) == _drain(m) &&
                other.name != m.name && other.name ∉ used
        end
        isnothing(next) && continue
        count(other -> _drain(other) == _drain(m), devices) == 1 || continue
        place([(m.name, 0, 0, false), (next.name, 0, m.kind === :nmos ? 3 : -3, false)])
    end
end
