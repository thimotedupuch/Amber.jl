struct DelayPort
    delay::Float64
    row::Int
    controls::NTuple{4, Int32}
end

function _delay_ports(cc)
    ports = DelayPort[]
    for batch in cc.parameters.batches
        batch isa PrimitiveBatch{Val{:behavioral_voltage_source}} || continue
        for (i, parameters) in enumerate(batch.parameters)
            law = parameters.voltage
            law isa DelayLineVoltage || continue
            controls = ntuple(j -> batch.terminals[j + 2][i], 4)
            push!(ports, DelayPort(law.delay, Int(batch.branch_unknowns[i]), controls))
        end
    end
    return ports
end

function _outgoing_wave(port, state)
    a, b, c, d = port.controls
    return 2 * (_workspace_value(state, a) - _workspace_value(state, b)) -
        (_workspace_value(state, c) - _workspace_value(state, d))
end

function _stamp_delay_ac!(matrix, ports, frequency)
    for port in ports
        change = cispi(-2 * frequency * port.delay) - 1
        for (column, coefficient) in zip(port.controls, (-2, 2, 1, -1))
            column == 0 && continue
            matrix[port.row, column] += coefficient * change
        end
    end
    return matrix
end

function _delay_forcing(ports, times, waves, left_waves, time, size; left = false)
    forcing = zeros(size)
    for (i, port) in enumerate(ports)
        query = time - port.delay
        tolerance = 8eps(max(abs(time), port.delay))
        lower = searchsortedlast(times, query + tolerance)
        if lower == 0
            value = first(waves)[i]
        elseif query <= times[lower] + tolerance || lower == length(times)
            value = (left ? left_waves : waves)[lower][i]
        else
            fraction = (query - times[lower]) / (times[lower + 1] - times[lower])
            value = (1 - fraction) * waves[lower][i] + fraction * left_waves[lower + 1][i]
        end
        forcing[port.row] = value
    end
    return forcing
end

# Waveform corners can return after any combination of line delays.
function _delay_events(events, ports, stop, limit)
    delays = unique(port.delay for port in ports)
    pending = copy(events)
    seen = Set(events)
    for time in pending
        for delay in delays
            next = time + delay
            if time < next <= stop && !(next in seen)
                length(pending) < limit ||
                    throw(AnalysisValidationError("delay-line waveform events exceed integration max_steps"))
                push!(seen, next)
                push!(pending, next)
            end
        end
    end
    return pending
end
