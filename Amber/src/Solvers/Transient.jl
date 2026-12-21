# The constraint projection is affine. With rates supplied, apply its
# derivative to a state direction and the prescribed voltage directions.
function _apply_initial_conditions!(z, cc; rates = nothing)
    # Solve voltage differences as connected constraint graphs. Anchored
    # components retain ground; free components retain their mean voltage.
    edges = [Tuple{Int, Float64}[] for _ in 0:cc.n]
    function constraint(a, b, value)
        isfinite(value)||throw(AnalysisValidationError("initial voltages must be finite"))
        push!(edges[b + 1], (a, value))
        return push!(edges[a + 1], (b, -value))
    end
    has_initial = false
    for (index, batch) in enumerate(cc.parameters.batches)
        batch isa PrimitiveBatch{Val{:capacitor}}||continue
        for device in eachindex(batch.parameters)
            p = batch.parameters[device]
            hasproperty(p, :initial_voltage)||continue
            has_initial = true
            constraint(Int(batch.terminals[1][device]), Int(batch.terminals[2][device]), rates === nothing ?
                Float64(p.initial_voltage) : get(rates, ParameterLocation(index, device, :initial_voltage), 0.0))
        end
    end
    has_initial||return z
    for (index, batch) in enumerate(cc.parameters.batches)
        batch isa PrimitiveBatch{Val{:voltage_source}}||continue
        for device in eachindex(batch.parameters)
            p = batch.parameters[device]
            iszero(get(p, :series_resistance, 0.0))||continue
            constraint(Int(batch.terminals[1][device]), Int(batch.terminals[2][device]), rates === nothing ?
                Float64(get(p, :dc, 0.0)) : get(rates, ParameterLocation(index, device, :dc), 0.0))
        end
    end
    visited = falses(cc.n + 1); offsets = zeros(cc.n + 1)
    for root in 0:cc.n
        visited[root + 1]&&continue
        component = Int[root]; visited[root + 1] = true
        for node in component
            for (neighbor, delta) in edges[node + 1]
                expected = offsets[node + 1] + delta
                if visited[neighbor + 1]
                    isapprox(offsets[neighbor + 1], expected; atol = 1.0e-12, rtol = 1.0e-10)||
                        throw(AnalysisValidationError("inconsistent capacitor initial voltages or ideal source constraints"))
                else
                    offsets[neighbor + 1] = expected; visited[neighbor + 1] = true; push!(component, neighbor)
                end
            end
        end
        shift = root == 0 ? 0.0 : sum(z[node] - offsets[node + 1] for node in component) / length(component)
        for node in component
            node == 0||(z[node] = offsets[node + 1] + shift)
        end
    end
    return z
end

function transient(c, p::Pair; overrides = nothing, kw...)
    cc = compile(c); updates = _override_pairs(overrides)
    updated = isempty(updates) ? cc : with_parameters(cc, (String(first(update)) => last(update) for update in updates)...)
    return _transient(updated, p; overrides, kw...)
end
function _waveform_events(cc, t0, t1)
    events = Float64[]
    for batch in cc.parameters.batches
        batch isa PrimitiveBatch || continue
        kind = _batch_kind(batch)
        kind in (:voltage_source, :current_source)||continue
        for parameters in batch.parameters
            waveform = get(parameters, :waveform, nothing)
            if waveform isa Step
                push!(events, waveform.at); waveform.rise > 0&&push!(events, waveform.at + waveform.rise)
            elseif waveform isa PWL
                append!(events, waveform.times)
            elseif waveform isa Exponential
                push!(events, waveform.rise_delay)
                isfinite(waveform.fall_delay) && push!(events, waveform.fall_delay)
            elseif waveform isa Pulse
                period = inv(waveform.frequency); first_cycle = max(0, floor(Int, (t0 - waveform.delay) / period) - 1); last_cycle = ceil(Int, (t1 - waveform.delay) / period) + 1
                for cycle in first_cycle:last_cycle
                    start = waveform.delay + cycle * period
                    append!(events, (start, start + waveform.rise, start + waveform.duty_cycle * period, start + waveform.duty_cycle * period + waveform.fall))
                end
            end
        end
    end
    # Retain a corner at the stop, including roundoff-equivalent timestamps.
    # It must restart BDF just like an interior corner; excluding an exactly
    # equal endpoint otherwise changes the final integration order by an ulp.
    tolerance = 32eps(max(abs(t0), abs(t1)))
    filter!(time -> t0 < time <= t1 + tolerance, events)
    return min.(events, t1)
end

function _merge_time_grid(times, nominal_step; preferred = Set{Float64}())
    sorted = sort!(Float64.(times)); merged = Float64[]; tolerance = max(eps(maximum(abs, sorted)) * 16, nominal_step * 1.0e-10)
    for time in sorted
        if isempty(merged)||time - last(merged) > tolerance
            push!(merged, time)
        elseif time in preferred
            # Preserve requested output timestamps when a waveform corner or
            # integration boundary differs from them by only roundoff.
            merged[end] = time
        end
    end
    return merged
end

function _initial_transient_state(cc, initial; temperature = 300.0, workspace = nothing, solver = SolverOptions(), time = 0.0)
    if initial isa DAEInitialCondition
        return _validated_dae_initial_state(cc,initial,time,temperature)
    elseif initial === :discharged
        z = zeros(cc.n)
    elseif initial isa AbstractVector
        length(initial) == cc.n||throw(DimensionMismatch("initial state does not match the compiled circuit"))
        all(isfinite, initial)||throw(AnalysisValidationError("initial state must be finite"))
        return Float64.(initial)
    elseif initial === nothing
        result = _require_converged(operating_point(cc; temperature, workspace, solver), "transient operating point")
        z = copy(result.values[:, 1])
    else
        throw(AnalysisValidationError("initial must be nothing, :discharged, a state vector, or a DAEInitialCondition"))
    end
    return _apply_initial_conditions!(z, cc)
end

# Prescribed waveform corners only need grid boundaries. A bracketing solve is
# necessary solely for state-controlled switches with an actual event to locate.
function _has_state_switch_events(cc)
    for batch in cc.parameters.batches
        batch isa PrimitiveBatch{Val{:switch}} || continue
        for p in batch.parameters
            p.model isa SmoothSwitch && iszero(p.model.charge_injection) && continue
            return true
        end
    end
    return false
end

function _switch_crossings(cc, before, after)
    crossings = Tuple{Any, Int, Bool}[]
    for batch in cc.parameters.batches
        batch isa PrimitiveBatch{Val{:switch}}||continue
        for device in eachindex(batch.parameters)
            model = batch.parameters[device].model
            model isa SmoothSwitch&&iszero(model.charge_injection)&&continue
            p, n = batch.terminals[3][device], batch.terminals[4][device]
            old = _workspace_value(before, p) - _workspace_value(before, n) >= model.threshold
            new = _workspace_value(after, p) - _workspace_value(after, n) >= model.threshold
            old == new||push!(crossings, (batch, device, old&&!new))
        end
    end
    return crossings
end

function _event_charge(cc, crossings)
    charge = zeros(cc.n)
    for (batch, device, falling) in crossings
        falling||continue
        # Positive injection enters the held terminal from electrical ground.
        held = Int(batch.terminals[2][device])
        held == 0||(charge[held] += batch.parameters[device].model.charge_injection)
    end
    return charge
end

function _integration_indices(cc)
    indices = findall(!=(BranchCurrentUnknown), cc.topology.layout.kinds)
    for batch in cc.parameters.batches
        _batch_kind(batch) in (:inductor, :flux_inductor, :coupled_inductors)||continue
        append!(indices, Int.(batch.branch_unknowns))
        if _batch_kind(batch) === :coupled_inductors
            append!(indices, (Int(only(states)) for states in batch.state_unknowns))
        end
    end
    return indices
end

function _error_norm(high, low, previous, cc, options::IntegrationOptions, indices)
    error = 0.0
    for index in indices
        kind = cc.topology.layout.kinds[index]
        absolute = kind === BranchCurrentUnknown ? options.current_abstol :
            kind === DeviceStateUnknown ? options.state_abstol : options.voltage_abstol
        scale = absolute + options.reltol * max(abs(high[index]), abs(previous[index]))
        error = max(error, abs(high[index] - low[index]) / scale)
    end
    return error
end

function _transient(
        c, p::Pair; saveat = nothing, max_step = nothing, method = :bdf2, adaptive = true,
        reltol = nothing, abstol = nothing, maxiters = nothing, initial = nothing, event_mode = :exact,
        temperature = 300.0, solver = SolverOptions(), integration = IntegrationOptions(),
        failure_policy = :throw, overrides = nothing, recorder = nothing, step_recorder = nothing
    )
    p = _si_value(first(p), Unitful.s) => _si_value(last(p), Unitful.s)
    saveat = _si_value(saveat, Unitful.s)
    max_step = _si_value(max_step, Unitful.s)
    if reltol !== nothing || abstol !== nothing || maxiters !== nothing
        throw(AnalysisValidationError("transient no longer accepts ambiguous reltol/abstol/maxiters keywords; use solver=SolverOptions(...) for Newton convergence and integration=IntegrationOptions(...) for adaptive integration error"))
    end
    solver = _effective_solver(solver)
    reltol, abstol, maxiters, _ = _solver_values(solver)
    _validate_transient(p; saveat, max_step, method, event_mode, adaptive, integration, reltol, abstol, maxiters)
    _validate_integration(integration)
    failure_policy in (:throw, :return_partial)||throw(AnalysisValidationError("failure_policy must be :throw or :return_partial"))
    temperature = _si_value(temperature, Unitful.K)
    isfinite(temperature)&&temperature > 0||throw(AnalysisValidationError("temperature must be finite and positive"))
    cc = compile(c); workspace = SimulationWorkspace(cc)
    delay_ports = _delay_ports(cc)
    has_delay = !isempty(delay_ports)
    has_delay && step_recorder !== nothing &&
        throw(AnalysisValidationError("transient adjoints do not support ideal transmission lines"))
    step_mode = has_delay ? :delay_line : :time
    integration_indices = _integration_indices(cc)
    t0, t1 = Float64(first(p)), Float64(last(p)); span = t1 - t0
    use_adaptive = adaptive
    maximum_step = something(max_step, span / 10)
    if has_delay
        maximum_step = min(maximum_step, minimum(port.delay for port in delay_ports))
    end
    dt = use_adaptive ? min(maximum_step, max(integration.min_step, span / 100)) : maximum_step
    minimum_step = max(integration.min_step, eps(max(abs(t0), abs(t1))) * 32)
    waveform_events = event_mode === :exact ? _waveform_events(cc, t0, t1) : Float64[]
    source_corners = has_delay ? sort(waveform_events) : Float64[]
    if has_delay && !isempty(source_corners)
        waveform_events = _delay_events(source_corners, delay_ports, t1, integration.max_steps)
    end
    state_switch_events = event_mode === :exact && _has_state_switch_events(cc)
    output_targets = saveat === nothing ? Set{Float64}() : Set(vcat(t0, collect((t0 + saveat):saveat:t1), t1))
    grid = use_adaptive ? Float64[t1] : vcat(collect((t0 + dt):dt:t1), t1)
    saveat === nothing||append!(grid, filter(>(t0), collect(output_targets)))
    # The requested stop must win over a roundoff-equivalent grid point even
    # without saveat. Otherwise the loop takes an extra, near-zero final step.
    append!(grid, waveform_events)
    grid = _merge_time_grid(grid, dt; preferred = union(output_targets, Set([t1])))
    boundary_index = 1
    z = _initial_transient_state(cc, initial; temperature, workspace, solver, time=t0)
    recorder === nothing || recorder(t0, copy(z))
    times = Float64[t0]; states = [copy(z)]; orders = Int[0]
    waves = has_delay ? [map(port -> _outgoing_wave(port, z), delay_ports)] : Vector{Float64}[]
    left_waves = copy(waves)
    delay_history_times = Float64[t0]
    forcing_at(time; left = false) = has_delay ?
        _delay_forcing(delay_ports, delay_history_times, waves, left_waves, time, cc.n; left) : nothing
    save_sparse = saveat !== nothing
    saved_states = [copy(z)]; saved_indices = Int[1]
    total_iterations = 0; rejected = 0; attempts = 0; restart = true
    accepted_step_sizes = Float64[]; error_estimates = Float64[]; rejected_step_sizes = Float64[]
    failed_steps = Int[]; failed_residuals = Any[]; event_times = Float64[]
    failure_reason = nothing
    function step(previous, time, h, qhistory; guess = previous, alpha = inv(h), left = false)
        evaluation_time = time
        if has_delay && !isempty(source_corners)
            tolerance = 8eps(abs(time))
            first_corner = searchsortedfirst(source_corners, time - tolerance)
            last_corner = searchsortedlast(source_corners, time + tolerance)
            if first_corner <= last_corner
                evaluation_time = left ? prevfloat(source_corners[first_corner]) : source_corners[last_corner]
            end
        end
        return _newton(
            cc, guess, previous, evaluation_time, alpha;
            storage_history = qhistory, mode = step_mode, forcing = forcing_at(time; left),
            reltol, abstol, maxiters, temperature, workspace,
            voltage_abstol = solver.voltage_abstol, state_abstol = solver.state_abstol,
            line_search_minimum = solver.line_search_minimum, linear_solver = solver.linear_solver
        )
    end
    while last(times) < t1
        attempts += 1
        if attempts > integration.max_steps
            failure_reason = "transient exceeded integration max_steps"; push!(failed_steps, length(times) + 1); break
        end
        time = last(times)
        while boundary_index <= length(grid)&&grid[boundary_index] <= time
            boundary_index += 1
        end
        boundary = boundary_index <= length(grid) ? grid[boundary_index] : t1
        # Fixed steps use the precomputed grid directly. Repeated addition
        # can land a few ulps before a boundary and create a spurious tiny
        # step, followed by an unstable BDF step-size ratio.
        endpoint = use_adaptive ? min(time + dt, boundary, t1) : boundary
        boundary - endpoint <= 32eps(max(abs(time), abs(boundary)))&&(endpoint = boundary)
        h = endpoint - time
        h > 0||begin
            failure_reason = "transient cannot advance time"; push!(failed_steps, length(times) + 1); break
        end
        previous = z; qprevious = _storage(cc, previous; temperature, workspace)
        crossings = Tuple{Any, Int, Bool}[]; full = nothing; full_good = true
        # Bracket the first state-controlled threshold crossing on the actual
        # backward-Euler trajectory. Prescribed waveform corners also bound h.
        if state_switch_events
            full, it, full_good = step(previous, endpoint, h, qprevious); total_iterations += it
            crossings = full_good ? _switch_crossings(cc, previous, full) : crossings
            if !isempty(crossings)
                left = time; right = endpoint; right_state = full
                event_tolerance = max(minimum_step, h * 1.0e-9)
                for _ in 1:48
                    right - left <= event_tolerance&&break
                    middle = (left + right) / 2
                    trial, it, good = step(previous, middle, middle - time, qprevious); total_iterations += it
                    if !good
                        full_good = false; break
                    elseif isempty(_switch_crossings(cc, previous, trial))
                        left = middle
                    else
                        right = middle; right_state = trial
                    end
                end
                endpoint = right; h = endpoint - time; full = right_state
                crossings = _switch_crossings(cc, previous, full)
            end
        end
        at_corner = any(t -> abs(endpoint - t) <= max(32eps(max(abs(endpoint), abs(t))), dt * 1.0e-10), waveform_events)
        event = !isempty(crossings)||at_corner
        use_bdf2 = method === :bdf2&&length(states) >= 2&&!restart&&!event
        alpha = inv(h); qhistory = qprevious; order = 1
        if use_bdf2
            ratio = h / (times[end] - times[end - 1]); alpha = (1 + 2ratio) / ((1 + ratio) * h)
            qhistory = _bdf_storage_history(cc, previous, states[end - 1], ratio, h, alpha; temperature, workspace)
            order = 2
        end
        use_trapezoidal = method === :trapezoidal&&!restart&&!event
        if use_trapezoidal
            alpha = 2 / h
            static_previous = copy(_step_residual!(workspace, cc, previous, qprevious, time, 0.0; temperature, mode = step_mode))
            has_delay && (static_previous .-= forcing_at(time))
            qhistory = qprevious - static_previous / alpha
            order = 2
        end
        if full === nothing||use_bdf2||use_trapezoidal
            candidate, it, good = step(previous, endpoint, h, qhistory; alpha); total_iterations += it
        else
            candidate = full; good = full_good
        end
        good &= full_good
        midpoint = nothing
        error = 0.0
        if use_adaptive&&good
            if use_bdf2||use_trapezoidal
                if full === nothing
                    full, it, full_good = step(previous, endpoint, h, qprevious); total_iterations += it
                end
                error = _error_norm(candidate, full, previous, cc, integration, integration_indices); good &= full_good
            else
                half, it, half_good = step(previous, time + h / 2, h / 2, qprevious); total_iterations += it
                qhalf = _storage(cc, half; temperature, workspace)
                refined, it, refined_good = step(half, endpoint, h / 2, qhalf); total_iterations += it
                error = _error_norm(refined, candidate, previous, cc, integration, integration_indices)
                good &= half_good&&refined_good
                # At an event keep the bracketed one-step trajectory so that
                # root location, switching state, and injection agree.
                if !event
                    candidate = refined; midpoint = half; qhistory = qhalf; alpha = 2 / h
                end
            end
        end
        if !good||!isfinite(error)||error > 1
            rejected += 1; push!(rejected_step_sizes, h)
            if use_adaptive&&h > minimum_step
                dt = max(minimum_step, h * 0.5); continue
            end
            push!(failed_steps, length(times) + 1)
            r, _ = _step_residual_jacobian!(workspace, cc, candidate, qhistory, endpoint, alpha; temperature, mode = step_mode)
            has_delay && (r .-= forcing_at(endpoint))
            push!(failed_residuals, (row = isempty(r) ? 0 : argmax(abs.(r)), norm = norm(r, Inf)))
            failure_reason = "transient step failed convergence or integration tolerances"; break
        end
        if !isempty(crossings)
            injected = _event_charge(cc, crossings)
            if any(!iszero, injected)
                # Stamp charge in equation space. The complete storage matrix
                # distributes it across coupled capacitors and nonlinear devices.
                candidate, it, good = step(previous, endpoint, h, qprevious + injected; guess = candidate)
                total_iterations += it
                if !good
                    failure_reason = "switch charge injection did not converge"; push!(failed_steps, length(times) + 1); break
                end
            end
        end
        if has_delay
            left_state = candidate
            if at_corner
                left_state, it, good = step(previous, endpoint, h, qprevious; guess = candidate, left = true)
                total_iterations += it
                if !good
                    failure_reason = "delay-line left-limit step did not converge"
                    push!(failed_steps, length(times) + 1)
                    break
                end
            end
            if midpoint !== nothing
                push!(delay_history_times, time + h / 2)
                middle_wave = map(port -> _outgoing_wave(port, midpoint), delay_ports)
                push!(waves, middle_wave)
                push!(left_waves, middle_wave)
            end
            push!(delay_history_times, endpoint)
            push!(waves, map(port -> _outgoing_wave(port, candidate), delay_ports))
            push!(left_waves, map(port -> _outgoing_wave(port, left_state), delay_ports))
        end
        push!(accepted_step_sizes, h); use_adaptive && push!(error_estimates, error)
        event&&push!(event_times, endpoint)
        # Discrete adjoints need the accepted stencil, including the hidden
        # first half of a refined Euler step. Never record rejected trials.
        if step_recorder !== nothing
            beta = use_bdf2 ? (1 + ratio) / h : alpha
            gamma = use_bdf2 ? ratio^2 / ((1 + ratio) * h) : 0.0
            step_recorder(endpoint, candidate, alpha, beta, gamma, use_trapezoidal,
                midpoint, crossings, full)
        end
        z = candidate; recorder === nothing || recorder(endpoint, copy(z))
        push!(times, endpoint); push!(states, copy(z)); push!(orders, order)
        if save_sparse
            if endpoint in output_targets
                push!(saved_states, copy(z)); push!(saved_indices, length(times))
            end
            # BDF only needs two accepted states; unsaved internal steps must
            # not accumulate full circuit vectors over a long run with sparse output.
            length(states) > 2&&popfirst!(states)
        end
        restart = event
        if use_adaptive
            factor = error == 0 ? 2.0 : clamp(0.9 * error^(-0.5), 0.25, 2.0)
            dt = min(maximum_step, max(minimum_step, h * factor))
        end
    end
    analysis = Transient(
        t0 => t1; saveat, max_step, method, adaptive = use_adaptive, temperature,
        solver, initial = initial isa DAEInitialCondition ? copy(initial.state) : initial isa AbstractVector ? Float64.(initial) : initial, event_mode, integration, failure_policy, overrides
    )
    stats = Dict{Symbol, Any}(
        :converged => failure_reason === nothing, :iterations => total_iterations,
        :stepping_mode => use_adaptive ? :adaptive : :fixed,
        :local_error_control => use_adaptive,
        :integration_tolerances => use_adaptive ? (reltol=integration.reltol,
            voltage_abstol=integration.voltage_abstol,current_abstol=integration.current_abstol,
            state_abstol=integration.state_abstol) : nothing,
        :nonlinear_tolerances => (reltol=solver.reltol,voltage_abstol=solver.voltage_abstol,
            current_abstol=solver.current_abstol,state_abstol=solver.state_abstol),
        :maximum_step => maximum_step,
        :sampling_policy => saveat === nothing ? :accepted_steps : :integration_boundaries,
        :failed_steps => failed_steps, :failed_residuals => failed_residuals, :bdf_orders => orders,
        :event_times => event_times, :rejected_steps => rejected, :temperature => Float64(temperature),
        :accepted_step_sizes => accepted_step_sizes, :error_estimates => use_adaptive ? error_estimates : nothing,
        :rejected_step_sizes => rejected_step_sizes, :integration_method => method,
        :warnings => failure_reason === nothing ? String[] : [failure_reason]
    )
    initial isa DAEInitialCondition && (stats[:initialization] = initial.stats)
    if method === :trapezoidal || use_adaptive || (save_sparse && length(saved_indices) != length(times))
        # Saved samples need not share the integration stencil, and BE step
        # doubling also contains an unsaved midpoint. Trace derivatives must
        # therefore use the saved time axis rather than a fictitious BDF grid.
        stats[:integration_orders] = pop!(stats, :bdf_orders)
    end
    _finalize_stats!(stats; partial = true)
    failure_reason === nothing||failure_policy !== :throw||throw(ConvergenceError(failure_reason, stats))
    if save_sparse
        if last(saved_indices) != length(times)
            push!(saved_indices, length(times)); push!(saved_states, copy(z))
        end
        times = times[saved_indices]; values = hcat(saved_states...)
    else
        values = hcat(states...)
    end
    return SimulationResult(cc, analysis, times, values, stats)
end

simulate(c, a::Transient) = transient(
    c, a.interval; saveat = a.saveat, max_step = a.max_step,
    method = a.method, adaptive = a.adaptive, temperature = a.temperature, overrides = a.overrides,
    solver = a.solver, initial = a.initial, event_mode = a.event_mode, integration = a.integration,
    failure_policy = a.failure_policy
)
