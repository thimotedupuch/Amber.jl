using AmberLearning
using LinearAlgebra
using Random
import Amber

# Use the same teacher and inputs for all depths at a given width. Around zero
# both students have the same linearization, I + noise, in every block.
function depth_problem(width, depth, residual, samples, seed)
    rng = Xoshiro(seed)
    x = 0.15 .* randn(rng, width, samples)
    teacher = DenseCrossbar(width, width)
    teacher_weights = I + 0.5 .* randn(rng, width, width) ./ sqrt(width)
    y = forward(teacher, conductance_parameters(teacher, teacher_weights), x)
    block = DenseCrossbar(width, width)
    model = Sequential(ntuple(_ -> residual ? Residual(block) : block, depth)...)
    weights = ntuple(depth) do _
        noise = 0.2 .* randn(rng, width, width) ./ sqrt(width * depth)
        residual ? noise : I + noise
    end
    parameters = conductance_parameters(model, weights; floor = 50e-6)
    return (; model, parameters, x, y)
end

function depth_trial(problem, parameters, controls, solver)
    (; model, x, y) = problem
    phase_duration = controls.phase_duration
    loss = output_peak = 0.0
    gradient = map(layer -> map(zero, layer), parameters)
    branch_peak = zeros(length(parameters))
    delta_peak = zeros(length(parameters))
    for k in axes(x, 2)
        target = y[:, k]
        # Regenerate and restart the entire transient, including the sample holds.
        circuit = generate_adjoint(model, parameters, x[:, k]; target, controls...)
        result = simulate_adjoint(circuit; solver...)
        loss += sum(abs2, result.output - target) / 2
        output_peak = max(output_peak, maximum(abs, result.output))
        trace = result.trace
        t = searchsortedlast(trace.axis, phase_duration)
        for l in eachindex(parameters)
            for bank in keys(parameters[l])
                gradient[l][bank] .+= result.gradient[l][bank] ./ size(x, 2)
            end
            # The branch limiter sees the difference of the two TIA voltages.
            voltage(part, i, j) = Amber.ustrip(Amber.V,
                Amber.voltage(trace, Symbol(:layer_, l, :_, part, :_, i))[j])
            for i in axes(x, 1)
                z = voltage(:tia_out, 2i - 1, t) - voltage(:tia_out, 2i, t)
                branch_peak[l] = max(branch_peak[l], abs(tanh(z)))
                delta_peak[l] = max(delta_peak[l], abs(voltage(:delta, i, length(trace.axis))))
            end
        end
    end
    return (; loss = loss / size(x, 2), gradient, branch_peak, delta_peak, output_peak)
end

depth_dot(a, b) = sum(dot(x, y) for (x, y) in zip(a, b))
depth_shift(p, d, h) = map((a, b) -> map((x, y) -> x .+ h .* y, a, b), p, d)

# Move one device by one level, selecting the largest feasible predicted gain.
function depth_write(parameters, gradient, grid)
    updated = deepcopy(parameters)
    best = 0.0
    write = nothing
    for l in eachindex(parameters), bank in keys(parameters[l])
        values = parameters[l][bank]
        for i in eachindex(values)
            g = gradient[l][bank][i]
            level = searchsortedfirst(grid, values[i])
            next = level - Int(sign(g))
            if abs(g) > best && next in eachindex(grid)
                best = abs(g)
                write = (; layer = l, bank, index = i, from = values[i], to = grid[next])
            end
        end
    end
    if !isnothing(write)
        updated[write.layer][write.bank][write.index] = write.to
    end
    return updated, write
end

"""Compare one proposed write and centered directional derivatives on fresh circuit runs."""
function depth_point(width, depth, residual; samples = 2, seed = 41, phase_duration = 1e-4,
        directions = 2, steps = (1e-6, 1e-7), solver = (;), learning_rate = 1e-7,
        switch_resistance = 0.1, amplifier_limit = Inf, levels = nothing, bounds = (0.0, 2e-3))
    controls = (; phase_duration, switch_resistance, amplifier_limit)
    samples > 0 || throw(ArgumentError("samples must be positive"))
    isfinite(learning_rate) && learning_rate > 0 || throw(ArgumentError("invalid learning rate"))
    problem = depth_problem(width, depth, residual, samples, seed)
    (; model, parameters, x, y) = problem
    if !isnothing(levels)
        lo, hi = bounds
        levels isa Integer && levels >= 2 && 0 <= lo < hi < Inf ||
            throw(ArgumentError("expected at least two levels and finite ordered bounds"))
        grid = range(lo, hi; length = levels)
        quantize(g) = grid[1 + round(Int, (clamp(g, lo, hi) - lo) / step(grid))]
        parameters = map(layer -> map(bank -> quantize.(bank), layer), parameters)
    end
    ideal = software_gradient(model, parameters, x, y)
    trial(p) = depth_trial(problem, p, controls, solver)
    measured = trial(parameters)
    layers = map(eachindex(parameters)) do l
        a, b = ideal.gradient[l], measured.gradient[l]
        na, nb = sqrt(depth_dot(a, a)), sqrt(depth_dot(b, b))
        small = min(na, nb) < 1e-10
        (; layer = l, ideal_norm = na, circuit_norm = nb, near_zero = small,
            cosine = small ? missing : depth_dot(a, b) / (na * nb),
            ratio = small ? missing : nb / na, delta_peak = measured.delta_peak[l],
            branch_peak = measured.branch_peak[l], saturated = measured.branch_peak[l] >= 0.95)
    end
    write = nothing
    rate = missing
    if isnothing(levels)
        # Limit the maximum change to 10 µS so both banks stay strictly positive.
        peak = maximum(maximum(abs, bank) for layer in measured.gradient for bank in layer)
        rate = min(learning_rate, 10e-6 / peak)
        updated = depth_shift(parameters, measured.gradient, -rate)
    else
        updated, write = depth_write(parameters, measured.gradient, grid)
        directions = 0 # Continuous probes would leave the programming grid.
    end
    after = trial(updated).loss
    rng = Xoshiro(seed + 1)
    checks = NamedTuple[]
    for direction in 1:directions
        scale = inv(sqrt(2depth * width^2))
        d = map(layer -> map(bank -> scale .* rand(rng, (-1, 1), size(bank)), layer), parameters)
        projection(g) = sum(map(depth_dot, g, d))
        for h in steps
            0 < h * scale < 50e-6 || throw(ArgumentError("probe exceeds conductance margin"))
            plus = trial(depth_shift(parameters, d, h)).loss
            minus = trial(depth_shift(parameters, d, -h)).loss
            push!(checks, (; direction, h, ideal = projection(ideal.gradient),
                adjoint = projection(measured.gradient), centered = (plus - minus) / (2h)))
        end
    end
    return (; width, depth, residual, samples, seed, controls..., solver, levels, bounds, write,
        gain = measured.loss - after, latency_per_sample = 4phase_duration,
        adders = residual ? 3width * depth : 0, output_peak = measured.output_peak,
        layers, checks, rate, before = measured.loss, after, descended = after < measured.loss)
end

# One row per layer and probe. Discrete and unprobed runs have blank probe fields.
function depth_csv(path, results; append = false)
    open(path, append ? "a" : "w") do io
        header = !append
        for p in results
            probes = isempty(p.checks) ? (nothing,) : p.checks
            for layer in p.layers, probe in probes
                row = (; p.width, p.depth, p.residual, p.samples, p.seed, p.phase_duration,
                    p.switch_resistance, p.amplifier_limit,
                    max_step = get(p.solver, :max_step, p.phase_duration / 100),
                    p.latency_per_sample, p.adders, p.output_peak, p.levels,
                    lower = first(p.bounds), upper = last(p.bounds),
                    write_layer = isnothing(p.write) ? missing : p.write.layer,
                    bank = isnothing(p.write) ? missing : p.write.bank,
                    index = isnothing(p.write) ? missing : p.write.index,
                    from = isnothing(p.write) ? missing : p.write.from,
                    to = isnothing(p.write) ? missing : p.write.to,
                    p.rate, p.before, p.after, p.gain, p.descended, layer...,
                    direction = isnothing(probe) ? missing : probe.direction,
                    h = isnothing(probe) ? missing : probe.h,
                    ideal = isnothing(probe) ? missing : probe.ideal,
                    adjoint = isnothing(probe) ? missing : probe.adjoint,
                    centered = isnothing(probe) ? missing : probe.centered)
                header && println(io, join(keys(row), ','))
                header = false
                println(io, join((isnothing(v) || ismissing(v) ? "" : v for v in row), ','))
            end
        end
    end
end

"""Vary each circuit control separately, using the last phase as the reference."""
function depth_sweep(; widths = (4, 8), depths = (1, 2, 4, 8), phases = (1e-6, 1e-4),
        switches = (), limits = (), architectures = (false, true), csv = nothing,
        solver = (;), refine = true, kwargs...)
    results = NamedTuple[]
    function record(point)
        isnothing(csv) || depth_csv(csv, (point,); append = !isempty(results))
        push!(results, point)
        println((; point.width, point.depth, point.residual, point.phase_duration,
            point.switch_resistance, point.amplifier_limit, point.before, point.after))
        flush(stdout)
    end
    settings = [(t, 0.1, Inf) for t in phases]
    append!(settings, ((last(phases), r, Inf) for r in switches))
    append!(settings, ((last(phases), 0.1, a) for a in limits))
    for width in widths, depth in depths, residual in architectures
        for (phase_duration, switch_resistance, amplifier_limit) in unique(settings)
            run(options) = depth_point(width, depth, residual; phase_duration, switch_resistance,
                amplifier_limit, solver = options, kwargs...)
            point = try
                run(solver)
            catch err
                refine && err isa Amber.ConvergenceError || rethrow()
                max_step = get(solver, :max_step, phase_duration / 100) / 5
                @warn "Transient failed, retrying on a finer grid" width depth residual phase_duration switch_resistance amplifier_limit max_step
                record(run(merge(solver, (; max_step))))
                continue
            end
            record(point)
            if refine && !point.descended
                max_step = get(solver, :max_step, phase_duration / 100) / 2
                record(run(merge(solver, (; max_step))))
            end
        end
    end
    return results
end

abspath(PROGRAM_FILE) == (@__FILE__) && depth_sweep(; csv = "adjoint_depth.csv")
