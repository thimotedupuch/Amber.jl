include("hopfield_iris_figures.jl")

function gradient_comparison(result; betas = [0.025, 0.05, 0.1, 0.2])
    features, labels = iris_data()
    volts, train, _ = split_iris(features, labels, MersenneTwister(41))
    examples = [first(i for i in train if labels[i] == j) for j in 1:3]
    settings = (; centered = true, levels = 1_000_001)
    experiment = HopfieldCrossbar(4, 3, 3; settings...)
    h = 2.0e-8
    lo, hi = experiment.conductance_range
    experiment = program_memristors(experiment, clamp.(result.network.conductances, lo + 2h, hi - 2h))
    loss(network, i) = sum(abs2, hopfield_predict(network, view(volts, :, i)) .- target_voltages(labels[i])) / 2
    reference = map(eachindex(experiment.conductances)) do k
        high, low = copy(experiment.conductances), copy(experiment.conductances)
        high[k] += h
        low[k] -= h
        positive = program_memristors(experiment, high)
        negative = program_memristors(experiment, low)
        δ = (positive.conductances[k] - negative.conductances[k]) / experiment.reference_conductance
        return [(loss(positive, i) - loss(negative, i)) / δ for i in examples]
    end
    ref = transpose(hcat(reference...))
    return map(betas) do beta
        network = program_memristors(HopfieldCrossbar(4, 3, 3; beta, settings...), experiment.conductances)
        steps = [equilibrium_step(network, view(volts, :, i), target_voltages(labels[i])) for i in examples]
        centered = hcat([step.gradient for step in steps]...)
        forward = hcat([(step.nudged_drop .^ 2 .- step.free_drop .^ 2) ./ (2beta) for step in steps]...)
        return (;
            beta, centered = sqrt(sum(abs2, centered - ref) / sum(abs2, ref)),
            one_sided = sqrt(sum(abs2, forward - ref) / sum(abs2, ref)),
        )
    end
end

function comparison_figure(results)
    fig = Figure(size = (850, 495), figure_padding = 26)
    ax = Axis(
        fig[1, 1]; title = "Estimation du gradient sur Iris",
        subtitle = "69 cellules × 3 fleurs d’entraînement · référence par différences finies",
        xlabel = "Amplitude du nudge β", ylabel = "Erreur relative du gradient",
        xscale = log10, yscale = log10,
        xticks = ([r.beta for r in results], ["0,025", "0,05", "0,10", "0,20"])
    )
    beta = [r.beta for r in results]
    scatterlines!(
        ax, beta, [r.one_sided for r in results]; label = "EP à un seul signe",
        color = CLASS_COLORS[3], marker = :rect, linewidth = 3
    )
    scatterlines!(
        ax, beta, [r.centered for r in results]; label = "EP centré",
        color = CLASS_COLORS[1], linewidth = 3
    )
    axislegend(ax; position = :lt, framevisible = false)
    return fig
end

function cell_currents(network, trace)
    volts = [trace_voltage(trace, name) for name in network.state_nodes]
    return [
        1.0e6 * network.conductances[k] * (volts[a][t] - volts[b][t])
            for (k, (a, b)) in enumerate(network.cell_nodes), t in eachindex(trace.axis)
    ]
end

function crossbar_panel!(fig, row, column, frame, changes, dims, labels, title, scale)
    nx, ny = dims
    ax = Axis(
        fig[row, column]; title, xlabel = labels.x, ylabel = labels.y, yreversed = true,
        xticks = (1:nx, labels.columns), yticks = (1:ny, labels.rows), ygridvisible = false
    )
    matrix = lift(frame) do i
        permutedims(reshape(view(changes, :, i), ny, nx))
    end
    cells = heatmap!(ax, 1:nx, 1:ny, matrix; colormap = :balance, colorrange = (-scale, scale))
    Colorbar(fig[row, column + 1], cells; label = "ΔI (µA)", width = 12)
    return ax
end

function relaxation_video(result, path; frames_dir = nothing)
    inputs, target = result.input, result.target
    network = program_memristors(
        HopfieldCrossbar(
            4, 3, 3; centered = true,
            probes = eachindex(result.network.cell_names)
        ), result.network.conductances
    )
    phase = 0.0015
    response = equilibrium_trace(
        network, inputs, target; phase_duration = phase,
        steps_per_phase = 180, initial = :discharged
    )
    trace = response.trace
    time = trace.axis .* 1.0e3
    boundaries = 1.0e3 .* phase .* (1:3)
    free = searchsortedlast(time, boundaries[1])
    currents = cell_currents(network, trace)
    changes = currents .- currents[:, free]
    n_input = 60

    fig = Figure(size = (1100, 770), figure_padding = 24)
    frame = Observable(1)
    status = lift(frame) do i
        phase_id = searchsortedlast(boundaries, time[i]) + 1
        names = ("Phase libre", "Nudge positif (+β)", "Retour à l’équilibre libre", "Nudge négatif (−β)")
        "$(names[phase_id])  ·  t = $(replace(string(round(time[i]; digits = 3)), "." => ",")) ms"
    end
    Label(fig[1, 1:4], "Relaxation du crossbar de Hopfield · Iris"; fontsize = 28, font = :bold, halign = :left)
    Label(fig[2, 1:4], status; fontsize = 20, color = CLASS_COLORS[1], font = :bold, halign = :left)

    rails = ["Lₛ+", "Lₛ−", "lₛ+", "lₛ−", "Lₚ+", "Lₚ−", "lₚ+", "lₚ−", "b+", "b−"]
    hidden = ["H1", "H2", "H3"]
    classes = ["S", "Ve", "Vi"]
    input = view(changes, 1:n_input, :)
    recurrent = view(changes, (n_input + 1):size(changes, 1), :)
    crossbar_panel!(
        fig, 3, 1, frame, input, (10, 6),
        (; x = "Rails d’entrée et biais", y = "Neurones", columns = rails, rows = vcat(hidden, classes)),
        "Crossbar d’entrée", maximum(abs, view(input, :, free:size(input, 2)))
    )
    crossbar_panel!(
        fig, 3, 3, frame, recurrent, (3, 3),
        (; x = "Neurones cachés", y = "Sorties", columns = hidden, rows = classes),
        "Crossbar récurrent", maximum(abs, view(recurrent, :, free:size(recurrent, 2)))
    )
    colsize!(fig.layout, 1, Auto(1.7))
    Label(
        fig[4, 1:4], "Courants relatifs à l’équilibre libre. La couleur sature au-delà de l’échelle des nudges.";
        color = MUTED, fontsize = 15, halign = :left
    )

    ax = Axis(
        fig[5, 1:4]; title = "Relaxation des trois tensions de sortie",
        xlabel = "Temps simulé (ms)", ylabel = "Sortie (mV)"
    )
    vspan!(ax, boundaries[1], boundaries[2]; color = NUDGE_BACKGROUND)
    vspan!(ax, boundaries[3], last(time); color = "#F5E9F0")
    for (j, label) in enumerate(PETALS)
        volts = 1.0e3 .* trace_voltage(trace, Symbol(:output_, j))
        lines!(ax, time, volts; color = CLASS_COLORS[j], label, linewidth = 2.8)
        point = lift(i -> Point2f[Point2f(time[i], volts[i])], frame)
        scatter!(ax, point; color = CLASS_COLORS[j], markersize = 11)
    end
    vlines!(ax, lift(i -> [time[i]], frame); color = INK, linewidth = 1.4)
    axislegend(ax; position = :rb, framevisible = false, orientation = :horizontal)
    xlims!(ax, first(time), last(time))
    rowsize!(fig.layout, 5, Fixed(220))

    # Spend more screen time on the onset of each relaxation.
    starts = vcat(first(time), boundaries)
    stops = vcat(boundaries, last(time))
    samples = [
        start + (stop - start) * u^2 for (start, stop) in zip(starts, stops)
            for u in range(0.0, 1.0; length = 60)
    ]
    indices = searchsortedlast.(Ref(time), samples)
    frames_dir === nothing || mkpath(frames_dir)
    record(fig, path, enumerate(indices); framerate = 24) do (n, i)
        frame[] = i
        if frames_dir !== nothing
            save(joinpath(frames_dir, "frame_$(lpad(n, 3, '0')).png"), fig)
        end
    end
    return path
end

if abspath(PROGRAM_FILE) == @__FILE__
    destination = isempty(ARGS) ? joinpath(@__DIR__, "..", "figures") : ARGS[1]
    mkpath(destination)
    result = run_iris(; centered = true)
    comparisons = gradient_comparison(result)
    foreach(println, comparisons)
    with_theme(IRIS_THEME) do
        save(joinpath(destination, "iris_ep_centre.png"), comparison_figure(comparisons); px_per_unit = 1.5)
        relaxation_video(
            result, joinpath(destination, "iris_relaxation.mp4");
            frames_dir = length(ARGS) < 2 ? nothing : ARGS[2]
        )
    end
end
