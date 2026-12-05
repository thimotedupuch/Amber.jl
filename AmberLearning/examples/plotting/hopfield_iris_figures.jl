using CairoMakie

include(joinpath(@__DIR__, "..", "hopfield_iris.jl"))

const PETALS = ["Setosa", "Versicolor", "Virginica"]
const CLASS_COLORS = ("#087D71", "#425DAD", "#A23D68")
const INK = "#142630"
const MUTED = "#50636D"
const NUDGE_BACKGROUND = "#E8F4F0"
const IRIS_THEME = Theme(
    backgroundcolor = "#FCFDFB",
    textcolor = INK,
    fontsize = 17,
    Axis = (
        leftspinecolor = "#A6B4B8", bottomspinecolor = "#A6B4B8", rightspinevisible = false,
        topspinevisible = false, xgridvisible = false, ygridcolor = "#DFE7E8",
        titlesize = 21, titlealign = :left, xlabelsize = 17, ylabelsize = 17,
    ),
)

function confusion!(position, evaluation, title)
    ax = Axis(
        position; title = "$title · $(evaluation.correct)/$(sum(evaluation.confusion))",
        xlabel = "Classe prédite", ylabel = "Classe réelle",
        xticks = (1:3, PETALS), yticks = (1:3, PETALS),
        yreversed = true, aspect = DataAspect(),
        ygridvisible = false, xticksvisible = false, yticksvisible = false,
    )
    cm = evaluation.confusion
    cells = heatmap!(ax, 1:3, 1:3, transpose(cm); colormap = :Blues, colorrange = (0, 10))
    for actual in 1:3, predicted in 1:3
        value = cm[actual, predicted]
        text!(
            ax, predicted, actual; text = string(value), align = (:center, :center),
            color = value >= 6 ? :white : INK, fontsize = 24, font = :bold
        )
    end
    return cells
end

function learning_figure(result, clocked)
    fig = Figure(size = (1040, 865), figure_padding = 26)
    mode = clocked ? "entraînement cadencé" : "points d’équilibre DC"
    Label(
        fig[1, 1:3], "Classification Iris par le circuit de Hopfield";
        fontsize = 30, font = :bold, halign = :left
    )
    Label(
        fig[2, 1:3], "120 fleurs d’entraînement · 30 fleurs de test · $mode";
        fontsize = 17, color = MUTED, halign = :left
    )

    epochs = [point.epoch for point in result.history]
    losses = [point.loss for point in result.history]
    loss = Axis(
        fig[3, 1:3]; title = "Convergence de l’entraînement",
        xlabel = "Époque", ylabel = "Demi-erreur quadratique (V²)"
    )
    lines!(loss, epochs, losses; color = CLASS_COLORS[1], linewidth = 3.5)
    scatter!(loss, epochs[[1, end]], losses[[1, end]]; color = CLASS_COLORS[1], markersize = 11)
    rowsize!(fig.layout, 3, Relative(0.33))

    confusion!(fig[4, 1], result.before, "Avant apprentissage")
    trained = confusion!(fig[4, 2], result.final, "Après apprentissage")
    Colorbar(fig[4, 3], trained; label = "Nombre de fleurs", ticks = 0:2:10, width = 15)
    colsize!(fig.layout, 3, Fixed(72))
    return fig
end

trace_voltage(result, name) = Amber.ustrip.(Amber.V, Amber.voltage(result, name))

function shade_nudge!(ax, time, onset)
    vspan!(ax, onset, last(time); color = NUDGE_BACKGROUND)
    vlines!(ax, [onset]; color = "#80A29A", linestyle = :dash, linewidth = 1.3)
    xlims!(ax, first(time), last(time))
    return nothing
end

function local_signal!(position, result, time, onset, prefix, title, color)
    transient = result.transient
    candidates = findall(k -> startswith(string(result.network.cell_names[k]), prefix), transient.cells)
    selected = candidates[argmax(abs.(transient.signals[candidates]))]
    cell = transient.cells[selected]
    signal = 1.0e3 .* trace_voltage(transient.trace, Symbol(:local_update_, cell))
    name = replace(string(result.network.cell_names[cell]), "M_input_" => "", "M_recurrent_" => "", "_" => " · ")
    ax = Axis(position; title = "$title $name", xlabel = "Temps (ms)", ylabel = "Signal local (mV)")
    shade_nudge!(ax, time, onset)
    hlines!(ax, [0.0]; color = "#A6B4B8", linewidth = 1)
    lines!(ax, time, signal; color, linewidth = 2.8)
    return ax
end

function circuit_figure(result)
    trace = result.transient.trace
    time = 1.0e3 .* trace.axis
    nudge = trace_voltage(trace, :nudge_clock)
    sample = trace_voltage(trace, :sample_clock)
    onset = time[findfirst(>=(0.5), nudge)]

    fig = Figure(size = (1040, 865), figure_padding = 26)
    Label(
        fig[1, 1:2], "Propagation à l’équilibre dans le circuit";
        fontsize = 30, font = :bold, halign = :left
    )
    Label(
        fig[2, 1:2], "Une fleur d’entraînement · zone verte : phase nudgée";
        fontsize = 17, color = MUTED, halign = :left
    )

    clocks = Axis(fig[3, 1:2]; ylabel = "Horloge (V)", yticks = [0, 1])
    shade_nudge!(clocks, time, onset)
    lines!(clocks, time, sample; label = "Échantillonnage", color = "#526673", linewidth = 2.5)
    lines!(clocks, time, nudge; label = "Perturbation", color = CLASS_COLORS[1], linewidth = 2.5)
    axislegend(clocks; position = :rc, framevisible = false)
    hidexdecorations!(clocks)
    rowsize!(fig.layout, 3, Fixed(96))

    volts = Axis(fig[4, 1:2]; title = "Sorties du réseau et tensions cibles en pointillés", ylabel = "Sortie (mV)")
    shade_nudge!(volts, time, onset)
    for (i, label) in enumerate(PETALS)
        color = CLASS_COLORS[i]
        lines!(volts, time, 1.0e3 .* trace_voltage(trace, Symbol(:output_, i)); color, label, linewidth = 2.8)
        target = 1.0e3 * last(trace_voltage(trace, Symbol(:target_, i)))
        hlines!(volts, [target]; color = (color, 0.55), linestyle = :dot, linewidth = 1.5)
    end
    axislegend(volts; position = :rb, framevisible = false, orientation = :horizontal)
    hidexdecorations!(volts)
    rowsize!(fig.layout, 4, Fixed(238))

    local_signal!(fig[5, 1], result, time, onset, "M_input_", "Cellule d’entrée", CLASS_COLORS[2])
    local_signal!(fig[5, 2], result, time, onset, "M_recurrent_", "Cellule récurrente", CLASS_COLORS[3])
    return fig
end

function plot_iris(result, destination; clocked = false)
    mkpath(destination)
    return with_theme(IRIS_THEME) do
        training = joinpath(destination, "iris_apprentissage.png")
        circuit = joinpath(destination, "iris_phases.png")
        save(training, learning_figure(result, clocked); px_per_unit = 1.5)
        save(circuit, circuit_figure(result); px_per_unit = 1.5)
        return (; training, circuit)
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    positional = filter(!=("--clocked"), ARGS)
    clocked = "--clocked" in ARGS
    epochs = isempty(positional) ? 50 : parse(Int, positional[1])
    destination = length(positional) < 2 ? joinpath(@__DIR__, "..", "figures") : positional[2]
    result = run_iris(; epochs, clocked)
    for path in plot_iris(result, destination; clocked)
        println(abspath(path))
    end
end
