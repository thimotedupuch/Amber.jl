using CairoMakie

include("../oscillatory_digits.jl")

function pixel_grid!(position, pixels)
    ax = Axis(position; yreversed = true, aspect = DataAspect())
    image = reshape(pixels, 3, 5)
    heatmap!(ax, 1:3, 1:5, image; colorrange = (-1, 1), colormap = ["#FFFFFF", "#214B69"])
    hlines!(ax, 0.5:5.5; color = "#CBD8E0", linewidth = 1)
    vlines!(ax, 0.5:3.5; color = "#CBD8E0", linewidth = 1)
    hidespines!(ax)
    hidedecorations!(ax)
    return ax
end

function digits_figure(experiment)
    fig = Figure(size = (880, 850), figure_padding = 26, backgroundcolor = "#FCFDFB")
    Label(
        fig[1, 1:4], "Mémoire associative oscillatoire";
        fontsize = 33, font = :bold, halign = :left
    )
    Label(
        fig[2, 1:4], "15 pixels · un oscillateur de référence · trois chiffres mémorisés";
        fontsize = 17, color = "#435B6B", halign = :left
    )
    for (column, title) in enumerate(("Motif mémorisé", "Entrée dégradée", "Motif rappelé"))
        Label(fig[3, column + 1], title; fontsize = 19, font = :bold)
    end
    for (i, case) in enumerate(experiment.cases)
        row = i + 3
        Label(fig[row, 1], string(case.label); fontsize = 24, font = :bold)
        pixel_grid!(fig[row, 2], case.original)
        pixel_grid!(fig[row, 3], case.cue)
        pixel_grid!(fig[row, 4], case.result.pixels)
    end

    case = last(experiment.cases)
    ax = Axis(
        fig[7, 1:4];
        title = "Correction des trois pixels inversés du chiffre 7",
        xlabel = "Temps simulé (ms)", ylabel = "Alignement avec la phase attendue",
        yticks = ([-1, 0, 1], ["−1", "0", "+1"]), xgridvisible = false
    )
    hlines!(ax, [0.0]; color = "#8194A0", linestyle = :dash)
    indices = findall(case.cue .!= case.original)
    time = 1.0e3 .* case.result.trace.axis
    colors = ("#087D71", "#425DAD", "#A23D68")
    for (i, pixel) in enumerate(indices)
        row, column = divrem(pixel - 1, 3)
        alignment = case.original[pixel] .* case.result.similarity[pixel, :]
        lines!(
            ax, time, alignment; linewidth = 2.6, color = colors[i],
            label = "L$(row + 1), C$(column + 1)"
        )
    end
    control = experiment.control
    alignment = vec(sum(control.similarity[indices, :] .* case.original[indices]; dims = 1)) ./ length(indices)
    lines!(
        ax, 1.0e3 .* control.trace.axis, alignment; linewidth = 2, color = :gray35, linestyle = :dot,
        label = "Sans couplage (moy.)"
    )
    axislegend(ax; position = :rc, framevisible = false)
    ylims!(ax, -1.12, 1.12)
    colsize!(fig.layout, 1, Fixed(42))
    for column in 2:4
        colsize!(fig.layout, column, Fixed(240))
    end
    for row in 4:6
        rowsize!(fig.layout, row, Fixed(118))
    end
    rowsize!(fig.layout, 7, Fixed(230))
    colgap!(fig.layout, 16)
    return fig
end

if abspath(PROGRAM_FILE) == @__FILE__
    result = run_oscillatory_digits()
    path = isempty(ARGS) ? joinpath(@__DIR__, "..", "figures", "oscillatory_digits.png") : only(ARGS)
    mkpath(dirname(path))
    save(path, digits_figure(result); px_per_unit = 1.5)
    println(abspath(path))
end
