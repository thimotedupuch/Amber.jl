using AmberLearning
using AmberSchematics
using CairoMakie
import Amber

include("../oscillatory_digits.jl")

const INK = "#192632"
const SECONDARY = "#50616D"

function published_net_names(design)
    return Dict((row.device, row.terminal) => row.net for row in connectivity(schematic(design)))
end

function schematic_panel!(position, drawing)
    raster = colorbuffer(AmberSchematics.figure(drawing; check_layout = true, compact = true); px_per_unit = 2)
    ax = Axis(position; aspect = DataAspect())
    image!(ax, rotr90(raster))
    hidedecorations!(ax)
    hidespines!(ax)
    return ax
end

function section!(fig, row, text; columns = 1:2)
    return Label(fig[row, columns], text; fontsize = 23, font = :bold, color = INK, halign = :left)
end

function heading!(fig, title, caption)
    Label(fig[1, 1:2], title; fontsize = 34, font = :bold, color = INK, halign = :left)
    return Label(fig[2, 1:2], caption; fontsize = 17, color = SECONDARY, halign = :left)
end

function note!(fig, row, text)
    return Label(fig[row, 1:2], text; fontsize = 16, color = SECONDARY, halign = :left)
end

function hopfield_aliases(net)
    names = Dict(
        "gnd" => "0 V", "input_1" => "DAC₁", "hidden_1" => "h₁", "output_1" => "y₁",
        "target_1" => "cible₁", "nudge_clock" => "φ₊", "negative_nudge_clock" => "φ₋",
        "signed_nudge" => "s", "sample_clock" => "φS", "local_update_1" => "Δmesure"
    )
    names[net[("vccs109", 1)]] = "vₘ"
    names[net[("vcvs117", 3)]] = "Δv"
    names[net[("vcvs119", 1)]] = "m₊"
    names[net[("vcvs119", 2)]] = "q"
    return names
end

function hopfield_neuron(design, aliases)
    devices = ["M_input_1_1", "M_recurrent_1_1", "capacitor11", "conductance12", "diode13", "diode14"]
    labels = Dict(zip(devices, ["G entrée", "G récurrente", "C\n20 nF", "Gref\n100 µS", "D₁", "D₂"]))
    positions = Dict(
        devices[1] => Placement(0, 0), devices[2] => Placement(13, 0),
        devices[3] => Placement(2.5, -3.2; rotation = 270),
        devices[4] => Placement(5, -3.2; rotation = 270),
        devices[5] => Placement(7.5, -3.2; rotation = 270),
        devices[6] => Placement(10, -3.2; rotation = 90),
    )
    left, right = (devices[1], 2), (devices[2], 1)
    connections = [Wire(left, right)]
    for (device, pin, x) in zip(devices[3:6], (1, 1, 1, 2), (2.5, 5, 7.5, 10))
        push!(connections, Wire(left, (device, pin); via = [(x, 0)]))
    end
    return schematic(
        design; devices, labels, placements = positions, net_aliases = aliases,
        wires = connections, net_markers = Dict("hidden_1" => (11, 0))
    )
end

function crossbar_map!(position, matrix; title, columns, rows, signed = false)
    ax = Axis(
        position; title, yreversed = true, aspect = DataAspect(),
        xticks = (collect(eachindex(columns)), columns), yticks = (collect(eachindex(rows)), rows),
        xticksvisible = false, yticksvisible = false
    )
    if signed
        limit = maximum(abs, matrix)
        return heatmap!(ax, matrix; colormap = :balance, colorrange = (-limit, limit))
    end
    xlims!(ax, 0.5, length(columns) + 0.5)
    ylims!(ax, 0.5, length(rows) + 0.5)
    return scatter!(ax, Tuple.(findall(!iszero, matrix)); marker = :rect, markersize = 14, color = "#297973")
end

function hopfield_figure()
    network = HopfieldCrossbar(4, 3, 3; centered = true, probes = [1])
    design = network.compiled.design
    net = published_net_names(design)
    aliases = hopfield_aliases(net)
    fig = Figure(size = (1250, 1480), figure_padding = 26, backgroundcolor = :white)
    heading!(
        fig, "Circuit de Hopfield · Equilibrium Propagation centrée",
        "6 neurones · 69 cellules à conductance programmable · β = 0,1"
    )
    section!(fig, 3, "Connexions programmables")
    rails = ["E$i" for i in 1:10]
    rails[9:10] = ["b+", "b−"]
    hidden, outputs = ["h₁", "h₂", "h₃"], ["y₁", "y₂", "y₃"]
    # Presence is read from the terminal pairs of the actual programmable cells.
    links = Set((net[(string(name), 1)], net[(string(name), 2)]) for name in network.cell_names)
    neurons = ["hidden_1", "hidden_2", "hidden_3", "output_1", "output_2", "output_3"]
    ingress = [("input_$i", neuron) in links for i in 1:10, neuron in neurons]
    recurrent = [("hidden_$i", "output_$j") in links for i in 1:3, j in 1:3]
    crossbar_map!(fig[4, 1], Float64.(ingress); title = "Entrée · 10 × 6", columns = rails, rows = vcat(hidden, outputs))
    crossbar_map!(fig[4, 2], Float64.(recurrent); title = "Récurrent · 3 × 3", columns = hidden, rows = outputs)

    section!(fig, 5, "Neurone caché h₁ et deux cellules du crossbar"; columns = 1:1)
    section!(fig, 5, "Nudging appliqué à la sortie y₁"; columns = 2:2)
    schematic_panel!(fig[6, 1], hopfield_neuron(design, aliases))
    names = ["NudgeClock", "NegativeNudgeClock", "vcvs106", "target_1", "behavioral_voltage_source108", "vccs109"]
    captions = ["Nudge +", "Nudge −", "s = φ₊ − φ₋", "DAC cible", "Multiplication\nvₘ = s (y₁ − cible₁)", "Transconductance\n10 µS"]
    schematic_panel!(
        fig[6, 2], schematic(
            design; devices = names, labels = Dict(zip(names, captions)),
            net_aliases = aliases, columns = 3
        )
    )

    section!(fig, 7, "Lecture locale de la cellule entre DAC₁ et h₁")
    names = ["SampleClock", "vcvs117", "behavioral_voltage_source118", "local_memory_1_1", "vcvs119"]
    captions = ["Horloge φS", "Mesure Δv", "Mise au carré\nq = Δv²", "Échantillonneur-bloqueur\nm₊ = q à +β", "Soustraction\nΔmesure = m₊ − q"]
    positions = Dict(
        zip(
            names, [
                Placement(0, 0), Placement(10, 0), Placement(20, 0),
                Placement(10, -5), Placement(20, -5),
            ]
        )
    )
    schematic_panel!(
        fig[8, 1:2], schematic(
            design; devices = names, labels = Dict(zip(names, captions)),
            net_aliases = aliases, placements = positions
        )
    )
    note!(fig, 9, "Chaque dessin détaille une voie répétée. Les bornes portant le même nom sont reliées.")
    colsize!(fig.layout, 1, Fixed(580))
    colsize!(fig.layout, 2, Fixed(580))
    rowsize!(fig.layout, 4, Fixed(235))
    rowsize!(fig.layout, 6, Fixed(380))
    rowsize!(fig.layout, 8, Fixed(440))
    return fig
end

function oscillatory_figure()
    patterns = pixel_columns()
    banks = oscillatory_conductances(patterns)
    design = oscillatory_circuit(banks, initial_phases(patterns[:, end]))
    net = published_net_names(design)
    aliases = Dict(
        "gnd" => "0 V", "oscillator_x_1" => "x₀", "oscillator_y_1" => "y₀",
        "oscillator_x_2" => "x₁", "oscillator_x_6" => "x₅", "radial_reference" => "1 V"
    )
    aliases[net[("Gminus_x_1_6", 2)]] = "−x₅"
    aliases[net[("behavioral_voltage_source6", 1)]] = "x₀²"
    aliases[net[("behavioral_voltage_source7", 1)]] = "r²"
    aliases[net[("vcvs8", 3)]] = "a"
    aliases[net[("vccs10", 1)]] = "a·x₀"
    aliases[net[("vccs12", 1)]] = "a·y₀"

    fig = Figure(size = (1250, 1480), figure_padding = 26, backgroundcolor = :white)
    heading!(
        fig, "Mémoire associative oscillatoire",
        "15 oscillateurs pixels et 1 référence · deux quadratures par oscillateur · 1 kHz nominal"
    )
    section!(fig, 3, "Couplage entre oscillateurs"; columns = 1:1)
    section!(fig, 3, "Deux branches de conductance de la quadrature x"; columns = 2:2)
    index_labels = vcat("R", string.(1:15))
    map_fig = GridLayout(fig[4, 1])
    scale = crossbar_map!(
        map_fig[1, 1], 1.0e6 .* (banks.gplus .- banks.gminus);
        title = "Même programmation pour x et y", columns = index_labels, rows = index_labels, signed = true
    )
    Colorbar(map_fig[1, 2], scale; label = "G⁺ − G⁻ (µS)")
    branches = ["Gplus_x_1_2", "Gminus_x_1_6", "ideal_transformer214", "ideal_transformer214.secondary"]
    branch_captions = ["G⁺ · référence / pixel 1", "G⁻ · référence / pixel 5", "T₅ · tension\nSecondaire inversé", "T₅ · courant réfléchi"]
    schematic_panel!(
        fig[4, 2], schematic(
            design; devices = branches, labels = Dict(zip(branches, branch_captions)),
            net_aliases = aliases, columns = 2
        )
    )

    section!(fig, 5, "Oscillateur en quadrature · étage répété pour chaque pixel")
    names = [
        "RadialReference", "capacitor2", "capacitor3", "conductance4", "conductance5",
        "behavioral_voltage_source6", "behavioral_voltage_source7", "vcvs8",
        "behavioral_voltage_source9", "vccs10", "behavioral_voltage_source11", "vccs12", "vccs13", "vccs14",
    ]
    captions = [
        "Référence radiale", "Cx\n10 nF", "Cy\n10 nF", "Gx\n10 nS", "Gy\n10 nS", "Carré x₀²",
        "Somme r² = x₀² + y₀²", "a = 1 − r²", "Produit a·x₀", "Courant radial x",
        "Produit a·y₀", "Courant radial y", "Rotation · x", "Rotation · y",
    ]
    schematic_panel!(
        fig[6, 1:2], schematic(
            design; devices = names, labels = Dict(zip(names, captions)),
            net_aliases = aliases, columns = 4
        )
    )
    note!(fig, 7, "T₅ est développé en deux sources commandées par Amber. R désigne l’oscillateur de référence.")
    colsize!(fig.layout, 1, Fixed(560))
    colsize!(fig.layout, 2, Fixed(600))
    rowsize!(fig.layout, 4, Fixed(460))
    rowsize!(fig.layout, 6, Fixed(620))
    return fig
end

if abspath(PROGRAM_FILE) == @__FILE__
    destination = isempty(ARGS) ? joinpath(@__DIR__, "..", "figures") : only(ARGS)
    mkpath(destination)
    save(joinpath(destination, "schema_equilibrium_propagation.png"), hopfield_figure(); px_per_unit = 1.5)
    save(joinpath(destination, "schema_oscillatory_network.png"), oscillatory_figure(); px_per_unit = 1.5)
end
