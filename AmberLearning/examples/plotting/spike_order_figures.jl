include("circuit_schematics.jl")
include("../spike_order.jl")

const SPIKE_AB_COLOR = "#087D71"
const SPIKE_BA_COLOR = "#794D9D"
const SPIKE_NONE_COLOR = "#65747E"

voltage_mv(trace, port) = 1.0e3 .* Amber.ustrip.(Amber.V, Amber.voltage(trace, port))

function waveforms!(position, trial, title; right = false)
    sub = GridLayout(position)
    trace = trial.trace
    time = trace.axis .* 1.0e3
    ports = ((:input_A, :input_B), (:membrane_AB, :membrane_BA), (:spike_AB, :spike_BA))
    labels = (("Entrée A", "Entrée B"), ("Membrane AB", "Membrane BA"), ("Sortie AB", "Sortie BA"))
    ylabels = ("Entrées (mV)", "Membranes (mV)", "Spikes (mV)")
    axes = Axis[]
    for i in 1:3
        ax = Axis(
            sub[i, 1]; ylabel = ylabels[i], xlabel = i == 3 ? "Temps (ms)" : "",
            title = i == 1 ? title : "", xgridvisible = false
        )
        push!(axes, ax)
        for (port, label, color) in zip(ports[i], labels[i], (SPIKE_AB_COLOR, SPIKE_BA_COLOR))
            lines!(ax, time, voltage_mv(trace, port); label, color, linewidth = 2.5)
        end
        if i == 2
            hlines!(ax, [first(voltage_mv(trace, :threshold))]; color = SPIKE_NONE_COLOR, linestyle = :dot)
            ylims!(ax, -10, 230)
        else
            ylims!(ax, -65, 1100)
        end
        right || axislegend(ax; position = :lt, framevisible = false)
        i == 3 || hidexdecorations!(ax; grid = false)
    end
    linkxaxes!(axes...)
    xlims!(axes[1], 1.5, 3.65)
    return nothing
end

function spike_order_figure(result)
    fig = Figure(size = (1100, 910), backgroundcolor = :white, figure_padding = 24)
    heading!(
        fig, "Un circuit à spikes qui distingue l’ordre des entrées",
        "Une impulsion par canal · mêmes instants dans les deux essais"
    )
    waveforms!(fig[3, 1], result.ab, "A puis B")
    waveforms!(fig[3, 2], result.ba, "B puis A"; right = true)
    rowsize!(fig.layout, 3, Fixed(450))

    margin = maximum(abs, result.jitter) * 1.0e6
    ax = Axis(
        fig[4, 1:2]; title = "Robustesse au décalage temporel",
        subtitle = "Fraction de $(length(result.jitter)) essais par écart nominal, avec une gigue relative jusqu’à ±$(round(Int, margin)) µs",
        xlabel = "Écart nominal tB − tA (ms)", ylabel = "Fraction des essais",
        yticks = ([0.0, 0.5, 1.0], ["0 %", "50 %", "100 %"])
    )
    gap = [point.gap * 1.0e3 for point in result.sweep]
    for (kind, label, color) in (
            (:ab, "Spike AB seul", SPIKE_AB_COLOR), (:ba, "Spike BA seul", SPIKE_BA_COLOR),
            (:none, "Aucun spike", SPIKE_NONE_COLOR),
        )
        scatterlines!(
            ax, gap, [getproperty(point, kind) for point in result.sweep];
            label, color, linewidth = 2, markersize = 6
        )
    end
    if any(point -> point.both > 0, result.sweep)
        scatterlines!(
            ax, gap, [point.both for point in result.sweep];
            label = "Deux spikes", color = "#BB4D30", linewidth = 2, markersize = 6
        )
    end
    axislegend(ax; position = :ct, orientation = :horizontal, framevisible = false)
    ylims!(ax, -0.07, 1.22)
    rowsize!(fig.layout, 4, Fixed(245))
    return fig
end

function spike_order_schematic(design)
    aliases = Dict(
        "gnd" => "0 V", "input_A" => "A", "input_B" => "B",
        "A_delay1" => "a₁", "A_delay2" => "A retardé", "A_rc1" => "rc₁", "A_rc2" => "rc₂",
        "threshold" => "Vseuil", "reset_supply" => "1 V",
        "membrane_AB" => "Vm", "trigger_AB" => "seuil franchi",
        "hold_AB" => "maintien", "spike_AB" => "spike AB",
    )
    fig = Figure(size = (1100, 1220), backgroundcolor = :white, figure_padding = 24)
    heading!(
        fig, "Détecteur d’ordre à spikes · voie AB",
        "La voie BA réutilise le même montage en échangeant les entrées A et B."
    )
    section!(fig, 3, "1 · Retard analogique de A · deux pôles RC tamponnés")
    names = ["StimulusA", "A_R1", "A_C1", "A_Buffer1", "A_R2", "A_C2", "A_Buffer2"]
    captions = ["Spike A", "R₁ · 100 kΩ", "C₁ · 5 nF", "Tampon 1", "R₂ · 100 kΩ", "C₂ · 5 nF", "Tampon 2"]
    schematic_panel!(
        fig[4, 1:2], schematic(
            design; devices = names, labels = Dict(zip(names, captions)),
            net_aliases = aliases, columns = 4
        )
    )
    section!(fig, 5, "2 · Somme des courants synaptiques et membrane")
    names = ["AB_Direct", "AB_Delayed", "AB_Leak", "AB_Membrane"]
    captions = ["G directe\n40 µS", "G retardée\n200 µS", "Fuite\n40 µS", "Membrane\n3,3 nF"]
    # Join the two synapses and both membrane components on the same Amber net.
    positions = Dict(
        zip(
            names, [
                Placement(0, 0), Placement(0, 3.0),
                Placement(5, -2.5; rotation = 270), Placement(8, -2.5; rotation = 270),
            ]
        )
    )
    origin = ("AB_Direct", 2)
    wires = [
        Wire(origin, ("AB_Delayed", 2); via = [(2, 0), (2, 3)]),
        Wire(origin, ("AB_Leak", 1); via = [(5, 0)]), Wire(origin, ("AB_Membrane", 1); via = [(8, 0)]),
    ]
    schematic_panel!(
        fig[6, 1:2], schematic(
            design; devices = names, labels = Dict(zip(names, captions)),
            net_aliases = aliases, placements = positions, wires, net_markers = Dict(:membrane_AB => (6, 0))
        )
    )

    section!(fig, 7, "3 · Seuil, impulsion de sortie et remise à zéro")
    names = ["Threshold", "ResetSupply", "AB_Comparator", "AB_Charge", "AB_Hold", "AB_Discharge", "AB_Reset", "AB_Output"]
    captions = [
        "Seuil\n190 mV", "Alimentation du reset", "Comparateur de membrane", "Commutateur de charge",
        "Maintien\n1 nF", "Décharge\n600 kΩ", "Remise à zéro de Vm", "Comparateur de sortie",
    ]
    schematic_panel!(
        fig[8, 1:2], schematic(
            design; devices = names, labels = Dict(zip(names, captions)),
            net_aliases = aliases, columns = 4
        )
    )
    note!(fig, 9, "Les bornes portant le même nom partagent le même nœud du netlist.")
    rowsize!(fig.layout, 4, Fixed(250))
    rowsize!(fig.layout, 6, Fixed(285))
    rowsize!(fig.layout, 8, Fixed(370))
    return fig
end

if abspath(PROGRAM_FILE) == @__FILE__
    destination = isempty(ARGS) ? joinpath(@__DIR__, "..", "figures") : only(ARGS)
    mkpath(destination)
    result = run_spike_order()
    save(joinpath(destination, "spike_order.png"), spike_order_figure(result); px_per_unit = 1.5)
    save(joinpath(destination, "schema_spike_order.png"), spike_order_schematic(result.circuit); px_per_unit = 1.5)
end
