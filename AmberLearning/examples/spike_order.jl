using AmberLearning
import Amber

function run_spike_order(;
        gaps = 1.0e-3 .* collect(-1.6:0.1:1.6),
        jitter = 1.0e-6 .* [-80.0, -40.0, 0.0, 40.0, 80.0],
    )
    gap = 0.55e-3
    onset = 2.0e-3
    circuit = spike_order_circuit()
    compiled = Amber.compile(circuit)
    ab = spike_order_trial(compiled, onset, onset + gap)
    ba = spike_order_trial(compiled, onset + gap, onset)
    @assert ab.decision == :AB && length(ab.spikes.AB) == 1
    @assert ba.decision == :BA && length(ba.spikes.BA) == 1
    println("A then B: ", ab.decision, " at ", only(ab.spikes.AB) * 1.0e3, " ms")
    println("B then A: ", ba.decision, " at ", only(ba.spikes.BA) * 1.0e3, " ms")

    isempty(jitter) && throw(ArgumentError("provide at least one relative timing offset"))
    flush(stdout)
    sweep = Vector{NamedTuple}(undef, length(gaps))
    Threads.@threads for i in 1:length(gaps)
        delta = gaps[i]
        decisions = map(jitter) do offset_used
            relative_gap = delta + offset_used
            # Keep the same relative timing, with a short common preamble.
            a = 0.2e-3 + max(0.0, -relative_gap)
            b = 0.2e-3 + max(0.0, relative_gap)
            spike_order_trial(compiled, a, b; max_step = 4.0e-6).decision
        end
        sweep[i] = (;
            gap = delta, ab = count(==(:AB), decisions) / length(jitter),
            ba = count(==(:BA), decisions) / length(jitter),
            none = count(==(:none), decisions) / length(jitter),
            both = count(==(:both), decisions) / length(jitter),
        )
    end
    for (name, robust) in (
            ("AB", [r.gap for r in sweep if r.ab == 1]),
            ("BA", [r.gap for r in sweep if r.ba == 1]),
        )
        isempty(robust) && continue
        println(name, " · sampled offsets with unanimous detection in ms: ", robust .* 1.0e3)
    end
    return (; circuit, ab, ba, sweep, jitter)
end

if abspath(PROGRAM_FILE) == @__FILE__
    run_spike_order()
end
