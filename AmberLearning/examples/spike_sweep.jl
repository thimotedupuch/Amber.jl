include("spike_training.jl")

"""Matched trials with the original peak loss and a fixed penalty for doubles and silence."""
function spike_sweep(io; seeds = 41:43, steps = 3, penalties = (0., 0.04))
    println(io, "seed,penalty,method,gap_s,onset_s,cell_writes,peak_accuracy,spike_accuracy,both,none,train_Ra,train_Rb,test_Ra,test_Rb,AB_direct,AB_delayed,BA_direct,BA_delayed")
    for seed in seeds, invalid_penalty in penalties
        run = run_spike_training(; seed, steps, invalid_penalty)
        for r in run.scores
            println(io, join((seed, invalid_penalty, r.method, r.gap, first(r.pair).a,
                r.cell_writes, r.peak_accuracy, r.spike_accuracy, r.both, r.none,
                run.resistance.train..., run.resistance.test..., r.weights...), ','))
        end
        flush(io)
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    spike_sweep(stdout; seeds = isempty(ARGS) ? (41:43) : parse.(Int, ARGS))
end
