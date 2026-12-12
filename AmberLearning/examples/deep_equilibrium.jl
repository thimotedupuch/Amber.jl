using AmberLearning
using Random
using LinearAlgebra

# Every edge contributes g*(vi-vj)^2/2 to the energy. Reciprocal conductances
# give a positive semidefinite graph Laplacian. The shunt on every free node
# bounds the Hessian below by (1-beta)*Gref even under a negative nudge.
function deep_equilibrium(; centered = true, beta = 0.1, duration = 0.02,
        noise = 0.0, seed = 41, steps = 160)
    noise >= 0 && isfinite(noise) || throw(ArgumentError("invalid signal noise in volts"))
    steps >= 16 && steps % 4 == 0 || throw(ArgumentError("use a multiple of four steps ≥ 16"))
    widths = (2, 2)
    # Four differential rails, two hidden pairs and one output.
    groups = (1:8, 9:12, 13:14)
    net = HopfieldCrossbar(1, widths, 1; beta, centered, levels = 1_000_001, probes = 1:14)
    rng = Xoshiro(seed)
    net = program_memristors(net, (10 .+ 120 .* rand(rng, 14)) .* 1e-6)
    input, target = [0.35], [0.14]
    loss(n) = sum(abs2, hopfield_predict(n, input) - target) / 2
    reference = map(eachindex(net.conductances)) do i
        d = zeros(14)
        d[i] = 0.2e-6
        upper = program_memristors(net, net.conductances + d)
        lower = program_memristors(net, net.conductances - d)
        delta = (upper.conductances[i] - lower.conductances[i]) / net.reference_conductance
        (loss(upper) - loss(lower)) / delta
    end
    dc = equilibrium_step(net, input, target)
    phases = centered ? 4 : 2
    trial = equilibrium_trace(net, input, target; phase_duration = duration / phases,
        steps_per_phase = steps ÷ phases, initial = :discharged)
    measured = (trial.signals + noise .* randn(rng, 14)) ./ (phases * beta)
    return map(enumerate(groups)) do (layer, cells)
        truth = reference[cells]
        error(g) = norm(g[cells] - truth) / max(norm(truth), eps())
        (; seed, centered, beta, duration, noise, steps, layer, reference_norm = norm(truth),
            dc_error = error(dc.gradient), transient_error = error(trial.gradient),
            measured_error = error(measured), elapsed = last(trial.trace.axis))
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    println("seed,centered,beta,duration,noise,steps,layer,reference_norm,dc_error,transient_error,measured_error,elapsed")
    for seed in 41:43, centered in (false, true), beta in (0.03, 0.15),
            duration in (0.004, 0.02), noise in (0.0, 1e-6)
        for row in deep_equilibrium(; seed, centered, beta, duration, noise)
            println(join(values(row), ','))
        end
    end
end
