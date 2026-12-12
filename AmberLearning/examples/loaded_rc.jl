using AmberLearning
import Reactant

function loaded_rc_demo()
    block = LoadedRC()
    dt = 2e-6
    inputs = [sinpi(2 * f * t * dt) for f in (125, 250, 500), t in 1:2000]
    scales = [0.85, 1.0, 1.15]
    x, s = map(Reactant.to_rarray, (inputs, scales))
    predict = compile_rc_batch(block, dt, x, s)
    traces = Array(predict(x, s))
    @assert traces ≈ rc_batch(block, dt, inputs, scales)
    buffered = rc_batch(BufferedRC(), dt, inputs, scales)
    println("Peak volts by frequency (rows) and capacitance scale (columns)")
    for (name, data) in (("Loaded", traces), ("Buffered", buffered))
        println(name)
        display(dropdims(maximum(data; dims = 3); dims = 3))
    end
end

Reactant.set_default_backend(isempty(ARGS) ? "cpu" : only(ARGS))
loaded_rc_demo()
