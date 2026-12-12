using AmberLearning
import Reactant

function rc_demo()
    block = BufferedRC()
    dt = 2e-6
    inputs = [sinpi(2 * f * t * dt) for f in 100:25:475, t in 1:1000]
    scales = collect(0.8:0.05:1.2)
    upload = @elapsed begin
        x, s = map(Reactant.to_rarray, (inputs, scales))
        Reactant.synchronize(x)
        Reactant.synchronize(s)
    end
    compilation = @elapsed predict = compile_rc_batch(block, dt, x, s)
    Reactant.synchronize(predict(x, s))
    execution = @elapsed begin
        result = predict(x, s)
        Reactant.synchronize(result)
    end
    download = @elapsed traces = Array(result)
    @assert traces ≈ rc_batch(block, dt, inputs, scales)
    println("Output dimensions (sample, variation, step) = ", size(traces))
    println("Seconds including host overhead ", (; upload, compilation, execution, download))
end

Reactant.set_default_backend(isempty(ARGS) ? "cpu" : only(ARGS))
rc_demo()
