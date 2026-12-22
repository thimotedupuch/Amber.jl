using AmberLearning, LuxCore, Optimisers, Test, Random
import Amber

@testset "RLC" begin
    dt = 1e-6
    m = rlc_layer(dt; trainable=(:L, :C))
    ps, st = LuxCore.setup(Xoshiro(1), m)
    @test keys(ps) == (:L, :C)
    @test components(m, ps).R == [100.]
    x = reshape([1.0, -0.5] .* ones(2, 20), 1, 2, :)
    y, _ = m(x, ps, st)
    @test y[1, 1, 1] ≈ 1/1101
    @test y[1, 2, :] ≈ -0.5y[1, 1, :]
    target = zero(y)
    result = loss_gradient(m, ps, x, target)
    for k in keys(ps)
        function perturbed(h)
            p = merge(ps, NamedTuple{(k,)}(([h],)))
            mse(first(m(x, p, st)), target)
        end
        @test only(result.gradient[k]) ≈ (perturbed(1e-5)-perturbed(-1e-5))/2e-5 rtol=1e-6
    end
    teacher = TeacherReference(m, m, (; L=[0.1], C=[0.2]), st)
    initial = compare_reference(teacher, ps, x).loss
    opt = Optimisers.setup(Adam(0.02), ps)
    fitted = ps
    for _ in 1:60
        step = train_step(teacher, fitted, opt, x)
        fitted, opt = step.ps, step.opt
    end
    @test compare_reference(teacher, fitted, x).loss < initial / 100
    @test components(m, fitted).R == [100.]
    @test_throws ArgumentError rlc_layer(dt; trainable=(:Z,))
    @test_throws ArgumentError rlc_layer(dt; L=-1)
    @test_throws DimensionMismatch m(ones(2, 2, 1), ps, st)
end

@testset "Local and software training" begin
    m = crossbar_layer([0.002 0.001], [0.001 0.002]; trainable=(:plus,))
    ps, st = LuxCore.setup(Xoshiro(2), m)
    x = [1. 0. 1.; 0. 1. -1.]
    y = [0.5 -0.2] * x
    g = loss_gradient(m, ps, x, y)
    @test g.gradient.plus ≈ local_gradient(m, ps, x, y).gradient.plus
    for (opt, measure) in ((Optimisers.setup(Adam(0.03), ps), loss_gradient),
                           (LocalDescent(0.05), local_gradient))
        p = ps
        for _ in 1:150
            step = train_step(m, p, opt, x, y; measure)
            p, opt = step.ps, step.opt
        end
        @test mse(first(m(x, p, st)), y) < 1e-5
        @test components(m, p).minus == m.nominal.minus
    end
    step = train_step(m, ps, LocalDescent(1.), x, y; measure=local_gradient, write=PulseWrite(0.02, 1.))
    @test maximum(abs, step.ps.plus) == 0.02
    @test_throws DimensionMismatch local_gradient(m, ps, x, zeros(1,1))
end

@testset "Amber transient" begin
    dt = 1e-7
    m = rlc_layer(dt)
    ps = (; C=[log(1.2)])
    wave = Amber.Sine(; frequency=2000., amplitude=1.)
    circuit = amber_circuit(m, ps, wave)
    trace = Amber.transient(circuit, 0.0 => 1000dt; initial=:discharged,
        adaptive=false, method=:trapezoidal, max_step=dt/2, saveat=dt)
    ref = Amber.ustrip.(Amber.V, Amber.voltage(trace, :vout)[2:end])
    x = reshape(sinpi.(4000dt .* (1:1000)), 1, 1, :)
    @test maximum(abs, vec(first(m(x, ps, (;)))) - ref) < 0.001
end

@testset "Fixed reference and custom circuit" begin
    # Two buffered differential stages separated by a saturating amplifier.
    simulate(x, p) = (p.c .- p.d) * tanh.((p.a .- p.b) * x)
    nominal = (a=[1.5 0.4; 0.2 1.2], b=ones(2,2), c=[1.5 1.3], d=ones(1,2))
    m = CircuitLayer(simulate, nominal; inputs=(:u, :v), outputs=(:z,), trainable=(:c,))
    ps, st = LuxCore.setup(Xoshiro(3), m)
    x = [1. 0. 1.; 0. 1. -1.]
    ref = TeacherReference(m, x -> [0.8 -0.5] * tanh.((nominal.a - nominal.b) * x))
    start = compare_reference(ref, ps, x)
    opt = Optimisers.setup(Adam(0.03), ps)
    for _ in 1:100
        step = train_step(ref, ps, opt, x)
        ps, opt = step.ps, step.opt
    end
    @test compare_reference(ref, ps, x).loss < start.loss / 100
    @test components(m, ps).a == nominal.a
    @test compare_reference(TeacherReference(m, m, ps, st), ps, x).loss == 0
end

@testset "Gradient voltages" begin
    m = crossbar_layer([0.002 0.001; 0.001 0.003], fill(0.001, 2, 2))
    ps = (plus=zeros(2,2), minus=zeros(2,2))
    x = [0.2 0.1; 0.4 -0.5]
    y = [0.1 0.3; 0.2 0.4]
    measured = amber_gradient(m, ps, x, y)
    expected = local_gradient(m, ps, x, y)
    @test measured.loss ≈ expected.loss
    @test measured.gradient.plus ≈ expected.gradient.plus
    @test measured.gradient.minus ≈ expected.gradient.minus
end

include("amber_layer.jl")
include("observations.jl")
include("small_signal.jl")
include("events.jl")
include("hierarchy.jl")
include("batching.jl")
include("composition.jl")
include("static_blocks.jl")
include("dynamic_blocks.jl")
include("physical_training.jl")
include("fidelity.jl")
include("convolution.jl")
include("physical_spatial.jl")
include("block_assembly.jl")
include("architecture_blocks.jl")
include("continuous_blocks.jl")
include("physical_memory.jl")
include("attention.jl")
