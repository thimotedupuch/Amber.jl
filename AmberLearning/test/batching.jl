# The second term couples samples: evaluating the loss on one sample at
# a time and then averaging would produce a different gradient.
_coupled_loss(y, target) = mse(y, target) + abs2(sum(y .- target) / length(y))

@testset "Parallel Amber mini-batches" begin
    cc = Amber.compile(rectifier())
    x = reshape(collect(range(0.35, 0.75; length=9)), 1, :)
    for analysis in (Amber.OperatingPoint(),
                     Amber.Transient(0.0=>1e-3; max_step=1e-4, initial=:discharged, adaptive=false))
        options = (; analysis, inputs=(vin="Vin.dc",), outputs=(Amber.voltage(:out),),
                   trainable=(r="R.value", c="C.value"))
        serial = AmberLayer(cc; options..., parallel=false)
        batch = AmberLayer(cc; options...)
        ps, st = LuxCore.setup(Xoshiro(1), batch)
        expected = first(serial(x, ps, st))
        @test first(batch(x, ps, st)) == expected
        @test last(AmberLearning._simulate_batch(batch, ps, x, false)) === nothing
        target = fill(0.25, size(expected))
        ref = loss_gradient(serial, ps, x, target, _coupled_loss)
        @test loss_gradient(batch, ps, x, target, _coupled_loss) == ref
        opt = Optimisers.setup(Adam(0.01), ps)
        step = train_step(batch, ps, opt, x, target)
        baseline = train_step(serial, ps, opt, x, target)
        @test step.ps == baseline.ps
        @test step.loss == baseline.loss
        @test mse(first(batch(x, step.ps, st)), target) < step.loss
        @test first(batch(x[:,1:1], ps, st)) == selectdim(expected, 2, 1:1)
        @test_throws DimensionMismatch batch(zeros(1,0), ps, st)
        if Threads.nthreads() > 1
            tasks = Vector{Task}(undef, size(x, 2))
            AmberLearning._batch_foreach(batch, length(tasks)) do i
                tasks[i] = current_task()
            end
            @test length(unique(tasks)) > 1
        end
    end
end
