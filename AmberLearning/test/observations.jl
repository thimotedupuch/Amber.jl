@testset "Native nonlinear and storage readouts" begin
    cc = Amber.compile(rectifier())
    for analysis in (Amber.OperatingPoint(),
            Amber.Transient(0.0=>2e-3; initial=:discharged, max_step=1e-4, adaptive=false),
            Amber.Transient(0.0=>2e-3; initial=:discharged, saveat=2e-4, max_step=1e-4, adaptive=false))
        outputs = (Amber.current(:D), Amber.power(:D), Amber.current(:C), Amber.charge(:C))
        m = AmberLayer(cc; analysis, outputs, trainable=(n="D.ideality", c="C.value"))
        ps, st = LuxCore.setup(Xoshiro(1), m)
        x = zeros(0, 1)
        y = first(m(x, ps, st))
        native = Amber.simulate(cc, analysis)
        for (i, obs) in enumerate(outputs)
            @test y[i,1,:] ≈ Amber.ustrip.(Amber.trace(native, obs))
        end
        check_derivatives(m, x)
    end
end
