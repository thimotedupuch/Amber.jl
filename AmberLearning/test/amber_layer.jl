using AmberLearning, LuxCore, Optimisers, Test, Random
import Amber, Enzyme

function rectifier()
    b = Amber.CircuitBuilder(:Rectifier)
    g = Amber.ground!(b)
    v = Amber.node!(b, :vin)
    o = Amber.node!(b, :out)
    Amber.add!(b, Amber.voltage_source(v, g; dc=0.5); name=:Vin)
    Amber.add!(b, Amber.resistor(v, o; value=1000.0); name=:R)
    Amber.add!(b, Amber.capacitor(o, g; value=1e-6); name=:C)
    Amber.add!(b, Amber.diode(o, g); name=:D)
    return Amber.finish(b)
end

function check_derivatives(m, x; rtol=2e-4)
    ps, st = LuxCore.setup(Xoshiro(1), m)
    y = first(m(x, ps, st))
    target = fill(0.1, size(y))
    result = loss_gradient(m, ps, x, target)
    @test result.loss ≈ mse(y, target)
    for k in keys(ps)
        function objective(h)
            p = merge(ps, NamedTuple{(k,)}(([h],)))
            return mse(first(m(x, p, st)), target)
        end
        h = 1e-4
        fd = (objective(h) - objective(-h)) / (2h)
        @test only(result.gradient[k]) ≈ fd rtol=rtol atol=2e-9
    end
end

@testset "Amber implicit DC adjoint" begin
    design = rectifier()
    m = AmberLayer(design; inputs=(vin="Vin.dc",), trainable=(r="R.value", n="D.ideality"),
        outputs=(Amber.voltage(:out), Amber.current(:Vin), Amber.power(:R)))
    check_derivatives(m, [0.55 0.8])
    @test_throws ArgumentError AmberLayer(design; inputs=(u="Vin.dc",),
        trainable=(v="Vin.dc",), outputs=m.outputs)
end

@testset "Amber discrete transient adjoint" begin
    cc = Amber.compile(rectifier())
    for method in (:bdf1, :bdf2, :trapezoidal)
        analysis = Amber.Transient(0.0=>2e-3; max_step=0.13e-3, saveat=0.4e-3,
            initial=:discharged, adaptive=false, method)
        m = AmberLayer(cc; analysis, inputs=(v="Vin.dc",), trainable=(r="R.value", c="C.value"),
            outputs=(Amber.voltage(:out), Amber.current(:Vin)))
        check_derivatives(m, [0.4 0.7])
    end
    for initial in (nothing, :discharged)
        analysis = Amber.Transient(0.0=>1e-4; initial, saveat=2e-5, adaptive=true)
        m = AmberLayer(cc; analysis, trainable=(r="R.value", c="C.value", v="Vin.dc"),
            outputs=(Amber.voltage(:out),))
        check_derivatives(m, zeros(0,1); rtol=0.005)
    end
end

_rectifier_loss(m, ps, x) = sum(abs2, first(m(x, ps, (;))))

@testset "Amber in a larger Enzyme computation" begin
    m = AmberLayer(rectifier(); inputs=(v="Vin.dc",), trainable=(r="R.value",),
        outputs=(Amber.voltage(:out),))
    ps, st = LuxCore.setup(Xoshiro(2), m)
    x = [0.35 0.65]
    dx = zero(x)
    dp = map(zero, ps)
    Enzyme.autodiff(Enzyme.Reverse, _rectifier_loss, Enzyme.Active,
        Enzyme.Const(m), Enzyme.Duplicated(ps, dp), Enzyme.Duplicated(x, dx))
    h = 1e-5
    for i in eachindex(x)
        delta = zero(x)
        delta[i] = h
        fd = (_rectifier_loss(m, ps, x + delta) - _rectifier_loss(m, ps, x - delta)) / (2h)
        @test dx[i] ≈ fd rtol=1e-4
    end
    ref = loss_gradient(m, ps, x, zero(x))
    @test dp.r ≈ length(x) .* ref.gradient.r
    target = first(m(x, (; r=[log(1.5)]), st))
    initial = mse(first(m(x, ps, st)), target)
    opt = Optimisers.setup(Adam(0.04), ps)
    for _ in 1:60
        step = train_step(m, ps, opt, x, target)
        ps, opt = step.ps, step.opt
    end
    @test mse(first(m(x, ps, st)), target) < initial / 100
    @test only(components(m, ps)) ≈ 1500 rtol=0.05
end

@testset "Inductance and derived dielectric parameters" begin
    b = Amber.CircuitBuilder(:LossyFilter)
    g = Amber.ground!(b)
    v, mid, out = map(n -> Amber.node!(b, n), (:v, :mid, :out))
    Amber.add!(b, Amber.voltage_source(v, g; dc=1.0); name=:Supply)
    Amber.add!(b, Amber.resistor(v, mid; value=25.0); name=:R)
    Amber.add!(b, Amber.inductor(mid, out; value=1e-3); name=:L)
    dielectric = Amber.Polypropylene(loss_tangent=0.02, reference_frequency=1000.0)
    Amber.add!(b, Amber.capacitor(out, g; value=1e-6, dielectric); name=:C)
    cc = Amber.compile(Amber.finish(b); specialization_limit=0)
    @test !isempty(Amber.parameter_dependencies(cc))
    analysis = Amber.Transient(0.0=>100e-6; initial=:discharged, max_step=2e-6, adaptive=false)
    m = AmberLayer(cc; analysis, trainable=(l="L.value", c="C.value"),
        outputs=(Amber.voltage(:out), Amber.current(:L)))
    check_derivatives(m, zeros(0, 1))
end
