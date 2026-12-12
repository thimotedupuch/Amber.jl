import Random
import Lux
import LuxCore

@testset "Lux dense crossbar mapping" begin
    x = Float32[0.5 -0.3; -0.2 0.7]
    for activation in (identity, tanh), use_bias in (false, true)
        layer = Lux.Dense(2 => 3, activation; use_bias)
        ps, st = LuxCore.setup(Random.Xoshiro(42), layer)
        block, p = DenseCrossbar(layer, ps)
        expected, _ = LuxCore.apply(layer, x, ps, st)
        @test forward(block, p, x) ≈ expected
    end
    @test_throws ArgumentError DenseCrossbar(Lux.Dense(2 => 3, sin), (;))
end

@testset "Lux nested residual realization" begin
    model = Lux.Chain(; hidden = Lux.SkipConnection(Lux.Chain(Lux.Dense(2 => 2, tanh)), +),
        readout = Lux.Dense(2 => 1; use_bias = false))
    ps, st = LuxCore.setup(Random.Xoshiro(123), model)
    x = Float32[0.3 -0.5; -0.2 0.6]
    block, p = realize(model, ps; floor = 1f-6)
    @test forward(block, p, x) ≈ first(LuxCore.apply(model, x, ps, st))
    circuit = generate_adjoint(block, p, x[:, 1]; target = [0.1])
    receipt = audit(circuit)
    hidden = layer_info(circuit, "model.hidden.layers.layer_1")
    @test hidden.index == 1
    @test device_origin(circuit, hidden.devices.gminus[2, 1]) ==
        (; index = 1, path = hidden.path, bank = :gminus, row = 2, column = 1, parameter = :weight)
    @test !layer_info(circuit, 2).bias
    @test_throws KeyError layer_info(circuit, "hidden")
    @test_throws KeyError device_origin(circuit, :unknown)
    @test receipt.valid
    @test receipt.layer_paths == (Symbol("model.hidden.layers.layer_1"), Symbol("model.readout"))
    @test size(receipt.conductance_devices[2].gplus) == (1, 2)
    @test_throws ArgumentError realize(model, (;))
    @test_throws ArgumentError realize(Lux.SkipConnection(Lux.Dense(2 => 2), *), (;))
    @test_throws "model.hidden" realize(Lux.Chain(; hidden = Lux.Dense(2 => 2, sin)), (; hidden = (;)))
end
