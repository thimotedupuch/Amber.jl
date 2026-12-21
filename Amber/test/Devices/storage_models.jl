using Test
using Amber

@testset "Constitutive storage models" begin
    @testset "Charge law" begin
        law = StorageLaw((v, _) -> v + v^3, (v, _) -> 1 + 3v^2, (v, _) -> 6v)
        @circuit ChargeStorage(; law) begin
            g = ground()
            p = node()
            R = resistor(p, g; value = 2)
            C = charge_capacitor(p, g; law)
            J = current_source(g, p; dc = 0.5, ac = 1, waveform = t -> 0.5 + t)
        end
        circuit = ChargeStorage(; law)
        ac = small_signal(circuit, [1.0])
        @test only(voltage(ac, :p)) ≈ inv(0.5 + 8π * im) * V
        @test only(current(ac, :C)) ≈ (8π * im / (0.5 + 8π * im)) * A
        @test only(charge(ac, :C)) ≈ (4 / (0.5 + 8π * im)) * C

        dt = 0.01
        tr = transient(circuit, 0.0 => 0.05; max_step = dt, saveat = dt,
            adaptive = false, method = :bdf1)
        stored = charge(tr, :C)
        @test all(isapprox.(diff(stored) ./ (dt * s), current(tr, :C)[2:end]; atol = 1e-8A))
        @test all(isapprox.(current(tr, :C)[2:end] + current(tr, :R)[2:end],
            (0.5 .+ dt .* (1:5)) .* A; atol = 1e-8A))

        cc = compile(circuit)
        point = [1.2]
        previous = [0.8]
        residual, jacobian = Amber.residual_jacobian(cc, point, previous, 0.05, 2.0)
        @test only(residual) ≈ 0.5 * 1.2 - 0.55 + law.slope(1.2, 300.0) * 0.8
        @test only(jacobian) ≈ 0.5 + 2 * law.slope(1.2, 300.0) + 0.8 * law.curvature(1.2, 300.0)
    end

    @testset "Saturable flux law" begin
        @circuit SaturableStorage begin
            g = ground()
            p = node()
            J = current_source(g, p; dc = 1, ac = 1, waveform = t -> 1 + t)
            L = saturable_inductor(p, g; inductance = 3H, saturated_inductance = 1H, saturation_current = 2A)
        end
        circuit = SaturableStorage()
        flux(i) = i + 4tanh(i / 2)
        ac = small_signal(circuit, [1.0])
        @test only(voltage(ac, :p)) ≈ 2π * im * (1 + 2sech(0.5)^2) * V
        dt = 0.01
        tr = transient(circuit, 0.0 => 0.05; max_step = dt, saveat = dt,
            adaptive = false, method = :bdf1)
        @test all(isapprox.(voltage(tr, :p)[2:end], diff(flux.(1 .+ dt .* (0:5))) ./ dt .* V; atol = 1e-8V))
        @test_throws ArgumentError saturable_inductor(:p, :n; inductance = 1, saturated_inductance = 2, saturation_current = 1)
    end

    @testset "Reciprocal mutual inductance" begin
        @circuit MutualStorage(; k) begin
            g = ground()
            p = node()
            q = node()
            J = current_source(g, p; ac = 1, waveform = t -> t)
            K = coupled_inductors(p, g, q, g; primary = 1H, secondary = 4H, coupling = k)
        end
        for sign in (-1, 1)
            k = sign * 0.5
            circuit = MutualStorage(; k)
            ac = small_signal(circuit, [1.0])
            @test only(voltage(ac, :p)) ≈ 2π * im * V
            @test only(voltage(ac, :q)) ≈ sign * 2π * im * V
            @test only(current(ac, :K, :primary)) ≈ 1A
            @test iszero(only(current(ac, :K, :secondary)))
            cc = compile(circuit)
            _, storage = storage_jacobian!(SimulationWorkspace(cc), cc, zeros(cc.n))
            @test Matrix(storage)[3:4, 3:4] ≈ -[1 sign; sign 4]
            tr = transient(cc, 0.0 => 0.05; max_step = 0.01, saveat = 0.01,
                adaptive = false, method = :bdf1)
            @test all(isapprox.(voltage(tr, :q)[2:end], sign * V; atol = 1e-8V))
        end
        @test_throws ArgumentError coupled_inductors(:a, :b, :c, :d; primary = 1, secondary = 1, coupling = 1)
    end
end

@testset "Saturable inductor circuit round trip" begin
    @circuit SavedSaturation begin
        g = ground()
        p = node()
        J = current_source(g, p; dc = 1, ac = 1)
        L = saturable_inductor(p, g; inductance = 3H, saturated_inductance = 1H, saturation_current = 2A)
    end
    original = SavedSaturation()
    restored = deserialize_circuit(serialize_circuit(original))
    @test voltage(small_signal(restored, [1.0]), :p) ≈ voltage(small_signal(original, [1.0]), :p)
end
