include("../examples/signal_codes.jl")

@testset "Two-tone resonators and digital reference" begin
    @test_throws ArgumentError tone_experiment((1e3, 1e3))
    @test_throws ArgumentError tone_experiment((2e3, 5e3))
    for tones in ((1e3, 3e3), (4e3, 2e3))
        result = tone_experiment(tones)
        @test result.analog_tones == result.digital_tones == sort(collect(tones))
        @test result.duration ≈ 8e-3
        @test result.settling ≈ 6e-3
        for (f, amplitude) in zip(TONE_BANK, result.digital)
            @test amplitude ≈ (f in tones ? 1.0 : 0.0) atol = 1e-4
        end
    end
end

@testset "Equal-charge pulse codes" begin
    result = pulse_code_experiment()
    long, dense = result.long, result.dense
    @test long.charge ≈ dense.charge
    @test long.charge ≈ 0.8e-9
    for code in (long, dense)
        @test code.reference ≈ code.charge / 1e-9 atol = 1e-4
        @test 0 < code.limited < code.reference
    end
    @test dense.leaky > long.leaky + 0.05
    @test dense.limited > long.limited + 0.005
end
