include("../examples/phase_pair.jl")

@testset "Reciprocal phase blocks" begin
    @test_throws ArgumentError QuadratureOscillator(capacitance = 0)
    @test_throws ArgumentError ReciprocalCoupler(NaN)
    positive = phase_pair(20e-6)
    @test last(positive) > 0.95
    @test last(phase_pair(-20e-6)) < -0.95
    @test last(phase_pair(0.0)) ≈ cos(1.1) atol = 0.01
    @test positive ≈ phase_pair(20e-6; rotation = 0.7) rtol = 1e-4
end
