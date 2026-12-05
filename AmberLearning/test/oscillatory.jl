@testset "Reciprocal conductance oscillatory memory" begin
    original = [1, 1, -1, 1, -1, -1]
    bank = oscillatory_conductances(reshape(original, :, 1))
    @test bank.gplus == transpose(bank.gplus)
    @test all(bank.gplus .>= 0) && all(bank.gminus .>= 0)
    @test bank.gminus[1, 4] > 0 && bank.gplus[1, 2] > 0

    cue = copy(original)
    cue[3] = 1
    phases = ifelse.(cue .== 1, 0.0, π) .+ range(0.06, 0.21; length = length(cue))
    recalled = oscillatory_recall(bank, phases; cycles = 10, steps_per_cycle = 48)
    @test isempty(Amber.check(recalled.design))
    @test sign.(recalled.similarity[:, 1]) == cue
    @test recalled.pixels == original
    @test minimum(recalled.amplitude[:, end]) > 0.5
    @test minimum(recalled.similarity[:, end] .* original) > 0.99
    reference = Amber.ustrip.(Amber.V, Amber.voltage(recalled.trace, :oscillator_x_1))
    @test maximum(reference[(end - 47):end]) > 0.5
    @test minimum(reference[(end - 47):end]) < -0.5
end
