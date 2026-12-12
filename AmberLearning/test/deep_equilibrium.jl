include("../examples/deep_equilibrium.jl")

@testset "Layered reciprocal EP" begin
    @test_throws ArgumentError HopfieldCrossbar(1, (), 1)
    @test_throws ArgumentError HopfieldCrossbar(1, (2, 0), 1)
    net = HopfieldCrossbar(1, (2, 2), 1)
    @test length(net.cell_nodes) == 14
    @test all(i <= 4 && j in 5:6 for (i, j) in net.cell_nodes[1:8])
    @test all(i in 5:6 && j in 7:8 for (i, j) in net.cell_nodes[9:12])
    @test net.cell_nodes[13:14] == [(7, 9), (8, 9)]
    centered = deep_equilibrium(beta = 0.03)
    simple = deep_equilibrium(centered = false, beta = 0.03)
    @test all(r -> r.elapsed ≈ 0.02, vcat(centered, simple))
    @test all(r -> r.reference_norm > 0 && r.dc_error < 0.01, centered)
    @test all(r -> r.transient_error < 0.02, centered)
    stronger = deep_equilibrium(beta = 0.15)
    @test all(i -> stronger[i].dc_error > 15centered[i].dc_error, eachindex(centered))
    @test all(i -> centered[i].dc_error < simple[i].dc_error, eachindex(centered))
end
