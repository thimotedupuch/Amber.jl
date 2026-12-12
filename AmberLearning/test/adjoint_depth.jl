using Test
include(joinpath(@__DIR__, "..", "examples", "adjoint_depth.jl"))

@testset "Circuit descent and centered directions" begin
    point = depth_point(2, 1, true; samples = 1, directions = 1)
    @test point.after < point.before
    @test point.adders == 6
    layer = only(point.layers)
    @test !layer.near_zero
    @test layer.cosine > 0.99
    @test layer.ratio ≈ 1 rtol = 0.01
    @test length(point.checks) == 2
    for check in point.checks
        @test check.adjoint ≈ check.centered rtol = 0.01
        @test check.ideal ≈ check.centered rtol = 0.01
    end
end

@testset "Bounded writes and depth CSV" begin
    @test_throws ArgumentError depth_point(2, 1, false; levels = 1)
    p = ((gplus = [0.0], gminus = [1.0]),)
    blocked = ((gplus = [2.0], gminus = [-1.0]),)
    @test depth_write(p, blocked, 0:0.5:1) == (p, nothing)
    mktempdir() do directory
        csv = joinpath(directory, "depth.csv")
        point = only(depth_sweep(; widths = (2,), depths = (1,), architectures = (true,),
            phases = (1e-4,), levels = 256, samples = 1, csv, refine = false))
        @test isempty(point.checks)
        @test abs(point.write.to - point.write.from) ≈ 2e-3 / 255
        @test point.gain == point.before - point.after > 0
        header, row = readlines(csv)
        @test length(split(header, ',')) == length(split(row, ','))
        @test "write_layer" in split(header, ',')
    end
end
