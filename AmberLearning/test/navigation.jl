@testset "Navigate nested physical parameter trees" begin
    dense = DenseCrossbar(1, 1)
    model = Sequential(Residual(Sequential(dense, dense)), DenseCrossbar(1, 1; path = :head))
    matrix = fill(0.1, 1, 1)
    tree = conductance_parameters(model, ((matrix, matrix), matrix))
    circuit = generate_adjoint(model, tree, [0.2]; target = [0.1])
    @test layer_parameters(circuit, tree, 2) === tree[1][2]
    @test layer_parameters(circuit, tree, "head") === tree[2]
    @test_throws ArgumentError layer_info(circuit, :anonymous)
    @test_throws BoundsError layer_info(circuit, 4)
    @test_throws DimensionMismatch layer_parameters(circuit, tree[1], 2)
    @test_throws DimensionMismatch layer_parameters(circuit, (tree[1], (;)), 3)
end
