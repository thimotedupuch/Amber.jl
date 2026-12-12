include("../examples/spike_assignment.jl")

@testset "Order assignment from a shared delay bank" begin
    first = run_spike_assignment(seed = 17)
    second = run_spike_assignment(swapped = first.labels[1] === :AB)
    @test second.labels == reverse(first.labels)
    @test first.probes == second.probes
    @test first.weights == reverse(second.weights)
    @test first.weights[1] != first.weights[2]
    for result in (first, second)
        @test result.accuracy == 1
        @test map(x -> x.decision, result.held_out) == result.labels
        for row in result.weights
            @test all(>(0), row)
            @test row[1] + row[2] ≈ 40
            @test row[3] + row[4] ≈ 200
        end
    end
end
