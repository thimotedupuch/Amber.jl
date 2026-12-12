import Random
@testset "Measurement-only calibration" begin
    levels = Ref((4.0,))
    phases = Symbol[]
    function program!(phase, x)
        push!(phases, phase)
        levels[] = x
    end
    rng = Random.Xoshiro(42)
    run(read; kwargs...) = calibration_step!(program!, read, rng, levels[], (0,), (10,); kwargs...)
    first_step = run(() -> levels[][1]^2; gain = 0.25)
    @test first_step.levels == levels[] == (2.,)
    @test first_step.cell_writes == 4
    @test phases == [:plus, :minus, :restore, :commit]
    @test run(() -> levels[][1]^2; step = 2).levels == (1.,)
    empty!(phases)
    @test_throws ArgumentError run(() -> 0; perturbation = 2)
    @test isempty(phases)
    @test_throws ErrorException run(() -> error("instrument failure"))
    @test phases == [:plus, :restore]
    @test levels[] == (1.,)
    @test_throws ArgumentError run(() -> NaN)
    @test last(phases) == :restore
    @test_throws DimensionMismatch calibration_step!(program!, identity, rng, (1,), (), (3,))
    fail_commit(phase, x) = phase == :commit ? error("write failed") : program!(phase, x)
    @test_throws ErrorException calibration_step!(fail_commit, () -> 1, rng, levels[], (0,), (10,))
    @test last(phases) == :restore
    @test run(() -> 0; method = :random).levels == (1.,)
end

@testset "Calibration from measured programming levels" begin
    rng = Random.Xoshiro(2)
    state = Ref((5.,))
    program(phase, values) = (state[] = round.(values))
    result = calibration_step!(program, () -> only(state[])^2, rng, (5,), (0,), (10,);
        readback = identity, perturbation = 1.4, gain = 0.16)
    @test only(result.requested) ≈ 3.4
    @test result.levels == state[] == (3.,)
    @test_throws ArgumentError calibration_step!(program, () -> 1, rng, state[], (0,), (10,);
        readback = identity, perturbation = 0.1)
    @test state[] == (3.,)
    initial = HopfieldCrossbar(1, 1, 1; levels = 101, conductance_range = (1e-6, 101e-6))
    original = fill(51e-6, length(initial.conductances))
    device = Ref(program_memristors(initial, original))
    function calibrate(writer; cells = [2])
        calibration_step!(device, writer, () -> (device[].conductances[2] - 41e-6)^2,
            rng, (51e-6,); cells, perturbation = 2e-6, gain = 0.25)
    end
    @test_throws ArgumentError calibrate(PulseWriter(budget = 0))
    @test device[].conductances ≈ original
    result = calibrate(PulseWriter())
    @test only(result.levels) ≈ 46e-6
    @test result.reads == result.pulses + 4
    @test result.pulses == 4
    @test getproperty.(result.commands, :phase) == [:plus, :minus, :restore, :commit]
    @test device[].conductances[2] ≈ 46e-6
    @test device[].conductances[1] ≈ original[1]
    @test device[].compiled.topology === initial.compiled.topology
    @test_throws ArgumentError calibrate(PulseWriter(); cells = [0])
end

@testset "Selective programming and recovery" begin
    rng = Random.Xoshiro(7)
    model = HopfieldCrossbar(1, 1, 1; levels = 101, conductance_range = (1e-6, 101e-6))
    original = fill(51e-6, length(model.conductances))
    device = Ref(program_memristors(model, original))
    function run_selected(read; cells = (2, 1))
        calibration_step!(device, PulseWriter(), read, rng, (51e-6, 51e-6);
            cells, perturbation = 3e-6, gain = 0.1)
    end
    @test_throws ArgumentError run_selected(() -> 0; cells = (2, 2))
    @test_throws ErrorException run_selected(() -> error("measurement failed"))
    @test device[].conductances ≈ original
    result = run_selected(() -> 0)
    @test result.reads == result.pulses + 8
    @test result.cell_writes == 8
    @test device[].conductances ≈ original
end
