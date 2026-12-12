@testset "Standalone neuron and reciprocal components" begin
    @test_throws ArgumentError ProgrammableSynapse(-1)
    @test_throws ArgumentError LeakyIntegrator(capacitance = 0)
    @test_throws ArgumentError NudgePort(centered = true, beta = 1.0)
    @test_throws ArgumentError ReciprocalArray([0.0;;])
    b = Amber.CircuitBuilder(:OneCell)
    ground = Amber.ground!(b)
    left = Amber.node!(b, :left)
    membrane = Amber.node!(b, :membrane)
    Amber.add!(b, Amber.voltage_source(left, ground; dc = 0.4); name = :drive)
    synapse = instantiate!(b, ProgrammableSynapse(40e-6); name = :link, left, right = membrane)
    instantiate!(b, LeakyIntegrator(); name = :neuron, membrane, ground)
    @test synapse.path == "link.value"
    cc = Amber.compile(Amber.finish(b))
    measured(c) = only(Amber.voltage(Amber.operating_point(c), :membrane))
    @test measured(cc) ≈ 0.2 * Amber.V
    handle = Amber.parameter_handle(cc, synapse.path)
    @test measured(Amber.with_parameters(cc, handle => 120e-6)) ≈ 0.3 * Amber.V
end

@testset "DC interface checks" begin
    src = BufferedRC()
    load = LoadedRC()
    spec = (; swing = (0., 1.), accepted = (-0.1, 1.1), max_current = 3e-6)
    @test check_drive(src, load; spec...).required ≈ 2.5e-6
    @test check_drive(src, src; spec...).required == 0
    @test_throws ArgumentError check_drive(src, load; spec..., accepted = (0., 0.9))
    @test_throws ArgumentError check_drive(src, load; spec..., max_current = 2e-6)
    @test_throws ArgumentError check_drive(src, CoincidenceNeuron(); spec..., input = :delayed)
    @test parameter_specs(CoincidenceNeuron()).direct.value == 40e-6
    @test isempty(parameter_specs(src))
end
