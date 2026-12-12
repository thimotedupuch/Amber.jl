using AmberLearning
import Amber

function phase_pair(coupling; rotation = 0.0, offset = 1.1)
    b = Amber.CircuitBuilder(:PhasePair)
    ground = Amber.ground!(b)
    unity = Amber.node!(b, :unity)
    Amber.add!(b, Amber.voltage_source(unity, ground; dc = 1.0); name = :bias)
    block = QuadratureOscillator()
    left = instantiate!(b, block; name = :a, ground, unity, phase = rotation)
    right = instantiate!(b, block; name = :b, ground, unity, phase = rotation + offset)
    instantiate!(b, ReciprocalCoupler(coupling); name = :link, ground, left, right)
    instantiate!(b, PhaseReadout(); name = :correlation, ground, signal = left, reference = right)
    trace = Amber.transient(Amber.finish(b), 0.0 => 4e-3; initial = :discharged,
        method = :trapezoidal, adaptive = false, max_step = 1e-5)
    return Amber.ustrip.(Amber.V, Amber.observation(trace, :correlation))
end

if abspath(PROGRAM_FILE) == @__FILE__
    for coupling in (-20e-6, 0.0, 20e-6)
        println(coupling, " S → ", last(phase_pair(coupling)), " V")
    end
end
