"""
    Integrator(C; initial_voltage)

Accumulate input current as charge on capacitance C in farads.
"""
function Integrator end

"""
    LeakyIntegrator(R, C; initial_voltage)

Integrate current with a parallel resistive leak and time constant R times C.
"""
function LeakyIntegrator end

"""
    RCBank(time_constants; resistance)

Drive independent first-order memories with one input. Specify time constants in
seconds.
"""
function RCBank end

"""
    RCCascade(time_constants; buffered)

Connect successive RC stages with optional isolation to control interstage loading.
"""
function RCCascade end

"""
    Resonator(dt; R=100, L=1e-3, C=1e-6, trainable=(:C,))
    Resonator(R, L, C; topology)  # planned

Form a damped RLC mode with natural angular frequency 1/sqrt(LC).
"""
function Resonator end

"""
    ResonatorBank(modes)

Expose individual responses of parallel resonant modes driven by a shared signal.
"""
function ResonatorBank end

"""
    AnalogStateSpace(C, A, B, D, E)

Represent C dx/dt = A x + B u with measured output D x + E u.
"""
function AnalogStateSpace end

"""
    DiagonalSSM(time_constants)

Store independent exponentially decaying states with the specified time scales.
"""
function DiagonalSSM end

"""
    CascadeSSM(stages)

Drive each continuous state from the preceding stage.
"""
function CascadeSSM end

"""
    CoupledSSM(capacitances, couplings)

Interconnect capacitive states through a matrix of conductances or transconductances.
"""
function CoupledSSM end

"""
    ResonantSSM(modes)

Represent oscillatory state pairs with specified frequencies and damping.
"""
function ResonantSSM end

"""
    NonlinearSSM(states, activation)

Introduce a nonlinear current response into the state dynamics.
"""
function NonlinearSSM end

"""
    GatedSSM(states, gates)

Modulate state injection or decay with input-dependent gates.
"""
function GatedSSM end
