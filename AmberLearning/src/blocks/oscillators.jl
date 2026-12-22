function _wire_oscillator!(b, x, y, gnd, name, frequency, amplitude)
    ω = 2π * frequency
    controls = ((x, gnd), (y, gnd))
    for (i, node) in enumerate((x, y))
        j = 3-i
        rotation = i == 1 ? -ω : ω
        radius_error(v) = 2 - (v[1]^2 + v[2]^2) / amplitude^2
        current(v, _) = ω * radius_error(v) * v[i] + rotation * v[j]
        function gradient(v, _)
            direct = ω * (radius_error(v) - 2v[i]^2 / amplitude^2)
            cross = rotation - 2ω * v[i] * v[j] / amplitude^2
            return i == 1 ? (direct, cross, 0.0, 0.0) : (cross, direct, 0.0, 0.0)
        end
        Amber.add!(b, Amber.capacitor(node, gnd; value=1, initial_voltage=i == 1 ? amplitude : 0);
            name=Symbol(name, :_C_, i))
        Amber.add!(b, Amber.conductance(node, gnd; value=ω); name=Symbol(name, :_bias_, i))
        Amber.add!(b, Amber.behavioral_current_source(controls, gnd, node; current, gradient);
            name=Symbol(name, :_osc_, i))
    end
    return nothing
end

"""
    Oscillator(; frequency, amplitude=1)

Wire a free-running two-state oscillator with radial amplitude stabilization.
The capacitor initial conditions seed a sinusoid at the nominal frequency.
"""
function Oscillator(; frequency, amplitude=1)
    frequency = _dynamic_positive(frequency, "frequency")
    amplitude = _dynamic_positive(amplitude, "amplitude")
    function build(b, inputs, outputs, gnd, name)
        _dynamic_ports(inputs, outputs, 0, 1)
        y = Amber.node!(b, Symbol(name, :_quadrature))
        return _wire_oscillator!(b, only(outputs), y, gnd, name, frequency, amplitude)
    end
    return AnalogBlock(:Oscillator, (; frequency, amplitude, ninputs=0, noutputs=1); build)
end

"""
    CoupledOscillators(oscillators, couplings)

Connect two-state oscillators through diffusive transconductance coupling on
both oscillator coordinates. Each row gives the incoming coupling strengths.
One external voltage input injects current into each oscillator's first state.
"""
function CoupledOscillators(oscillators, couplings)
    blocks = collect(oscillators)
    n = length(blocks)
    n > 0 && all(b -> b isa AnalogBlock && b.kind === :Oscillator, blocks) ||
        throw(ArgumentError("expected oscillator blocks"))
    K = float.(Matrix(couplings))
    size(K) == (n, n) || throw(DimensionMismatch("invalid coupling size"))
    all(isfinite, K) || throw(ArgumentError("couplings must be finite"))
    function build(b, inputs, outputs, gnd, name)
        _dynamic_ports(inputs, outputs, n, n)
        quadrature = [Amber.node!(b, Symbol(name, :_quadrature_, i)) for i in 1:n]
        for i in 1:n
            p = blocks[i].params
            _wire_oscillator!(b, outputs[i], quadrature[i], gnd, Symbol(name, :_, i), p.frequency, p.amplitude)
            Amber.add!(b, Amber.transconductance(inputs[i], gnd, gnd, outputs[i]; gm=1);
                name=Symbol(name, :_drive_, i))
            for j in 1:n
                (i == j || iszero(K[i,j])) && continue
                for (k, nodes) in enumerate((outputs, quadrature))
                    Amber.add!(b, Amber.transconductance(nodes[j], nodes[i], gnd, nodes[i]; gm=K[i,j]);
                        name=Symbol(name, :_coupling_, i, :_, j, :_, k))
                end
            end
        end
        return nothing
    end
    return AnalogBlock(:CoupledOscillators, (; oscillators=blocks, couplings=K, ninputs=n, noutputs=n); build)
end

"""
    PhaseDetector(; gain=1)

Wire a phase comparator producing `gain*sin(a-b)`, with voltage-encoded
phases in radians.
"""
function PhaseDetector(; gain=1)
    isfinite(gain) || throw(ArgumentError("gain must be finite"))
    function build(b, inputs, outputs, gnd, name)
        _dynamic_ports(inputs, outputs, 2, 1)
        controls = ((inputs[1], gnd), (inputs[2], gnd))
        voltage(v, _) = gain * sin(v[1] - v[2])
        function gradient(v, _)
            slope = gain * cos(v[1] - v[2])
            return (slope, -slope, 0.0, 0.0)
        end
        Amber.add!(b, Amber.behavioral_voltage_source(controls, only(outputs), gnd; voltage, gradient);
            name=Symbol(name, :_detector))
        return nothing
    end
    return AnalogBlock(:PhaseDetector, (; gain, ninputs=2, noutputs=1); build)
end

function _reservoir(kind, network, readout)
    combined = readout === identity ? network : Sequential(network, readout)
    return _dynamic_wrapper(kind, combined; params=(; readout))
end

"""Wire coupled oscillators and a caller-supplied electrical synchronization readout."""
SynchronizationLayer(oscillators; readout) = _reservoir(:SynchronizationLayer, oscillators, readout)

"""Expose a wired dynamical network with an optional electrical readout block."""
Reservoir(network; readout=identity) = _reservoir(:Reservoir, network, readout)

"""Expose an electrical RC reservoir's relaxation features."""
RCReservoir(network; readout=identity) = _reservoir(:RCReservoir, network, readout)

"""Expose an electrical RLC reservoir's mode responses."""
RLCReservoir(network; readout=identity) = _reservoir(:RLCReservoir, network, readout)

"""Wire a nonlinear electrical activation block between the reservoir and its readout."""
NonlinearReservoir(network; activation, readout=identity) =
    _reservoir(:NonlinearReservoir, Sequential(network, activation), readout)

"""Expose an electrical oscillator network with an optional readout block."""
OscillatorReservoir(oscillators; readout=identity) =
    _reservoir(:OscillatorReservoir, oscillators, readout)
