_dynamic_positive(x, label) =
    isfinite(x) && x > 0 ? float(x) : throw(ArgumentError("$label must be positive and finite"))

_dynamic_vector(x::Number) = [x]
_dynamic_vector(x) = collect(x)

function _dynamic_constants(values, label)
    result = [_dynamic_positive(x, label) for x in values]
    isempty(result) && throw(ArgumentError("$label cannot be empty"))
    return result
end

function _dynamic_ports(inputs, outputs, ninputs, noutputs)
    length(inputs) == ninputs && length(outputs) == noutputs ||
        throw(DimensionMismatch("expected $ninputs inputs and $noutputs outputs"))
end

function _integrator(C, R, initial_voltage)
    C = _dynamic_positive(C, "capacitance")
    isfinite(initial_voltage) || throw(ArgumentError("initial voltage must be finite"))
    function build(b, inputs, outputs, gnd, name)
        _dynamic_ports(inputs, outputs, 1, 1)
        vin, out = only(inputs), only(outputs)
        Amber.add!(b, Amber.voltage_source(vin, out; dc=0); name=Symbol(name, :_sense))
        Amber.add!(b, Amber.capacitor(out, gnd; value=C, initial_voltage); name=Symbol(name, :_C))
        Amber.add!(b, Amber.resistor(out, gnd; value=isfinite(R) ? R : 1e12); name=Symbol(name, :_R))
        return nothing
    end
    kind = isfinite(R) ? :LeakyIntegrator : :Integrator
    return AnalogBlock(kind, (; C, R, initial_voltage, ninputs=1, noutputs=1); build)
end

"""
    Integrator(C; initial_voltage=0)

Accumulate current in a grounded capacitor through a zero-volt sensing source.
A 1 TΩ shunt provides a DC path.
"""
Integrator(C; initial_voltage=0) = _integrator(C, Inf, initial_voltage)

"""
    LeakyIntegrator(R, C; initial_voltage=0)

Integrate current on a grounded capacitor with a parallel resistive leak.
"""
LeakyIntegrator(R, C; initial_voltage=0) =
    _integrator(C, _dynamic_positive(R, "resistance"), initial_voltage)

function _state_space(kind, C, A, B, D, E; params=(;), build=nothing, coupling_factors=nothing)
    C = C isa AbstractVector ? Matrix(LinearAlgebra.Diagonal(C)) : float.(Matrix(C))
    A, B, D, E = map(x -> float.(Matrix(x)), (A, B, D, E))
    n = size(A, 1)
    m = size(B, 2)
    p = size(D, 1)
    n > 0 && m > 0 && p > 0 && size(A) == size(C) == (n, n) &&
        size(B) == (n, m) && size(D) == (p, n) && size(E) == (p, m) ||
        throw(DimensionMismatch("incompatible state-space matrices"))
    all(x -> all(isfinite, x), (C, A, B, D, E)) ||
        throw(ArgumentError("state-space matrices must be finite"))
    if isnothing(build) && LinearAlgebra.isdiag(C) && all(>(0), LinearAlgebra.diag(C))
        build = (b, inputs, outputs, gnd, name) ->
            _wire_state_space!(b, inputs, outputs, gnd, name, C, A, B, D, E; coupling_factors)
    end
    isnothing(build) && throw(ArgumentError("electrical realization requires positive diagonal capacitance"))
    return AnalogBlock(kind, merge(params, (; C, A, B, D, E, ninputs=m, noutputs=p)); build)
end

function _wire_state_space!(b, inputs, outputs, gnd, name, C, A, B, D, E; coupling_factors=nothing)
    _dynamic_ports(inputs, outputs, size(B, 2), size(D, 1))
    states = [Amber.node!(b, Symbol(name, :_state_, i)) for i in axes(A, 1)]
    controls = vcat(states, inputs)
    injection = hcat(A, B)
    readout = hcat(D, E)
    if !isnothing(coupling_factors)
        left, right = coupling_factors
        intermediate = [Amber.node!(b, Symbol(name,:_rank_,i)) for i in axes(right,2)]
        for (i, node) in enumerate(intermediate)
            _ct_sum!(b, states, node, gnd, Symbol(name,:_rank_sum_,i), view(right,:,i))
        end
        append!(controls, intermediate)
        injection = hcat(injection, left)
    end
    for (i, node) in enumerate(states)
        Amber.add!(b, Amber.capacitor(node, gnd; value=C[i,i]); name=Symbol(name, :_C_, i))
        g = A[i,i] < 0 ? -A[i,i] : 1.0
        Amber.add!(b, Amber.conductance(node, gnd; value=g); name=Symbol(name, :_bias_, i))
        for (j, control) in enumerate(controls)
            gm = injection[i,j] + (i == j ? g : 0)
            iszero(gm) && continue
            Amber.add!(b, Amber.transconductance(control, gnd, gnd, node; gm);
                name=Symbol(name, :_gm_, i, :_, j))
        end
    end
    for (i, output) in enumerate(outputs)
        terms = findall(!iszero, view(readout, i, :))
        if isempty(terms)
            Amber.add!(b, Amber.voltage_source(output, gnd; dc=0); name=Symbol(name, :_zero_, i))
        end
        previous = gnd
        for (k, j) in enumerate(terms)
            node = k == length(terms) ? output : Amber.node!(b, Symbol(name, :_sum_, i, :_, k))
            Amber.add!(b, Amber.voltage_controlled_voltage_source(
                controls[j], gnd, node, previous; gain=readout[i,j]); name=Symbol(name, :_gain_, i, :_, j))
            previous = node
        end
    end
    return nothing
end

"""
    AnalogStateSpace(C, A, B, D, E)

Build a network for `C dx/dt = A*x + B*u` and measure `D*x + E*u`.
Positive diagonal capacitances C support capacitor states, voltage-controlled
current injection, and isolated voltage readout.
"""
AnalogStateSpace(C, A, B, D, E) = _state_space(:AnalogStateSpace, C, A, B, D, E)

function _rc_block(kind, time_constants, resistance; cascade=false, buffered=true)
    τ = _dynamic_constants(time_constants, "time constants")
    R = _dynamic_positive(resistance, "resistance")
    n = length(τ)
    G = inv(R)
    A = zeros(n, n)
    B = zeros(n, 1)
    for i in 1:n
        A[i, i] = -G
        if !cascade || i == 1
            B[i, 1] = G
        else
            A[i, i-1] = G
            if !buffered
                A[i-1, i] = G
                A[i-1, i-1] -= G
            end
        end
    end
    function build(b, inputs, outputs, gnd, name)
        _dynamic_ports(inputs, outputs, 1, n)
        for i in 1:n
            source = only(inputs)
            if cascade && i > 1
                source = outputs[i-1]
                if buffered
                    source = Amber.node!(b, Symbol(name, :_buffer_, i))
                    Amber.add!(b, Amber.voltage_controlled_voltage_source(
                        outputs[i-1], gnd, source, gnd; gain=1); name=Symbol(name, :_follower_, i))
                end
            end
            Amber.add!(b, Amber.resistor(source, outputs[i]; value=R); name=Symbol(name, :_R_, i))
            Amber.add!(b, Amber.capacitor(outputs[i], gnd; value=τ[i]/R); name=Symbol(name, :_C_, i))
        end
        return nothing
    end
    return _state_space(kind, τ ./ R, A, B, Matrix{Float64}(LinearAlgebra.I, n, n), zeros(n, 1);
        params=(; time_constants=τ, resistance=R, buffered), build)
end

"""
    RCBank(time_constants; resistance=1)

Drive independent RC memories with one voltage. The output contains each stage
voltage.
"""
RCBank(time_constants; resistance=1) = _rc_block(:RCBank, time_constants, resistance)

"""
    RCCascade(time_constants; buffered=true)

Connect successive RC stages with unit resistances. With `buffered=false`,
each stage electrically loads its predecessor. The output exposes all taps.
"""
RCCascade(time_constants; buffered=true) =
    _rc_block(:RCCascade, time_constants, 1; cascade=true, buffered)

"""
    Resonator(R, L, C; topology=:series)

Form a damped RLC mode. The three-component form builds a circuit. A series mode
accepts a voltage drive. A parallel mode accepts a current drive encoded as a
voltage through a unit transconductance in electrical assembly.
"""

function Resonator(R, L, C; topology=:series)
    R = _dynamic_positive(R, "resistance")
    L = _dynamic_positive(L, "inductance")
    C = _dynamic_positive(C, "capacitance")
    topology in (:series, :parallel) || throw(ArgumentError("expected :series or :parallel topology"))
    A, B = topology === :series ? ([0 1; -1 -R], reshape([0, 1], 2, 1)) :
        ([-inv(R) -1; 1 0], reshape([1, 0], 2, 1))
    function build(b, inputs, outputs, gnd, name)
        _dynamic_ports(inputs, outputs, 1, 1)
        vin, out = only(inputs), only(outputs)
        if topology === :series
            mid = Amber.node!(b, Symbol(name, :_mid))
            Amber.add!(b, Amber.resistor(vin, mid; value=R); name=Symbol(name, :_R))
            Amber.add!(b, Amber.inductor(mid, out; value=L); name=Symbol(name, :_L))
        else
            Amber.add!(b, Amber.transconductance(vin, gnd, gnd, out; gm=1); name=Symbol(name, :_drive))
            Amber.add!(b, Amber.resistor(out, gnd; value=R); name=Symbol(name, :_R))
            Amber.add!(b, Amber.inductor(out, gnd; value=L); name=Symbol(name, :_L))
        end
        Amber.add!(b, Amber.capacitor(out, gnd; value=C); name=Symbol(name, :_C))
        return nothing
    end
    return _state_space(:Resonator, [C, L], A, B, [1 0], zeros(1, 1);
        params=(; R, L, capacitance=C, topology), build)
end

"""
    ResonatorBank(modes)

Drive a collection of three-component `Resonator` blocks or `(R, L, C)` tuples
with a shared input and one electrical output for each mode.
"""
function ResonatorBank(modes)
    blocks = [mode isa AnalogBlock ? mode : Resonator(mode...) for mode in modes]
    !isempty(blocks) && all(block -> block.kind === :Resonator, blocks) ||
        throw(ArgumentError("expected one or more RLC resonators"))
    n = length(blocks)
    function build(b, inputs, outputs, gnd, name)
        _dynamic_ports(inputs, outputs, 1, n)
        for i in eachindex(blocks)
            blocks[i].build(b, inputs, [outputs[i]], gnd, Symbol(name, :_, i))
        end
        return nothing
    end
    return AnalogBlock(:ResonatorBank, (; modes=blocks, ninputs=1, noutputs=n); build)
end

"""Independent first-order capacitor memories with a common voltage drive."""
DiagonalSSM(time_constants) = _rc_block(:DiagonalSSM, time_constants, 1)

"""Successive buffered first-order memories, with stage time constants in seconds."""
CascadeSSM(stages) = _rc_block(:CascadeSSM, stages, 1; cascade=true)

"""
    CoupledSSM(capacitances, couplings)

Use `couplings` as a signed transconductance matrix in `C dx/dt = A*x + u`.
Read all state voltages and inject one current per state. Electrical assembly
encodes each drive current as a voltage through a unit transconductance.
"""
function CoupledSSM(capacitances, couplings)
    C = _dynamic_constants(capacitances, "capacitances")
    n = length(C)
    I = Matrix{Float64}(LinearAlgebra.I, n, n)
    return _state_space(:CoupledSSM, C, couplings, I, I, zeros(n, n))
end

"""
    ResonantSSM(modes)

Oscillatory state pairs. Each mode is a tuple `(frequency, damping)` with
frequency in hertz and damping rate in inverse seconds. A shared input drives
the second state of each pair. The readout measures the first state of each pair.
"""
function ResonantSSM(modes)
    modes = collect(modes)
    n = length(modes)
    A = zeros(2n, 2n)
    B = zeros(2n, 1)
    D = zeros(n, 2n)
    for (i, (frequency, damping)) in enumerate(modes)
        ω = 2π * _dynamic_positive(frequency, "frequency")
        isfinite(damping) && damping >= 0 || throw(ArgumentError("invalid damping"))
        p, q = 2i-1, 2i
        A[p, q] = -ω
        A[q, p] = ω
        A[p, p] = A[q, q] = -damping
        B[q, 1] = D[i, p] = 1
    end
    return _state_space(:ResonantSSM, ones(2n), A, B, D, zeros(n, 1); params=(; modes))
end

function _ssm_initial(states)
    states isa Integer && states <= 0 && throw(ArgumentError("state count must be positive"))
    initial = states isa Integer ? zeros(states) : _dynamic_vector(states)
    !isempty(initial) && all(isfinite, initial) || throw(ArgumentError("invalid initial states"))
    return initial
end

_local_slope(f, x) = begin
    h = cbrt(eps(Float64)) * max(1, abs(x))
    (f(x+h) - f(x-h)) / (2h)
end

function _nonlinear_ssm(kind, states, law, partials)
    initial = _ssm_initial(states)
    n = length(initial)
    function build(b, inputs, outputs, gnd, name)
        _dynamic_ports(inputs, outputs, n, n)
        for i in eachindex(initial)
            input, output = inputs[i], outputs[i]
            controls = ((output, gnd), (input, gnd))
            current(v, _) = law(v[1], v[2])
            gradient(v, _) = (partials(v[1], v[2])..., 0.0, 0.0)
            Amber.add!(b, Amber.capacitor(output, gnd; value=1, initial_voltage=initial[i]);
                name=Symbol(name, :_C_, i))
            Amber.add!(b, Amber.resistor(output, gnd; value=1); name=Symbol(name, :_leak_, i))
            Amber.add!(b, Amber.behavioral_current_source(controls, gnd, output; current, gradient);
                name=Symbol(name, :_drive_, i))
        end
        return nothing
    end
    return AnalogBlock(kind, (; initial, ninputs=n, noutputs=n); build)
end

"""
    NonlinearSSM(states, activation; derivative)

Build independent grounded capacitor states with unit leakage and injected
current `activation(x + u)`. Provide a local derivative for the current law,
or use its default finite-difference derivative. `states` is the state count
or a vector of capacitor initial voltages.
"""
function NonlinearSSM(states, activation; derivative=x -> _local_slope(activation, x))
    law(x, u) = activation(x + u)
    partials(x, u) = (derivative(x + u), derivative(x + u))
    return _nonlinear_ssm(:NonlinearSSM, states, law, partials)
end

"""
    GatedSSM(states, gates; derivative)

Build capacitor states with unit leakage and injected current `gates(u)*u`.
`gates` is a scalar constitutive law applied independently to each input.
"""
function GatedSSM(states, gates; derivative=u -> _local_slope(gates, u))
    law(x, u) = gates(u) * u
    partials(x, u) = (0.0, gates(u) + derivative(u) * u)
    return _nonlinear_ssm(:GatedSSM, states, law, partials)
end
