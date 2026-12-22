_ct_node(b, name, suffix...) = Amber.node!(b, Symbol(name, :_, suffix...))
_ct_sigmoid(x) = (1 + tanh(x/2))/2
_ct_sigmoid_prime(x) = (1 - tanh(x/2)^2)/4

function _ct_voltage!(b, controls, out, g, name, law, partials)
    n = length(controls)
    n <= 4 || throw(ArgumentError("behavioral voltage source supports up to four controls"))
    voltage(v, _) = law(v[1:n]...)
    gradient(v, _) = (partials(v[1:n]...)..., ntuple(_ -> 0.0, 4-n)...)
    Amber.add!(b, Amber.behavioral_voltage_source(Tuple((x,g) for x in controls), out, g;
        voltage, gradient); name)
end

function _ct_current!(b, controls, out, g, name, law, partials)
    n = length(controls)
    n <= 4 || throw(ArgumentError("behavioral current source supports up to four controls"))
    current(v, _) = law(v[1:n]...)
    gradient(v, _) = (partials(v[1:n]...)..., ntuple(_ -> 0.0, 4-n)...)
    Amber.add!(b, Amber.behavioral_current_source(Tuple((x,g) for x in controls), g, out;
        current, gradient); name)
end

function _ct_sum!(b, controls, out, g, name, gains; bias=0)
    length(controls) == length(gains) || throw(DimensionMismatch("invalid voltage sum"))
    indices = findall(!iszero, gains)
    previous = g
    if !iszero(bias) || isempty(indices)
        previous = isempty(indices) ? out : _ct_node(b, name, :bias)
        Amber.add!(b, Amber.voltage_source(previous, g; dc=bias); name=Symbol(name, :_bias))
    end
    for (k, j) in enumerate(indices)
        node = k == length(indices) ? out : _ct_node(b, name, k)
        Amber.add!(b, Amber.voltage_controlled_voltage_source(controls[j], g, node,
            previous; gain=gains[j]); name=Symbol(name, :_, k))
        previous = node
    end
    return nothing
end

function _ct_matrix(kind, weights)
    W = float.(Matrix(weights))
    !isempty(W) && all(isfinite, W) || throw(ArgumentError("$kind needs a finite nonempty matrix"))
    return W
end

function _ct_times(time_constants, n)
    τ = time_constants isa Number ? fill(_dynamic_positive(time_constants, "time constant"), n) :
        _dynamic_constants(time_constants, "time constants")
    length(τ) == n || throw(DimensionMismatch("expected one time constant per state"))
    return τ
end

function _ct_state!(b, out, g, name, τ, initial)
    Amber.add!(b, Amber.capacitor(out, g; value=τ, initial_voltage=initial); name=Symbol(name, :_C))
    Amber.add!(b, Amber.resistor(out, g; value=1); name=Symbol(name, :_R))
end

function _ct_recurrent(kind, W, U; time_constant=1, bias=zeros(size(W,1)),
                       activation=tanh, derivative=x -> _local_slope(activation, x),
                       initial=zeros(size(W,1)))
    W = _ct_matrix(kind, W)
    U = _ct_matrix(kind, U)
    n, m = size(W)
    size(U) == (n,n) && length(bias) == length(initial) == n ||
        throw(DimensionMismatch("incompatible recurrent cell parameters"))
    initial, bias = collect(initial), collect(bias)
    all(isfinite, initial) && all(isfinite, bias) || throw(ArgumentError("invalid initial voltage or bias"))
    τ = _ct_times(time_constant, n)
    function build(b, inputs, outputs, g, name)
        _dynamic_ports(inputs, outputs, m, n)
        controls = vcat(inputs, outputs)
        for i in 1:n
            sum = _ct_node(b, name, :sum_, i)
            _ct_state!(b, outputs[i], g, Symbol(name, :_state_, i), τ[i], initial[i])
            _ct_sum!(b, controls, sum, g, Symbol(name, :_sum_, i), vcat(W[i,:], U[i,:]); bias=bias[i])
            _ct_current!(b, (sum,), outputs[i], g, Symbol(name, :_activation_, i),
                activation, x -> (derivative(x),))
        end
    end
    return AnalogBlock(kind, (; W, U, bias, initial, time_constants=τ, activation, ninputs=m, noutputs=n); build)
end

"""
    RecurrentCell(W, U; time_constant=1, activation=tanh, bias, initial)

Wire `τ*dx/dt = activation.(W*u + U*x + bias) - x`. Capacitor
voltages are available at the output terminals.
"""
RecurrentCell(W, U; kwargs...) = _ct_recurrent(:RecurrentCell, W, U; kwargs...)

"""Wire a continuous-time recurrent network with one capacitor per state."""
ContinuousTimeRNN(W, U; kwargs...) = _ct_recurrent(:ContinuousTimeRNN, W, U; kwargs...)

function _ct_gate(kind; gain, bias)
    all(isfinite, (gain, bias)) || throw(ArgumentError("invalid gain or bias"))
    function build(b, inputs, outputs, g, name)
        _dynamic_ports(inputs, outputs, 1, 1)
        _ct_voltage!(b, inputs, only(outputs), g, name, x -> _ct_sigmoid(gain*x+bias),
            x -> (gain*_ct_sigmoid_prime(gain*x+bias),))
    end
    return AnalogBlock(kind, (; gain, bias, ninputs=1, noutputs=1); build)
end

"""Map a control voltage to a sigmoid forget factor between zero and one."""
ForgetGate(; gain=1, bias=0) = _ct_gate(:ForgetGate; gain, bias)

"""Map a control voltage to a sigmoid update factor between zero and one."""
UpdateGate(; gain=1, bias=0) = _ct_gate(:UpdateGate; gain, bias)

"""Map a control voltage to a sigmoid reset factor between zero and one."""
ResetGate(; gain=1, bias=0) = _ct_gate(:ResetGate; gain, bias)

function _ct_gated_cell(kind, time_constant, initial)
    τ = _dynamic_positive(time_constant, "time constant")
    isfinite(initial) || throw(ArgumentError("initial voltage must be finite"))
    n = 4
    function build(b, inputs, outputs, g, name)
        _dynamic_ports(inputs, outputs, n, 1)
        candidate, gate1, gate2, gate3 = inputs
        state = kind === :GRUCell ? only(outputs) : _ct_node(b, name, :state)
        _ct_state!(b, state, g, Symbol(name, :_state), τ, initial)
        if kind === :GRUCell
            combined = _ct_node(b, name, :candidate)
            _ct_voltage!(b, (candidate, gate2, gate3), combined, g, Symbol(name, :_reset),
                (x,r,h) -> tanh(x + _ct_sigmoid(r)*h),
                (x,r,h) -> begin
                    d = 1 - tanh(x + _ct_sigmoid(r)*h)^2
                    (d, d*_ct_sigmoid_prime(r)*h, d*_ct_sigmoid(r))
                end)
            _ct_current!(b, (state, combined, gate1), state, g, Symbol(name, :_update),
                (x,c,z) -> x + _ct_sigmoid(z)*(c-x),
                (x,c,z) -> (1-_ct_sigmoid(z), _ct_sigmoid(z), _ct_sigmoid_prime(z)*(c-x)))
        else
            _ct_current!(b, (state, candidate, gate1, gate2), state, g, Symbol(name, :_gates),
                (x,c,i,f) -> _ct_sigmoid(f)*x + _ct_sigmoid(i)*tanh(c),
                (x,c,i,f) -> (_ct_sigmoid(f), _ct_sigmoid(i)*(1-tanh(c)^2),
                    _ct_sigmoid_prime(i)*tanh(c), _ct_sigmoid_prime(f)*x))
            _ct_voltage!(b, (state, gate3), only(outputs), g, Symbol(name, :_read),
                (x,o) -> _ct_sigmoid(o)*tanh(x),
                (x,o) -> (_ct_sigmoid(o)*(1-tanh(x)^2), _ct_sigmoid_prime(o)*tanh(x)))
        end
    end
    return AnalogBlock(kind, (; time_constant=τ, initial, ninputs=n, noutputs=1); build)
end

"""
    GRUCell(; time_constant=1, initial=0)

Wire one continuous gated recurrent state. Connect candidate drive, update
logit, reset logit and recurrent candidate drive to the four inputs.
"""
GRUCell(; time_constant=1, initial=0) = _ct_gated_cell(:GRUCell, time_constant, initial)

"""
    LSTMCell(; time_constant=1, initial=0)

Wire one continuous memory capacitor and a gated readout. Inputs are
candidate drive followed by input, forget and output gate logits.
"""
LSTMCell(; time_constant=1, initial=0) = _ct_gated_cell(:LSTMCell, time_constant, initial)

"""
    LiquidCell(; time_constant=1, gain=1)

Wire a liquid time-constant cell. A control voltage sets the rate of
relaxation toward the signal input through a smoothly gated conductance.
"""
LiquidCell(; time_constant=1, gain=1) = _variable_time(:LiquidCell, time_constant, gain)

"""
    LiquidNetwork(W, U; time_constant=1, gain=1)

Wire a voltage-driven recurrent network with shared input-dependent
relaxation. The final input controls the time constants of all states.
"""
function LiquidNetwork(W, U; time_constant=1, gain=1)
    W = _ct_matrix(:LiquidNetwork, W)
    U = _ct_matrix(:LiquidNetwork, U)
    n, m = size(W)
    size(U) == (n,n) || throw(DimensionMismatch("incompatible recurrent matrix"))
    τ = _ct_times(time_constant, n)
    cells = [LiquidCell(; time_constant=t, gain) for t in τ]
    function build(b, inputs, outputs, g, name)
        _dynamic_ports(inputs, outputs, m+1, n)
        controls = vcat(inputs[1:m], outputs)
        for i in 1:n
            total, target = _ct_node(b, name, :sum_, i), _ct_node(b, name, :target_, i)
            _ct_sum!(b, controls, total, g, Symbol(name, :_sum_, i), vcat(W[i,:],U[i,:]))
            _ct_voltage!(b, (total,), target, g, Symbol(name, :_activation_, i),
                tanh, x -> (1-tanh(x)^2,))
            _wire!(cells[i], b, [target, inputs[end]], [outputs[i]], g, Symbol(name, :_cell_, i))
        end
    end
    return AnalogBlock(:LiquidNetwork, (; W,U,time_constants=τ,gain,ninputs=m+1,noutputs=n); build)
end
