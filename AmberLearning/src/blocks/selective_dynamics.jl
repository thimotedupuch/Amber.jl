function _variable_time(kind, time_constant, gain)
    τ = _dynamic_positive(time_constant, "time constant")
    isfinite(gain) || throw(ArgumentError("gain must be finite"))
    function build(b, inputs, outputs, g, name)
        _dynamic_ports(inputs, outputs, 2, 1)
        input, control = inputs
        output = only(outputs)
        _ct_state!(b, output, g, Symbol(name,:_state), τ, 0)
        _ct_current!(b, (input, control, output), output, g, name,
            (u,c,x) -> u + _ct_sigmoid(gain*c)*(u-x),
            (u,c,x) -> (1+_ct_sigmoid(gain*c), gain*_ct_sigmoid_prime(gain*c)*(u-x),
                -_ct_sigmoid(gain*c)))
    end
    return AnalogBlock(kind, (; time_constant=τ,gain,ninputs=2,noutputs=1); build)
end

"""
    VariableTimeConstant(time_constant; gain=1)

Track the signal input with effective time constant
`time_constant/(1 + sigmoid(gain*control))`. The control is the second input.
"""
VariableTimeConstant(time_constant; gain=1) = _variable_time(:VariableTimeConstant,time_constant,gain)

function _ct_selective(kind, n; time_constant=1)
    n isa Integer && n > 0 || throw(ArgumentError("channel count must be positive"))
    τ = _ct_times(time_constant,n)
    function build(b, inputs, outputs, g, name)
        _dynamic_ports(inputs, outputs, 2n, n)
        for i in 1:n
            u, c, out = inputs[i], inputs[n+i], outputs[i]
            weight(u,c) = u*_ct_sigmoid(c)
            partials(u,c) = (_ct_sigmoid(c), u*_ct_sigmoid_prime(c))
            tag = Symbol(name,:_channel_,i)
            if kind === :SelectiveSSM
                _ct_state!(b,out,g,tag,τ[i],0)
                _ct_current!(b,(u,c,out),out,g,tag,
                    (u,c,x) -> _ct_sigmoid(c)*(u+x/2),
                    (u,c,x) -> (_ct_sigmoid(c),_ct_sigmoid_prime(c)*(u+x/2),_ct_sigmoid(c)/2))
            else
                _ct_voltage!(b,(u,c),out,g,tag,weight,partials)
            end
        end
    end
    return AnalogBlock(kind,(; time_constants=τ,ninputs=2n,noutputs=n);build)
end

"""
Gate both input injection and state retention using dedicated control voltages.
For each channel, `τ*dx/dt = g*u - (1 - g/2)*x`, with `g = sigmoid(vcontrol)`.
"""
SelectiveSSM(channels=1; time_constant=1) = _ct_selective(:SelectiveSSM,channels;time_constant)

"""Measure each channel multiplied by the sigmoid of a dedicated control voltage."""
SelectiveReadout(channels=1) = _ct_selective(:SelectiveReadout,channels)

function _ct_tunable(kind, frequency, damping, tuning_gain)
    ω = 2π*_dynamic_positive(frequency,"frequency")
    damping = _dynamic_positive(damping,"damping")
    isfinite(tuning_gain) || throw(ArgumentError("invalid tuning gain"))
    function build(b, inputs, outputs, g, name)
        _dynamic_ports(inputs, outputs, 2, 1)
        u,c = inputs
        x,y = only(outputs), _ct_node(b,name,:quadrature)
        _ct_state!(b,x,g,Symbol(name,:_x),1,0)
        _ct_state!(b,y,g,Symbol(name,:_y),1,0)
        if kind === :VariableDamping
            decay(c) = damping*(0.5+_ct_sigmoid(tuning_gain*c))
            damping_slope(c) = damping*tuning_gain*_ct_sigmoid_prime(tuning_gain*c)
            _ct_current!(b,(x,y,c),x,g,Symbol(name,:_rotation_x),
                (x,y,c)->(1-decay(c))*x-ω*y,
                (x,y,c)->(1-decay(c),-ω,-damping_slope(c)*x))
            _ct_current!(b,(x,y,u,c),y,g,Symbol(name,:_rotation_y),
                (x,y,u,c)->ω*x+(1-decay(c))*y+u,
                (x,y,u,c)->(ω,1-decay(c),1,-damping_slope(c)*y))
        else
            tune(c) = ω*(1+0.9*tanh(tuning_gain*c))
            tuning_slope(c) = 0.9*ω*tuning_gain*(1-tanh(tuning_gain*c)^2)
            _ct_current!(b,(x,y,c),x,g,Symbol(name,:_rotation_x),
                (x,y,c)->(1-damping)*x-tune(c)*y,
                (x,y,c)->(1-damping,-tune(c),-tuning_slope(c)*y))
            _ct_current!(b,(x,y,u,c),y,g,Symbol(name,:_rotation_y),
                (x,y,u,c)->tune(c)*x+(1-damping)*y+u,
                (x,y,u,c)->(tune(c),1-damping,1,tuning_slope(c)*x))
        end
    end
    return AnalogBlock(kind,(; frequency,damping,tuning_gain,ninputs=2,noutputs=1);build)
end

"""Wire a damped quadrature mode with a second input controlling decay."""
VariableDamping(frequency; damping=1, gain=1) = _ct_tunable(:VariableDamping,frequency,damping,gain)

"""Wire a voltage-tunable quadrature resonator. The second input tunes rotation frequency."""
TunableResonator(frequency; damping=1, tuning_gain=1) = _ct_tunable(:TunableResonator,frequency,damping,tuning_gain)

"""Wire arbitrary linear input injection and readout around grounded capacitor states."""
MIMOSSM(C,A,B,D,E) = _state_space(:MIMOSSM,C,A,B,D,E)

"""
    LowRankSSM(C, diagonal, left, right, B, D, E)

Wire a linear state-space model whose coupling is
`Diagonal(diagonal) + left * right'`. The factors wire through one intermediate voltage node per rank.
"""
function LowRankSSM(C,diagonal,left,right,B,D,E)
    base = LinearAlgebra.Diagonal(collect(diagonal))
    L = _ct_matrix(:LowRankSSM,left)
    R = _ct_matrix(:LowRankSSM,right)
    size(L) == size(R) && size(base,1) == size(L,1) ||
        throw(DimensionMismatch("invalid low-rank factor dimensions"))
    return _state_space(:LowRankSSM,C,base,B,D,E;
        coupling_factors=(L,R), params=(; left=L,right=R))
end

"""
    ComplexSSM(A, B, D, E)

Wire complex linear dynamics as paired real and imaginary capacitor states.
Inputs and readouts are ordered as all real channels, then all imaginary channels.
"""
function ComplexSSM(A,B,D,E)
    real_block(M) = [real.(M) -imag.(M); imag.(M) real.(M)]
    return _state_space(:ComplexSSM,ones(2 * size(A,1)),real_block(A),real_block(B),real_block(D),real_block(E))
end

"""Wire a linear voltage readout from a bank of state voltages."""
function StateMixer(weights)
    W = _ct_matrix(:StateMixer,weights)
    p,m = size(W)
    function build(b, inputs, outputs, g, name)
        _dynamic_ports(inputs,outputs,m,p)
        for i in 1:p
            _ct_sum!(b,inputs,outputs[i],g,Symbol(name,:_row_,i),view(W,i,:))
        end
    end
    return AnalogBlock(:StateMixer,(; weights=W,ninputs=m,noutputs=p);build)
end

"""Wire multiple RC time scales driven by a shared voltage input."""
MultiscaleSSM(time_constants) = _rc_block(:MultiscaleSSM,time_constants,1)
