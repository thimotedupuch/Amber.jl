struct SeriesRLC{T}
    dt::T
end

"""Series R, L and grounded C. Drive in volts, read capacitor voltage at step ends."""
function Resonator(dt::T; R=100, L=1e-3, C=1e-6, trainable=(:C,)) where {T<:AbstractFloat}
    isfinite(dt) && dt > 0 || throw(ArgumentError("expected a positive time step"))
    return CircuitLayer(SeriesRLC(dt), (; R=T[R], L=T[L], C=T[C]);
        inputs=(:vin,), outputs=(:vout,), trainable)
end

function (s::SeriesRLC)(x::AbstractArray{<:Any,3}, p)
    # Backward Euler with i_new = i + dt/L * (vin - R*i_new - v_new).
    a = s.dt ./ p.L
    b = s.dt ./ p.C
    denominator = 1 .+ a .* (p.R .+ b)
    y = similar(x)
    v = zero(x[:, :, 1])
    i = zero(v)
    for t in axes(x, 3)
        i = (i .+ a .* (x[:, :, t] .- v)) ./ denominator
        v = v .+ b .* i
        y[:, :, t] = v
    end
    return y
end

"""Build the corresponding continuous Amber circuit with a prescribed source waveform."""
function amber_circuit(m::CircuitLayer{<:SeriesRLC}, ps, waveform)
    p = components(m, ps)
    b = Amber.CircuitBuilder(:SeriesRLC)
    g = Amber.ground!(b)
    vin, mid, out = map(n -> Amber.node!(b, n), (:vin, :mid, :vout))
    Amber.add!(b, Amber.voltage_source(vin, g; waveform); name=:source)
    Amber.add!(b, Amber.resistor(vin, mid; value=only(p.R)); name=:R)
    Amber.add!(b, Amber.inductor(mid, out; value=only(p.L)); name=:L)
    Amber.add!(b, Amber.capacitor(out, g; value=only(p.C)); name=:C)
    return Amber.finish(b)
end

struct DifferentialCrossbarKernel{T}
    resistance::T
end

"""Differential conductance matrices (S) with a transimpedance readout (Ω)."""
function DifferentialCrossbar(plus::AbstractMatrix{T}, minus::AbstractMatrix{T};
                  resistance=1000, trainable=(:plus, :minus)) where {T<:AbstractFloat}
    size(plus) == size(minus) || throw(DimensionMismatch("unmatched conductance arrays"))
    r = T(resistance)
    isfinite(r) && r > 0 || throw(ArgumentError("invalid transimpedance"))
    ports(prefix, n) = ntuple(i -> Symbol(prefix, i), n)
    return CircuitLayer(DifferentialCrossbarKernel(r), (; plus, minus);
        inputs=ports(:vin, size(plus, 2)), outputs=ports(:vout, size(plus, 1)), trainable)
end

(d::DifferentialCrossbarKernel)(x::AbstractMatrix, p) = (d.resistance .* (p.plus .- p.minus)) * x

_gradient_node(k, i, j) = Symbol(:grad_, k, :_, i, :_, j)

"""
Build a DC crossbar experiment for one input and target. The two
transconductors per cell drive a common load with opposite polarities.
Multiplier outputs encode per-example log derivatives in volts.
"""
function amber_circuit(m::CircuitLayer{<:DifferentialCrossbarKernel}, ps, x::AbstractVector, target::AbstractVector)
    length(x) == length(m.inputs) && length(target) == length(m.outputs) ||
        throw(DimensionMismatch("one voltage per port required"))
    b = Amber.CircuitBuilder(:Crossbar)
    g = Amber.ground!(b)
    p = components(m, ps)
    r = m.simulate.resistance
    function drive(name, dc)
        node = Amber.node!(b, name)
        Amber.add!(b, Amber.voltage_source(node, g; dc))
        return node
    end
    inputs = [drive(m.inputs[j], x[j]) for j in eachindex(x)]
    for i in eachindex(target)
        out = Amber.node!(b, m.outputs[i])
        ref = drive(Symbol(:target, i), target[i])
        Amber.add!(b, Amber.resistor(out, g; value=r))
        for (j, vin) in enumerate(inputs)
            Amber.add!(b, Amber.transconductance(vin, g, g, out; gm=p.plus[i,j]))
            Amber.add!(b, Amber.transconductance(vin, g, out, g; gm=p.minus[i,j]))
            for k in m.trainable
                node = Amber.node!(b, _gradient_node(k, i, j))
                gain = 2r * p[k][i,j] / length(target)
                a, c = k === :plus ? (out, ref) : (ref, out)
                Amber.add!(b, Amber.analog_multiplier(a, c, vin, g, node, g; gain))
                Amber.add!(b, Amber.resistor(node, g; value=1e6))
            end
        end
    end
    return Amber.finish(b)
end

"""Read local multiplier voltages from Amber operating points and average on the host."""
function amber_gradient(m::CircuitLayer{<:DifferentialCrossbarKernel}, ps, x::AbstractMatrix, target::AbstractMatrix)
    size(target) == (length(m.outputs), size(x, 2)) && !isempty(x) ||
        throw(DimensionMismatch("invalid batch"))
    gradient = map(zero, ps)
    y = similar(target, Float64)
    for t in axes(x, 2)
        op = Amber.operating_point(amber_circuit(m, ps, x[:,t], target[:,t]))
        readvolt(name) = Amber.ustrip(Amber.V, only(Amber.voltage(op, name)))
        y[:,t] .= map(readvolt, m.outputs)
        for k in m.trainable, index in CartesianIndices(gradient[k])
            gradient[k][index] += readvolt(_gradient_node(k, Tuple(index)...)) / size(x, 2)
        end
    end
    return (; loss=mse(y, target), gradient)
end

# Physical assembly uses nominal components. AmberLayer selects trainable
# component paths after all stages have been wired together.
function _wire!(m::CircuitLayer{<:SeriesRLC}, b, ins, outs, g, name)
    p = m.nominal
    mid = Amber.node!(b,Symbol(name,:_mid))
    Amber.add!(b,Amber.resistor(only(ins),mid;value=only(p.R));name=Symbol(name,:_R))
    Amber.add!(b,Amber.inductor(mid,only(outs);value=only(p.L));name=Symbol(name,:_L))
    Amber.add!(b,Amber.capacitor(only(outs),g;value=only(p.C));name=Symbol(name,:_C))
end

function _wire!(m::CircuitLayer{<:DifferentialCrossbarKernel}, b, ins, outs, g, name)
    for (i,out) in enumerate(outs)
        Amber.add!(b,Amber.resistor(out,g;value=m.simulate.resistance);name=Symbol(name,:_R,i))
        for (j,vin) in enumerate(ins)
            for (key,a,c) in ((:plus,g,out),(:minus,out,g))
                gm = m.nominal[key][i,j]
                Amber.add!(b,Amber.transconductance(vin,g,a,c;gm);name=Symbol(name,:_,key,:_,i,:_,j))
            end
        end
    end
end

function _apply(m::CircuitLayer{<:DifferentialCrossbarKernel}, x::Union{Number,AbstractVector})
    y = m.simulate(reshape(_as_channels(x),:,1),m.nominal)
    _one_or_many(vec(y))
end
