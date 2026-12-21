import Enzyme
using LinearAlgebra: I

# Incidence matrices map between nodal unknowns and device ports. Compile
# the device tuple into a single residual, vectorised across experiments.
function _device(cc,b,i,temp,T,g,transient)
    kind = Amber._batch_kind(b)
    p = b.parameters[i]
    port(j) = reshape(T.(Amber._sensitivity_projection(cc,b.terminals[j][i])),:,1)
    a = port(1) - port(2)
    if kind in (:behavioral_current_source,:behavioral_voltage_source)
        controls = ntuple(j -> permutedims(port(2j+1)-port(2j+2)),4)
        if kind === :behavioral_voltage_source
            branch = reshape(T.(Amber._sensitivity_projection(cc,b.branch_unknowns[i])),:,1)
            g .+= branch * a' + a * branch'
            return (; kind=Val(:source), a=-branch, controls, f=p.voltage)
        end
        return (; kind=Val(:source), a, controls, f=p.current)
    elseif kind === :switch && p.model isa Amber.SmoothSwitch
        m = p.model
        return (; kind=Val(:switch), a, ctrl=port(3)-port(4), threshold=T(m.threshold),
            width=T(max(abs(m.transition),eps())), on=T(inv(m.ron)), off=T(inv(m.roff)))
    elseif kind === :npn
        m = p.model
        return (; kind=Val(:npn), ce=port(1)-port(3), be=port(2)-port(3),
            vt=T(Amber._thermal_voltage(temp)), saturation=T(m.saturation_current),
            af=T(m.forward_beta/(1+m.forward_beta)), ar=T(m.reverse_beta/(1+m.reverse_beta)),
            early=T(m.early_voltage))
    elseif kind in (:nmos,:pmos) && p.model isa Amber.Level1MOSFET
        m = p.model
        return (; kind=Val(:mos), ds=port(1)-port(3), gs=port(2)-port(3),
            bs=port(4)-port(3), polarity=T(kind === :nmos ? 1 : -1),
            phi=T(2m.surface_potential), body=T(m.body_effect), threshold=T(m.threshold_voltage),
            beta=T(m.transconductance), modulation=T(m.channel_length_modulation))
    elseif kind === :diode
        m = p.model
        transient && (m.junction_capacitance != 0 || m.transit_time != 0) &&
            throw(ArgumentError("nonlinear diode charge needs CPU transient analysis"))
        return (; kind=Val(:diode), a, vt=T(Amber._thermal_voltage(temp)*m.ideality),
                saturation=T(m.saturation_current), breakdown=T(m.breakdown_voltage),
                reverse=T(m.breakdown_current))
    end
    throw(ArgumentError("unsupported Reactant primitive $kind, use CPU batching"))
end

_limited(u) = exp.(clamp.(u,-80,80)) .* (1 .+ max.(u .- 80,0)) .- 1
function _current(::Val{:diode}, d, z, t)
    v = permutedims(d.a) * z
    forward = _limited(v ./ d.vt)
    reverse = _limited(max.((.-v .- d.breakdown) ./ d.vt,0))
    return d.a * (d.saturation .* forward .- d.reverse .* reverse)
end

function _current(::Val{:switch}, d, z, t)
    ctl = permutedims(d.ctrl) * z
    fraction = (1 .+ tanh.((ctl .- d.threshold) ./ d.width)) ./ 2
    return d.a * ((d.off .+ (d.on - d.off) .* fraction) .* (permutedims(d.a) * z))
end

function _current(::Val{:npn}, d, z, t)
    vce = permutedims(d.ce) * z
    vbe = permutedims(d.be) * z
    f = d.saturation .* _limited(vbe ./ d.vt)
    r = d.saturation .* _limited((vbe .- vce) ./ d.vt)
    ic = d.af .* f .* (1 .+ vce ./ d.early) .- r
    ib = (1 - d.af) .* f .+ (1 - d.ar) .* r
    return d.ce * ic .+ d.be * ib
end

function _current(::Val{:mos}, d, z, t)
    ds = d.polarity .* (permutedims(d.ds) * z)
    gs = d.polarity .* (permutedims(d.gs) * z)
    bs = d.polarity .* (permutedims(d.bs) * z)
    low = min.(ds,0)
    root = sqrt.(max.(d.phi .+ low .- bs,eps(Float64)))
    over = max.(gs .- low .- d.threshold .- d.body .* (root .- sqrt(d.phi)),0)
    drop = min.(abs.(ds),over)
    current = d.beta .* drop .* (over .- drop ./ 2) .* (1 .+ d.modulation .* abs.(ds))
    return d.ds * (d.polarity .* ifelse.(ds .< 0, .-current, current))
end

function _current(::Val{:source}, d, z, t)
    inputs = map(s -> s * z, d.controls)
    return d.a * broadcast((u,v,w,x) -> d.f((u,v,w,x),t), inputs...)
end

function _residual(z, model)
    r = model.system * z
    for d in model.devices
        r = r .+ _current(d.kind,d,z,model.time)
    end
    return r
end

# One seed per unknown suffices because columns are independent.
function _jacobian(z, model)
    n, batch = size(z)
    j = similar(z,n,n,batch)
    basis = Matrix{Reactant.unwrapped_eltype(z)}(I,n,n)
    for k in 1:n
        seed = zero(z) .+ basis[:,k]
        j[:,k,:] = only(Enzyme.autodiff(Enzyme.Forward, _residual, Enzyme.Duplicated,
            Enzyme.Duplicated(z,seed), Enzyme.Const(model)))
    end
    return j
end

function _solve(::Tuple{}, factor, system, z, rhs, time)
    return factor \ rhs
end

function _solve(devices, factor, system, z, rhs, time)
    model = (; system, devices, time)
    T = Reactant.unwrapped_eltype(z)
    tolerance = 64eps(T)
    err = zero(z)
    worst = one(eltype(z))
    iter = 0
    Reactant.@trace while (iter < 128) & (worst > tolerance)
        δ = lu(_jacobian(z,model)) \ (_residual(z,model) .- rhs)
        # Damping and convergence are independent across the batch.
        z = z .- δ ./ max.(one(T), 4 .* maximum(abs.(δ); dims=1))
        err = abs.(δ) ./ (1 .+ abs.(z))
        worst = maximum(err)
        iter += 1
    end
    ok = maximum(err; dims=1) .<= tolerance
    return ifelse.(ok,z,T(NaN))
end

_adjoint_solve(::Tuple{}, factor, system, z, rhs, time) = factor \ rhs
function _adjoint_solve(devices, factor, system, z, rhs, time)
    j = _jacobian(z,(; system,devices,time))
    return lu(permutedims(j,(2,1,3))) \ rhs
end
