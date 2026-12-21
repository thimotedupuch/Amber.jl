import Enzyme
using LinearAlgebra: I

_history(z,m) = m.scale .* Amber.evaluate_residual(m.program.q,z,m.p,m.time)
_residual(z,m) = Amber.evaluate_residual(m.program.f,z,m.p,m.time) .+ _history(z,m)

# BDF1 uses the difference of the two charges, even for nonlinear storage.
function _step_equation(p,z,prev,m)
    step = (; m.program,p,m.scale,m.time)
    return _residual(z,step) .- _history(prev,step)
end

function _parameter_product(p,z,prev,m,lambda)
    n = size(p,1)
    basis = Matrix{Reactant.unwrapped_eltype(p)}(I,n,n)
    out = zero(p)
    for k in 1:n
        seed = zero(p) .+ basis[:,k]
        col = only(Enzyme.autodiff(Enzyme.Forward,_step_equation,Enzyme.Duplicated,
            Enzyme.Duplicated(p,seed),Enzyme.Const(z),Enzyme.Const(prev),Enzyme.Const(m)))
        out[k:k,:] .= sum(lambda .* col)
    end
    return out
end

# One seed per unknown suffices because columns are independent.
function _jacobian(f, z, model)
    n, batch = size(z)
    j = similar(z,n,n,batch)
    basis = Matrix{Reactant.unwrapped_eltype(z)}(I,n,n)
    for k in 1:n
        seed = zero(z) .+ basis[:,k]
        j[:,k,:] = only(Enzyme.autodiff(Enzyme.Forward, f, Enzyme.Duplicated,
            Enzyme.Duplicated(z,seed), Enzyme.Const(model)))
    end
    return j
end

_system(::Val{false},z,m) = nothing
_system(::Val{true},z,m) = _jacobian(_residual,z[:,1:1],m)[:,:,1]
_solve(factor,model,z,rhs) = factor \ (rhs .- _residual(zero(z),model))

function _solve(::Nothing,model,z,rhs)
    T = Reactant.unwrapped_eltype(z)
    tolerance = 64eps(T)
    err = zero(z)
    worst = one(eltype(z))
    iter = 0
    Reactant.@trace while (iter < 128) & (worst > tolerance)
        δ = lu(_jacobian(_residual,z,model)) \ (_residual(z,model) .- rhs)
        # Damping and convergence are independent across the batch.
        z = z .- δ ./ max.(one(T), 4 .* maximum(abs.(δ); dims=1))
        err = abs.(δ) ./ (1 .+ abs.(z))
        worst = maximum(err)
        iter += 1
    end
    ok = maximum(err; dims=1) .<= tolerance
    return ifelse.(ok,z,T(NaN))
end

_adjoint_solve(factor,model,z,rhs) = factor \ rhs
function _adjoint_solve(::Nothing,model,z,rhs)
    j = _jacobian(_residual,z,model)
    return lu(permutedims(j,(2,1,3))) \ rhs
end
