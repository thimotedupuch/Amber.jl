_run(cc, a::Amber.SmallSignal, record) = (Amber.simulate(cc, a), nothing)

# A complex output z is stored as two real channels. For the cotangent
# w = dL/dRe(z) - i*dL/dIm(z), their joint contribution is Re(w*dz).
function _ac_loss(values, bias, ctx, probe, weights)
    stats = (; ctx.stats..., operating_point=bias)
    return real(sum(weights .* _read(values, (; ctx..., stats), probe)))
end

function _reverse_run(run, a::Amber.SmallSignal, paths, seed)
    (; cc, result, metrics) = run
    ctx = _context(result)
    bias = ctx.stats.operating_point
    temp, solver = a.temperature, result.analysis.solver
    g, c = Amber._static_dynamic_jacobians(cc, bias; mode=:dc, temperature=temp)
    dc = Amber._sensitivity_factor(g, solver, "singular bias Jacobian")
    frequencies = 2π * im .* result.axis
    factors = [Amber._sensitivity_factor(g + jw * c, solver, "singular AC Jacobian")
               for jw in frequencies]
    directions = map(k -> Amber._sensitivity_parameter_direction(cc, k), paths)
    gradient = zeros(length(paths))
    weights = complex.(seed[:,:,1], -seed[:,:,2])
    for (i, probe) in enumerate(metrics)
        probe isa _Probe && _direct!(gradient, probe, run, directions, weights[i,:])
    end
    # Differentiate (G + iωC) z = b at the solved bias. G and C change
    # both directly and through the DC operating point of nonlinear devices.
    for (j, rates) in enumerate(directions)
        df, dg, dcq = Amber._sensitivity_parameter_stamps(cc, rates, bias, length(g.nzval), temp, true)
        dbias = -(dc \ df)
        Amber._sensitivity_state_stamps!(dg, dcq, cc, bias, dbias, temp)
        db = Amber._sensitivity_excitation(cc, rates, a.source)
        dz = similar(result.values)
        dsystem = convert(AbstractMatrix{ComplexF64}, g)
        for (k, jw) in enumerate(frequencies)
            dsystem.nzval .= dg .+ jw .* dcq
            dz[:,k] = factors[k] \ (db - dsystem * result.values[:,k])
        end
        for (i, probe) in enumerate(metrics)
            if probe isa AbstractVector
                gradient[j] += real(sum(weights[i,:] .* _read(dz, ctx, probe)))
            else
                gradient[j] += only(Enzyme.autodiff(Enzyme.set_runtime_activity(Enzyme.Forward), _ac_loss, Enzyme.Duplicated,
                    Enzyme.Duplicated(result.values, dz), Enzyme.Duplicated(bias, dbias),
                    Enzyme.Const(ctx), Enzyme.Const(probe), Enzyme.Const(weights[i,:])))
            end
        end
    end
    return gradient
end
