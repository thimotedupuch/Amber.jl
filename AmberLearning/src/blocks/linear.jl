"""
    Conductance(G)

Connect two nodes with conductance G in siemens. Branch current is G times the voltage
drop. Call the block as `block(vp, vn=0)` to compute branch current from
positive to negative terminal.
"""
function Conductance(G)
    _static_nonnegative((G,))
    return AnalogBlock(:Conductance, (; G), (vp, vn=0) -> G .* (vp .- vn);
        build=(b, inputs, outputs, gnd, name) -> begin
            _static_arity(inputs, outputs, 1, 1)
            _static_branch!(b, only(inputs), only(outputs), G, name)
        end)
end

"""
    DifferentialSynapse(plus, minus)

Encode a signed weight as the difference of two nonnegative conductances.
"""
function DifferentialSynapse(plus, minus)
    _static_nonnegative((plus, minus))
    return _static_array(:DifferentialSynapse, fill(plus - minus, 1, 1), (; plus, minus);
        evaluate=v -> (plus - minus) .* v)
end

"""
    Crossbar(weights; realization)

Map row voltages to column currents using `:transconductance`, `:passive`, or
`:differential`. Matrices use output rows and input columns.
"""
function Crossbar(weights; realization=:transconductance)
    realization === :transconductance && return TransconductanceArray(weights)
    realization === :passive && return PassiveCrossbar(weights)
    if realization === :differential
        gm = float.(weights)
        all(isfinite, gm) || throw(ArgumentError("expected finite transconductances"))
        plus, minus = max.(gm, 0), max.(-gm, 0)
        positive = TransconductanceArray(plus)
        negative = TransconductanceArray(-minus)
        return AnalogBlock(:TransconductanceArray, (; gm, plus, minus), x -> gm*x;
            build=(b, inputs, outputs, gnd, name) -> begin
                positive.build(b, inputs, outputs, gnd, Symbol(name, :_plus))
                negative.build(b, inputs, outputs, gnd, Symbol(name, :_minus))
            end)
    end
    throw(ArgumentError("unknown crossbar realization"))
end

"""
    PassiveCrossbar(G)

Connect rows and columns through passive conductances, retaining load-dependent column
voltages. Evaluate net current entering the columns with
`block(row_voltages, column_voltages)`. Matrices use output rows and input
columns.
"""
function PassiveCrossbar(G::AbstractMatrix)
    G = copy(G)
    _static_nonnegative(G)
    return AnalogBlock(:PassiveCrossbar, (; G), (rows, columns) -> begin
        length(rows) == size(G, 2) && length(columns) == size(G, 1) ||
            throw(DimensionMismatch("crossbar terminal count differs"))
        G * rows .- vec(sum(G; dims=2)) .* columns
    end; build=(b, inputs, outputs, gnd, name) -> begin
        _static_arity(inputs, outputs, size(G, 2), size(G, 1))
        for i in axes(G, 1), j in axes(G, 2)
            _static_branch!(b, inputs[j], outputs[i], G[i,j], Symbol(name, :_, i, :_, j))
        end
    end)
end

function _static_array(kind, G, params; evaluate=x -> G * x)
    return AnalogBlock(kind, params, evaluate; build=(b, inputs, outputs, gnd, name) -> begin
        _static_arity(inputs, outputs, size(G, 2), size(G, 1))
        for i in axes(G, 1), j in axes(G, 2)
            iszero(G[i,j]) && continue
            Amber.add!(b, Amber.transconductance(inputs[j], gnd, gnd, outputs[i]; gm=G[i,j]);
                name=Symbol(name, :_, i, :_, j))
        end
    end)
end

"""
    TransconductanceArray(gm)

Drive each output with a weighted sum of input voltages using controlled current
sources.
"""
function TransconductanceArray(gm::AbstractMatrix)
    gm = copy(gm)
    all(isfinite, gm) || throw(ArgumentError("expected finite transconductances"))
    return _static_array(:TransconductanceArray, gm, (; gm))
end

"""
    SparseCrossbar(rows, columns, connections)

Populate only the specified row-to-column branches. Each connection is
`(row, column, conductance)`. Evaluate as `block(row_voltages, column_voltages)`.
"""
function SparseCrossbar(rows::Integer, columns::Integer, connections)
    _static_positive((rows, columns))
    entries = collect(connections)
    for (row, column, G) in entries
        1 <= row <= rows && 1 <= column <= columns ||
            throw(ArgumentError("crossbar connection outside terminal range"))
        _static_nonnegative((G,))
    end
    return AnalogBlock(:SparseCrossbar, (; rows, columns, connections=entries),
        (x, y) -> begin
            _static_arity(x, y, rows, columns)
            [sum((G * (x[r] - y[c]) for (r, c, G) in entries if c == i); init=zero(eltype(x)))
                for i in 1:columns]
        end; build=(b, inputs, outputs, gnd, name) -> begin
            _static_arity(inputs, outputs, rows, columns)
            for (i, (r, c, G)) in enumerate(entries)
                _static_branch!(b, inputs[r], outputs[c], G, Symbol(name, :_, i))
            end
        end)
end

"""
    ProgrammableCrossbar(G; bounds, writer)

Associate array conductances with programming limits and a write model such as
AmberLearning.PulseWrite. Call `block(requested_conductances)` to obtain a new block
with the programmed values. The writer takes named tuples with a single matrix field
`G` and returns a named tuple with the programmed matrix.
"""
function ProgrammableCrossbar(G::AbstractMatrix; bounds, writer)
    G = copy(G)
    low, high = bounds
    _static_nonnegative((low, high))
    low <= high && all(g -> low <= g <= high, G) ||
        throw(ArgumentError("conductances outside programming bounds"))
    base = PassiveCrossbar(G)
    function evaluate(rows, columns)
        return base(rows, columns)
    end
    function evaluate(requested::AbstractMatrix)
        size(requested) == size(G) || throw(DimensionMismatch("programming request shape differs"))
        goal = clamp.(requested, low, high)
        programmed = writer((; G=copy(G)), (; G=goal)).G
        return ProgrammableCrossbar(clamp.(programmed, low, high); bounds, writer)
    end
    return AnalogBlock(:ProgrammableCrossbar, (; G, bounds, writer), evaluate; build=base.build)
end

"""
    ResistiveMixer(G)

Mix input voltages at a shared node through the specified branch conductances.
"""
function ResistiveMixer(G::AbstractVector)
    G = copy(G)
    _static_nonnegative(G)
    _static_positive((sum(G),))
    base = PassiveCrossbar(reshape(G, 1, :))
    return AnalogBlock(:ResistiveMixer, (; G), x -> transpose(G) * x ./ sum(G);
        build=base.build)
end

"""
    Bias(value; quantity)

Supply a trainable voltage or current offset at the operating point.
"""
Bias(value; quantity=:voltage) = _static_reference(:Bias, value, quantity)

function _static_arity(inputs, outputs, ni, no)
    length(inputs) == ni && length(outputs) == no ||
        throw(DimensionMismatch("expected $ni inputs and $no outputs"))
end

function _static_nonnegative(values)
    all(x -> isfinite(x) && x >= 0, values) ||
        throw(ArgumentError("expected finite nonnegative values"))
end

function _static_positive(values)
    all(x -> isfinite(x) && x > 0, values) ||
        throw(ArgumentError("expected finite positive values"))
end

function _static_branch!(b, a, z, G, name)
    iszero(G) || Amber.add!(b, Amber.conductance(a, z; value=G); name)
end

function _static_source(quantity, value, out, ground)
    quantity === :voltage && return Amber.voltage_source(out, ground; dc=value)
    quantity === :current && return Amber.current_source(ground, out; dc=value)
    throw(ArgumentError("quantity must be :voltage or :current"))
end

function _static_reference(kind, value, quantity)
    quantity in (:voltage, :current) || throw(ArgumentError("invalid source quantity"))
    return AnalogBlock(kind, (; value, quantity), () -> value; build=(b, inputs, outputs, gnd, name) -> begin
        _static_arity(inputs, outputs, 0, 1)
        Amber.add!(b, _static_source(quantity, value, only(outputs), gnd); name)
    end)
end
