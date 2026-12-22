"""
    Conductance(G)

Connect two nodes with conductance G in siemens. Branch current is G times the voltage
drop from the positive to the negative terminal.
"""
function Conductance(G)
    _static_nonnegative((G,))
    return AnalogBlock(:Conductance, (; G);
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
    return _static_differential_array(:DifferentialSynapse, fill(plus, 1, 1),
                                     fill(minus, 1, 1), (; plus, minus))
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
        return _static_differential_array(:TransconductanceArray, plus, minus, (; gm, plus, minus))
    end
    throw(ArgumentError("unknown crossbar realization"))
end

"""
    PassiveCrossbar(G)

Connect rows and columns through passive conductances, retaining load-dependent column
voltages. Matrices use output rows and input columns.
"""
function PassiveCrossbar(G::AbstractMatrix)
    G = copy(G)
    _static_nonnegative(G)
    return AnalogBlock(:PassiveCrossbar, (; G); build=(b, inputs, outputs, gnd, name) -> begin
        _static_arity(inputs, outputs, size(G, 2), size(G, 1))
        for i in axes(G, 1), j in axes(G, 2)
            _static_branch!(b, inputs[j], outputs[i], G[i,j], Symbol(name, :_, i, :_, j))
        end
    end)
end

function _static_array(kind, G, params)
    return AnalogBlock(kind, params; build=(b, inputs, outputs, gnd, name) -> begin
        _static_arity(inputs, outputs, size(G, 2), size(G, 1))
        for i in axes(G, 1), j in axes(G, 2)
            iszero(G[i,j]) && continue
            Amber.add!(b, Amber.transconductance(inputs[j], gnd, gnd, outputs[i]; gm=G[i,j]);
                name=Symbol(name, :_, i, :_, j))
        end
    end)
end

function _static_differential_array(kind, plus, minus, params)
    positive = TransconductanceArray(plus)
    negative = TransconductanceArray(-minus)
    return AnalogBlock(kind, params; build=(b, inputs, outputs, gnd, name) -> begin
        positive.build(b, inputs, outputs, gnd, Symbol(name, :_plus))
        negative.build(b, inputs, outputs, gnd, Symbol(name, :_minus))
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
`(row, column, conductance)`.
"""
function SparseCrossbar(rows::Integer, columns::Integer, connections)
    _static_positive((rows, columns))
    entries = collect(connections)
    for (row, column, G) in entries
        1 <= row <= rows && 1 <= column <= columns ||
            throw(ArgumentError("crossbar connection outside terminal range"))
        _static_nonnegative((G,))
    end
    return AnalogBlock(:SparseCrossbar, (; rows, columns, connections=entries); build=(b, inputs, outputs, gnd, name) -> begin
            _static_arity(inputs, outputs, rows, columns)
            for (i, (r, c, G)) in enumerate(entries)
                _static_branch!(b, inputs[r], outputs[c], G, Symbol(name, :_, i))
            end
        end)
end

"""
    ProgrammableCrossbar(G; bounds, writer, requested=nothing)

Associate array conductances with programming limits and a write model such as
AmberLearning.PulseWrite. Supply `requested` to apply the writer before building the
circuit. The writer takes named tuples with a single matrix field `G` and returns
a named tuple with the programmed matrix.
"""
function ProgrammableCrossbar(G::AbstractMatrix; bounds, writer, requested=nothing)
    G = copy(G)
    low, high = bounds
    _static_nonnegative((low, high))
    low <= high && all(g -> low <= g <= high, G) ||
        throw(ArgumentError("conductances outside programming bounds"))
    if !isnothing(requested)
        size(requested) == size(G) || throw(DimensionMismatch("programming request shape differs"))
        goal = clamp.(requested, low, high)
        programmed = writer((; G=copy(G)), (; G=goal)).G
        size(programmed) == size(G) || throw(DimensionMismatch("programmed matrix shape differs"))
        G = clamp.(programmed, low, high)
    end
    return AnalogBlock(:ProgrammableCrossbar, (; G, bounds, writer); build=PassiveCrossbar(G).build)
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
    return AnalogBlock(:ResistiveMixer, (; G);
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
    return AnalogBlock(kind, (; value, quantity); build=(b, inputs, outputs, gnd, name) -> begin
        _static_arity(inputs, outputs, 0, 1)
        Amber.add!(b, _static_source(quantity, value, only(outputs), gnd); name)
    end)
end
