"""
    Conductance(G)

Connect two nodes with conductance G in siemens. Branch current is G times the voltage
drop.
"""
function Conductance end

"""
    DifferentialSynapse(plus, minus)

Encode a signed weight as the difference of two nonnegative conductances.
"""
function DifferentialSynapse end

"""
    Crossbar(weights; realization)

Map row voltages to column currents using the selected array realization.
"""
function Crossbar end

"""
    PassiveCrossbar(G)

Connect rows and columns through passive conductances, retaining load-dependent column
voltages.
"""
function PassiveCrossbar end

"""
    DifferentialCrossbar(plus, minus; resistance=1000, trainable=(:plus, :minus))

Subtract column currents of paired conductance arrays to represent signed weights.
"""
function DifferentialCrossbar end

"""
    TransconductanceArray(gm)

Drive each output with a weighted sum of input voltages using controlled current
sources.
"""
function TransconductanceArray end

"""
    SparseCrossbar(rows, columns, connections)

Populate only the specified row-to-column branches.
"""
function SparseCrossbar end

"""
    ProgrammableCrossbar(G; bounds, writer)

Associate array conductances with programming limits and a write model such as
AmberLearning.PulseWrite.
"""
function ProgrammableCrossbar end

"""
    ResistiveMixer(G)

Mix input voltages at a shared node through the specified branch conductances.
"""
function ResistiveMixer end

"""
    Bias(value; quantity)

Supply a trainable voltage or current offset at the operating point.
"""
function Bias end
