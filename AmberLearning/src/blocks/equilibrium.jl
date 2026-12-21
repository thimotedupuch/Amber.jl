"""
    EquilibriumLayer(network; readout)

Measure a solution of the coupled DC equations. Dynamic stability requires a separate
check.
"""
function EquilibriumLayer end

"""
    HopfieldLayer(weights; activation)

Couple recurrent neurons with symmetric weights for associative retrieval.
"""
function HopfieldLayer end

"""
    EnergyBasedLayer(network; energy)

Associate a network with an energy whose stationary conditions describe its equilibrium.
"""
function EnergyBasedLayer end

"""
    AssociativeMemory(patterns; dynamics)

Encode patterns as attractors for retrieval from partial inputs.
"""
function AssociativeMemory end
