"""
    PositiveValues(parameters)

Restrict selected physical parameters such as resistances and capacitances to positive
values.
"""
function PositiveValues end

"""
    ConductanceBounds(low, high)

Limit trainable conductances to a device range in siemens.
"""
function ConductanceBounds end

"""
    PreferredValues(series)

Restrict components to a series of available nominal values.
"""
function PreferredValues end

"""
    ProgrammingLevels(levels)

Limit programmable components to discrete device states.
"""
function ProgrammingLevels end

"""
    CurrentBudget(limit)

Bound total supply current in amperes.
"""
function CurrentBudget end

"""
    SupplyLimits(low, high)

Constrain operating voltages to available supply rails.
"""
function SupplyLimits end

"""
    SymmetricCouplings(parameters)

Tie reciprocal connections to identical parameter values.
"""
function SymmetricCouplings end

"""
    ProgrammingLimits(; step, rate)

Bound the magnitude and rate of device programming updates.
"""
function ProgrammingLimits end
