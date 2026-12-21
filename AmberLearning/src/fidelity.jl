"""
    realize(block, level; parameters)

Select a mathematical, behavioral, simplified electrical, detailed device or
fabrication-variation model.
"""
function realize end

"""
    map_parameters(source, destination, parameters)

Translate trained values between realizations while preserving physical units and
parameter ties.
"""
function map_parameters end

"""
    compare_realizations(models, stimuli; observables)

Measure discrepancies between realizations under common drives and readout conditions.
"""
function compare_realizations end
