"""
    EnergyPenalty(; supplies, interval)

Penalize energy drawn from modeled supplies by integrating input power over time.
"""
function EnergyPenalty end

"""
    SettlingTimePenalty(; tolerance, target)

Penalize time until the response enters and remains within a target tolerance band.
"""
function SettlingTimePenalty end

"""
    AreaPenalty(cost_model)

Estimate physical area from device sizes and replicated component counts.
"""
function AreaPenalty end

"""
    SensitivityPenalty(variations; observables)

Penalize changes in selected measurements under component perturbations.
"""
function SensitivityPenalty end
