"""
    LogUniformTimeConstants(low, high)

Sample positive memory times uniformly in log space between bounds in seconds.
"""
function LogUniformTimeConstants end

"""
    BalancedConductances(; common_mode)

Initialize paired conductances around a shared baseline for balanced signed weights.
"""
function BalancedConductances end

"""
    ConstantTotalConductance(total; axis)

Set a fixed initial conductance sum along each selected array axis.
"""
function ConstantTotalConductance end

"""
    UnityGain(; load)

Initialize stages for unit gain under the specified load.
"""
function UnityGain end

"""
    CriticalDamping(; topology)

Choose component values for a critically damped second-order response.
"""
function CriticalDamping end

"""
    FrequencySpacing(low, high; spacing)

Distribute nominal resonance frequencies across a band in hertz.
"""
function FrequencySpacing end

"""
    OperatingPointInit(; targets)

Select bias parameters for desired DC device operating points.
"""
function OperatingPointInit end

"""
    StableRecurrentInit(; margin)

Initialize recurrent couplings for a target local stability margin.
"""
function StableRecurrentInit end
