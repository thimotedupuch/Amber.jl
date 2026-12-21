"""
    AutomaticGainControl(; target, attack, release)

Adjust gain from a measured envelope with separate attack and release times.
"""
function AutomaticGainControl end

"""
    DivisiveNormalization(channels; epsilon)

Divide each nonnegative activity by the group sum plus a stabilizing offset.
"""
function DivisiveNormalization end

"""
    SoftmaxCurrent(channels; total_current, thermal_voltage)

Distribute a fixed current among branches in proportion to exponential voltage
responses.
"""
function SoftmaxCurrent end

"""
    WinnerTakeAll(channels; bias_current)

Let competing branches inhibit weaker responses by sharing a current budget.
"""
function WinnerTakeAll end

"""
    LateralInhibition(couplings)

Suppress neighboring channels according to the inhibitory coupling matrix.
"""
function LateralInhibition end
