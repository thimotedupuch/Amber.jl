"""
    DifferentialPair(; bias_current, thermal_voltage)

Steer bias current between matched branches. The ideal bipolar differential output
follows tanh of the differential voltage divided by twice the thermal voltage.
"""
function DifferentialPair end

"""
    Rectifier(; threshold)

Pass the positive excursion above a device threshold.
"""
function Rectifier end

"""
    SaturatingAmplifier(; gain, rails)

Amplify a voltage with output swing bounded by the supply rails.
"""
function SaturatingAmplifier end

"""
    SoftRectifier(; scale)

Combine exponential and logarithmic stages for a smooth positive-part response.
"""
function SoftRectifier end

"""
    Threshold(level)

Compare the input voltage with a switching level.
"""
function Threshold end

"""
    SchmittTrigger(low, high; initial)

Switch at separate rising and falling thresholds and retain the previous state between
them.
"""
function SchmittTrigger end

"""
    DeadZone(low, high)

Suppress inputs inside the interval and pass excursions beyond its edges.
"""
function DeadZone end

"""
    FullWaveRectifier(; gain)

Convert both input polarities to a positive magnitude.
"""
function FullWaveRectifier end
