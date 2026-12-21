"""
    Buffer(; input_impedance, output_impedance)

Isolate successive stages with specified input and output impedances.
"""
function Buffer end

"""
    Amplifier(gain; bandwidth)

Scale a voltage over a specified bandwidth in hertz.
"""
function Amplifier end

"""
    Transimpedance(resistance)

Convert input current to output voltage with gain in ohms.
"""
function Transimpedance end

"""
    Transconductance(gm)

Convert a differential voltage into a branch current with gain in siemens.
"""
function Transconductance end

"""
    CurrentMirror(; ratio)

Copy a reference current into an output branch at the specified ratio.
"""
function CurrentMirror end

"""
    VoltageFollower(; rails)

Track input voltage at unity gain within the available output swing.
"""
function VoltageFollower end

"""
    LevelShifter(offset)

Translate the DC level of a voltage signal.
"""
function LevelShifter end

"""
    DifferentialEncoder(; common_mode)

Represent a single-ended voltage as a balanced pair around a common mode.
"""
function DifferentialEncoder end

"""
    DifferentialDecoder(; gain)

Recover a single-ended signal from the voltage difference of a pair.
"""
function DifferentialDecoder end

"""
    CurrentSum(channels)

Join current branches at a summing node with explicit current orientation.
"""
function CurrentSum end

"""
    VoltageSum(weights)

Combine voltages through a weighted summing stage.
"""
function VoltageSum end

"""
    Splitter(outputs; buffered)

Distribute one signal to multiple loads with optional isolation.
"""
function Splitter end

"""
    Clamp(low, high)

Limit excursions outside the specified voltage range.
"""
function Clamp end

"""
    BiasNetwork(branches)

Distribute operating-point voltages and currents across stages.
"""
function BiasNetwork end

"""
    PowerRail(voltage)

Provide a supply node relative to the circuit return.
"""
function PowerRail end

"""
    Reference(value; quantity)

Provide an electrical voltage or current reference independent of training targets.
"""
function Reference end
