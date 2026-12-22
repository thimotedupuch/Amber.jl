"""
    ThermalNoise(; resistance, temperature, bandwidth)

Wire a resistor with a parallel capacitor and a buffered voltage output. The
filter's equivalent noise bandwidth is `bandwidth` in hertz. Pass
`block.params.temperature` to Amber's noise analysis to set the analysis
temperature in kelvin.
"""
function ThermalNoise(; resistance, temperature, bandwidth)
    resistance = _dynamic_positive(resistance, "resistance")
    temperature = _dynamic_positive(temperature, "temperature")
    bandwidth = _dynamic_positive(bandwidth, "bandwidth")
    function build(b, inputs, outputs, gnd, name)
        _dynamic_ports(inputs, outputs, 0, 1)
        node = Amber.node!(b, Symbol(name, :_noise))
        Amber.add!(b, Amber.resistor(node, gnd; value=resistance); name=Symbol(name, :_R))
        Amber.add!(b, Amber.capacitor(node, gnd; value=1/(4resistance*bandwidth)); name=Symbol(name, :_C))
        Amber.add!(b, Amber.voltage_controlled_voltage_source(node, gnd, only(outputs), gnd; gain=1);
            name=Symbol(name, :_buffer))
        return nothing
    end
    return AnalogBlock(:ThermalNoise, (; resistance, temperature, bandwidth, ninputs=0, noutputs=1); build)
end
