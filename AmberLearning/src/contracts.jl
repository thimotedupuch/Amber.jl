"""
    parameter_specs(block)

List programmable quantities separately from fixed design values. Conductance
bounds are open, in siemens. Device-specific tighter bounds belong to the
programmer. Array entries follow the electrical terminal ordering.
"""
parameter_specs(block) = (;)
_conductance_spec(value) = (; value, unit = :S, bounds = (0.0, Inf))
parameter_specs(block::ProgrammableSynapse) = (; value = _conductance_spec(block.value))
parameter_specs(block::CoincidenceNeuron) = (
    direct = _conductance_spec(block.direct_conductance),
    delayed = _conductance_spec(block.delayed_conductance),
)
parameter_specs(block::ReciprocalArray) = (; values = _conductance_spec(copy(block.values)))

"""
    check_drive(source, sink; swing, accepted, max_current, input)

Check a voltage source's declared swing against an input range (V), and
its available drive (A) against worst-case DC load current. The load
reference is ground. `input` selects a coincidence-neuron synapse. This
conservative static check does not bound switching or capacitive currents.
"""
function check_drive(source, sink; swing, accepted, max_current::Real, input::Symbol = :input)
    :output in ports(source).outputs || throw(ArgumentError("expected a voltage output"))
    input in ports(sink).inputs || throw(ArgumentError("unknown load input $input"))
    low, high = swing
    minimum_voltage, maximum_voltage = accepted
    all(isfinite, (low, high, minimum_voltage, maximum_voltage, max_current)) &&
        minimum_voltage <= low <= high <= maximum_voltage && max_current >= 0 ||
        throw(ArgumentError("invalid or incompatible voltage range or current rating"))
    required = max(abs(low), abs(high)) * _dc_load(sink, input)
    required <= max_current || throw(ArgumentError("load requires $required A, above the source rating"))
    return (; required, margin = max_current - required)
end

_dc_load(block::LoadedRC, input) = inv(2block.resistance + block.load)
_dc_load(::BufferedRC, input) = 0.0
_dc_load(block::CoincidenceNeuron, input) = parameter_specs(block)[input].value
_dc_load(block, input) = throw(ArgumentError("no DC load model for $(typeof(block)).$input"))
