"""
    Port(name; channels, quantity, unit, representation, amplitude, common_mode, impedance, bandwidth, encoding, domain)

Describe a physical interface including channel count, signal range, loading and
temporal encoding.
"""
function Port end

"""
    ports(block)

Describe external terminals and signal conventions of a block.
"""
function ports end

"""
    check_connection(source, sink)

Report incompatible quantities, channel counts, ranges, common modes, bandwidths or
loading.
"""
function check_connection end

"""
    adapters(source, sink)

Suggest explicit conversion or isolation stages for incompatible ports.
"""
function adapters end
