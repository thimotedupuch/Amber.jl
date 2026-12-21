"""
    Sequential(stages...; mode)

Connect successive stages electrically or pass measured outputs between independent
simulations.
"""
function Sequential end

"""
    Parallel(branches...; mode)

Drive multiple branches from a common input, preserving shared loading in electrical
mode.
"""
function Parallel end

"""
    Feedback(forward, return_path; polarity)

Close a positive or negative feedback loop through the return path.
"""
function Feedback end

"""
    Residual(branch; summation)

Combine a branch response with its bypass using a physical summing stage.
"""
function Residual end

"""
    ArrayBlock(block, shape; shared)

Replicate a subcircuit over an array with optional parameter sharing.
"""
function ArrayBlock end

"""
    Network(blocks, connections; ports)

Describe arbitrary interconnections and expose selected external terminals.
"""
function Network end

"""
    compose_electrical(network)

Assemble a single Amber design with shared electrical nodes for simulation as one
AmberLayer.
"""
function compose_electrical end

"""
    compose_functional(network)

Compose independently simulated stages through explicit measurements and input drives.
"""
function compose_functional end
