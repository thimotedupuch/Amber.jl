"""
    ResistiveGrid(shape; conductance, capacitance)

Connect adjacent grid nodes with resistors and store local voltages on capacitors.
"""
function ResistiveGrid end

"""
    DiffusionLayer(graph; conductances, capacitances)

Diffuse node voltages through trainable edge conductances with local capacitive storage.
"""
function DiffusionLayer end

"""
    AnalogConv1D(kernel; stride, padding)

Repeat a local one-dimensional weight pattern across input positions with shared
training parameters.
"""
function AnalogConv1D end

"""
    AnalogConv2D(kernel; stride, padding)

Replicate a spatial kernel across a grid while tying the parameters of physical copies.
"""
function AnalogConv2D end

"""
    AnalogPooling(window; stride, mode)

Aggregate local signals by resistive averaging or competitive selection.
"""
function AnalogPooling end

"""
    DifferenceOfGaussians(fine, coarse)

Subtract two diffusion responses at different spatial scales to approximate a center-
surround filter.
"""
function DifferenceOfGaussians end

"""
    AnalogGraphLayer(graph; synapses, states)

Aggregate edge currents at graph vertices with local state elements.
"""
function AnalogGraphLayer end
