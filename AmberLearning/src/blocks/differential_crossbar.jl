"""
    DifferentialCrossbar(plus, minus; resistance=1000)

Wire two opposing transconductors per cell and a grounded load resistor
per output. Matrices index outputs first. Loading changes the output gain.
"""
function DifferentialCrossbar(plus::AbstractMatrix, minus::AbstractMatrix; resistance=1000)
    size(plus)==size(minus) || throw(DimensionMismatch("unmatched conductance arrays"))
    isempty(plus) && throw(ArgumentError("empty crossbar"))
    _static_nonnegative(plus)
    _static_nonnegative(minus)
    _static_positive((resistance,))
    params = (; plus=float.(plus), minus=float.(minus), resistance=float(resistance),
              ninputs=size(plus,2), noutputs=size(plus,1))
    AnalogBlock(:DifferentialCrossbar,params;
        build=(b,ins,outs,g,name)->_wire_crossbar!(params,params.resistance,b,ins,outs,g,name))
end
