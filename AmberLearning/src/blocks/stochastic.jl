"""
    ThermalNoise(; resistance, temperature, bandwidth)

Sample zero-mean open-circuit Johnson voltage noise with standard deviation
`sqrt(4*kB*temperature*resistance*bandwidth)`. Call `block(rng, dims...)`
with an explicit random number generator, or `block(dims...)` for the
default generator. Samples are independent draws, with no time correlation.
"""
function ThermalNoise(; resistance, temperature, bandwidth)
    resistance = _dynamic_positive(resistance, "resistance")
    isfinite(temperature) && temperature >= 0 || throw(ArgumentError("invalid temperature"))
    isfinite(bandwidth) && bandwidth >= 0 || throw(ArgumentError("invalid bandwidth"))
    rms = sqrt(4 * 1.380649e-23 * temperature * resistance * bandwidth)
    evaluate(rng::Random.AbstractRNG, dims::Integer...) = rms .* Random.randn(rng, dims...)
    evaluate(dims::Integer...) = evaluate(Random.default_rng(), dims...)
    return AnalogBlock(:ThermalNoise, (; resistance, temperature, bandwidth, rms, ninputs=0, noutputs=1), evaluate)
end
