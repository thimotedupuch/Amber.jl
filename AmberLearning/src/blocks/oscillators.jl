"""
    Oscillator(; frequency, amplitude)

Generate a self-sustained periodic signal with nominal frequency in hertz.
"""
function Oscillator end

"""
    CoupledOscillators(oscillators, couplings)

Interconnect oscillators with trainable coupling strengths.
"""
function CoupledOscillators end

"""
    PhaseDetector(; gain)

Convert relative phase between two periodic inputs into a measurable signal.
"""
function PhaseDetector end

"""
    SynchronizationLayer(oscillators; readout)

Measure collective phase locking across an oscillator network.
"""
function SynchronizationLayer end

"""
    Reservoir(network; readout)

Expose states of a driven dynamical network for a trainable readout.
"""
function Reservoir end

"""
    RCReservoir(network; readout)

Use distributed RC relaxation times as reservoir features.
"""
function RCReservoir end

"""
    RLCReservoir(network; readout)

Use damped resonant modes as reservoir features.
"""
function RLCReservoir end

"""
    NonlinearReservoir(network; activation, readout)

Mix reservoir states through nonlinear responses before measurement.
"""
function NonlinearReservoir end

"""
    OscillatorReservoir(oscillators; readout)

Extract reservoir features from coupled oscillator phases or amplitudes.
"""
function OscillatorReservoir end
