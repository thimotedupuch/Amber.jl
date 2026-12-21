"""
    IntegrateAndFire(C; threshold, reset)

Accumulate charge until a threshold crossing emits a pulse and resets the voltage.
"""
function IntegrateAndFire end

"""
    LeakyIntegrateAndFire(R, C; rest, threshold, reset)

Add resistive relaxation toward a resting voltage between firing events.
"""
function LeakyIntegrateAndFire end

"""
    AdaptiveLIF(neuron; adaptation)

Adapt the firing threshold or leak in response to recent spikes.
"""
function AdaptiveLIF end

"""
    ExcitatorySynapse(; conductance, reversal)

Drive the postsynaptic voltage toward an excitatory reversal potential during
activation.
"""
function ExcitatorySynapse end

"""
    InhibitorySynapse(; conductance, reversal)

Apply a conductance toward an inhibitory reversal potential during activation.
"""
function InhibitorySynapse end

"""
    SynapticFilter(; time_constant)

Turn incoming pulses into exponentially decaying synaptic currents.
"""
function SynapticFilter end

"""
    Refractory(duration)

Suppress firing for a specified interval in seconds after each spike.
"""
function Refractory end

"""
    SpikeEncoder(; encoding)

Encode continuous amplitudes as spike times or rates.
"""
function SpikeEncoder end

"""
    SpikeDecoder(; window, encoding)

Recover signal estimates from spike timing or counts over a measurement window.
"""
function SpikeDecoder end
