"""
    Port(name; channels=1, quantity=:voltage, unit, representation=:single,
         amplitude=Inf, common_mode=0, impedance=nothing, bandwidth=Inf,
         encoding=:amplitude, domain=:continuous)

Terminal specification. Amplitude is the peak excursion from common mode.
Impedance is the source or load impedance in ohms. An unspecified impedance
disables loading checks. Bandwidth is in hertz.
"""
struct Port
    name::Symbol
    channels::Int
    quantity::Symbol
    unit::Symbol
    representation::Symbol
    amplitude::Float64
    common_mode::Float64
    impedance::Union{Nothing,Float64}
    bandwidth::Float64
    encoding::Symbol
    domain::Symbol
end
function Port(name; channels=1, quantity=:voltage,
              unit=quantity === :voltage ? :V : quantity === :current ? :A : quantity,
              representation=:single, amplitude=Inf, common_mode=0, impedance=nothing,
              bandwidth=Inf, encoding=:amplitude, domain=:continuous)
    channels isa Integer && channels >= 0 || throw(ArgumentError("invalid channel count"))
    amplitude >= 0 && bandwidth >= 0 && isfinite(common_mode) &&
        (isnothing(impedance) || impedance >= 0) || throw(ArgumentError("invalid port limits"))
    Port(Symbol(name), channels, quantity, unit, representation, amplitude,
         common_mode, impedance, bandwidth, encoding, domain)
end

"""Return named input and output interface specifications of a block."""
ports(m::CircuitLayer) = (input=Port(:input; channels=length(m.inputs)),
                          output=Port(:output; channels=length(m.outputs)))
function ports(m::AnalogBlock)
    k, p = m.kind, m.params
    haskey(p, :interfaces) && return p.interfaces
    ni = k in (:PowerRail,:Bias,:Reference,:ThermalNoise,:Oscillator) ? 0 :
         k in (:AnalogMultiplier,:VoltageControlledConductance,:AnalogGate,:SampleAndHold,:PhaseDetector,:DifferentialDecoder) ? 2 : 1
    no = k === :DifferentialEncoder ? 2 : 1
    if k in (:PassiveCrossbar,:ProgrammableCrossbar)
        no, ni = size(p.G)
    elseif k === :TransconductanceArray
        no, ni = size(p.gm)
    elseif k === :ResistiveGrid
        ni, no = 0, prod(p.shape)
    elseif k === :DiffusionLayer
        ni, no = 0, length(p.capacitances)
    elseif k === :SparseCrossbar
        ni, no = p.rows, p.columns
    elseif k === :ResistiveMixer
        ni = length(p.G)
    elseif k === :VoltageSum
        ni = length(p.weights)
    elseif k === :CurrentSum
        ni = p.channels
    elseif k === :Splitter
        no = p.outputs
    elseif k === :BiasNetwork
        ni, no = 0, length(p.branches)
    elseif k === :LateralInhibition
        no, ni = size(p.couplings)
    elseif haskey(p,:channels)
        ni = no = p.channels
    end
    ni = get(p,:ninputs,get(p,:nin,ni))
    no = get(p,:noutputs,get(p,:nout,no))
    iq = k in (:Transimpedance,:CurrentMirror,:CurrentSum,:Integrator,:LeakyIntegrator,:IntegrateAndFire,:LeakyIntegrateAndFire,:AdaptiveLIF) ? :current : :voltage
    oq = k in (:Conductance,:DifferentialSynapse,:Transconductance,:CurrentMirror,:CurrentSum,
               :DifferentialPair,:PassiveCrossbar,:SparseCrossbar,:ProgrammableCrossbar,:TransconductanceArray,:WinnerTakeAll,:SoftmaxCurrent) ? :current : :voltage
    (input=Port(:input; channels=ni, quantity=iq, impedance=get(p,:input_impedance,nothing)),
     output=Port(:output; channels=no, quantity=get(p,:quantity,oq),
                 impedance=get(p,:output_impedance,nothing), bandwidth=get(p,:bandwidth,Inf)))
end

"""
    check_connection(source, sink; load_ratio=10)

Return violated port properties. Voltage loads should have high impedance
relative to the source, current loads low impedance.
"""
function check_connection(a::Port, b::Port; load_ratio=10)
    load_ratio >= 1 || throw(ArgumentError("invalid load ratio"))
    issues = Symbol[]
    for key in (:channels,:quantity,:unit,:representation,:encoding,:domain)
        getfield(a,key) == getfield(b,key) || push!(issues,key)
    end
    abs(a.common_mode-b.common_mode) + a.amplitude > b.amplitude && push!(issues,:amplitude)
    a.common_mode == b.common_mode || push!(issues,:common_mode)
    a.bandwidth > b.bandwidth && push!(issues,:bandwidth)
    if a.impedance !== nothing && b.impedance !== nothing
        low, high = a.quantity === :current ? (b.impedance,a.impedance) : (a.impedance,b.impedance)
        low * load_ratio > high && push!(issues,:loading)
    end
    issues
end
check_connection(a,b; kwargs...) = check_connection(ports(a).output,ports(b).input; kwargs...)

"""Suggest adapter constructors for mismatched terminals. No components are inserted."""
function adapters(a::Port,b::Port)
    issues = check_connection(a,b)
    result = Function[]
    if :quantity in issues
        b.quantity === :current && push!(result,Transconductance)
        b.quantity === :voltage && push!(result,Transimpedance)
    end
    :representation in issues && push!(result,b.representation === :single ? DifferentialDecoder : DifferentialEncoder)
    :loading in issues && push!(result,Buffer)
    :amplitude in issues && push!(result,Amplifier)
    :common_mode in issues && push!(result,LevelShifter)
    :bandwidth in issues && push!(result,RCBank)
    result
end
adapters(a,b) = adapters(ports(a).output,ports(b).input)
