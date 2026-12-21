abstract type AbstractWaveform end

_validate_model_parameters(model) = model

"""
    model_parameters(model)

Return the parameters exposed by a supported device model, as a named tuple for
built-in models. This reveals default values as well as explicit overrides.
Values use the model's documented SI units; they are not a measured operating
point. Unsupported model types throw `ArgumentError`.

```julia
model = JunctionDiode(ideality=1.7)
parameters = model_parameters(model)
@assert parameters.ideality == 1.7
```

Use [`with_model_parameter`](@ref) to make a modified model rather than mutating
these parameters. Custom models can implement this interface to participate in
compiled parameter updates.
"""
model_parameters(model) = throw(ArgumentError("model $(typeof(model)) does not implement model_parameters"))

"""
    with_model_parameter(model, name::Symbol, value)

Return a validated model copy with one parameter replaced. The input model is
unchanged. `name` must identify a parameter exposed by `model_parameters(model)`;
unknown names or invalid values are rejected. Values use the selected
parameter's units. Updating a standalone model does not modify a circuit that
already uses the original model.

```julia
original = JunctionDiode(ideality=1.2)
updated = with_model_parameter(original, :ideality, 1.7)
@assert original.ideality == 1.2 && updated.ideality == 1.7
```

Rebuild a circuit with the new model, or use [`with_parameters`](@ref) for a
supported numerical update on a compiled circuit.

User-defined model types can participate in compiled parameter updates by
implementing `model_parameters(model)` and `with_model_parameter(model, name, value)`.
"""
with_model_parameter(model, name::Symbol, value) = throw(
    ArgumentError(
        "model $(typeof(model)) does not implement with_model_parameter"
    )
)

function _waveform_levels(low, high)
    units = low isa Unitful.AbstractQuantity ? Unitful.unit(Unitful.upreferred(low)) : high isa Unitful.AbstractQuantity ? Unitful.unit(Unitful.upreferred(high)) : nothing
    units === nothing && return low, high
    convert_level(value) = value isa Unitful.AbstractQuantity ? Unitful.uconvert(units, value) : value * units
    return convert_level(low), convert_level(high)
end

struct Step{L,H} <: AbstractWaveform
    low::L
    high::H
    at::Float64
    rise::Float64
end
Step(; low=0.0, high=1.0, at=0.0, rise=0.0) = Step(_waveform_levels(low, high)..., Float64(_si_value(at, Unitful.s)), Float64(_si_value(rise, Unitful.s)))
struct Sine{A,O} <: AbstractWaveform
    amplitude::A
    frequency::Float64
    phase::Float64
    offset::O
end
function Sine(; amplitude=1.0, frequency=1.0, phase=0.0, offset=0.0)
    amplitude, offset = _waveform_levels(amplitude, offset)
    return Sine(amplitude, Float64(_si_value(frequency, Unitful.Hz)),
        Float64(_si_value(phase, Unitful.rad)), offset)
end
struct Pulse{L,H} <: AbstractWaveform
    low::L
    high::H
    frequency::Float64
    duty_cycle::Float64
    rise::Float64
    fall::Float64
    delay::Float64
end
Pulse(; low=0.0, high=1.0, frequency=1.0, duty_cycle=0.5, rise=0.0, fall=0.0, delay=0.0) = Pulse(_waveform_levels(low, high)..., Float64(_si_value(frequency, Unitful.Hz)), Float64(_si_value(duty_cycle, Unitful.NoUnits)), Float64(_si_value(rise, Unitful.s)), Float64(_si_value(fall, Unitful.s)), Float64(_si_value(delay, Unitful.s)))

"""
    PWL(times, levels)
    PWL(points)

Interpolate linearly between time-level pairs. Times are strictly increasing
and use seconds or Unitful time quantities. Outside the given times, hold the
nearest endpoint level. A voltage or current source normalizes levels to SI.
"""
struct PWL{T,L} <: AbstractWaveform
    times::T
    levels::L
    function PWL(times, levels)
        ts = Tuple(Float64(_si_value(t, Unitful.s)) for t in times)
        ys = Tuple(levels)
        !isempty(ts) && length(ts) == length(ys) ||
            throw(ArgumentError("PWL requires equally sized nonempty times and levels"))
        units = findfirst(y -> y isa Unitful.AbstractQuantity, ys)
        if units !== nothing
            unit = Unitful.unit(Unitful.upreferred(ys[units]))
            ys = map(y -> _si_value(y, unit) * unit, ys)
        end
        all(isfinite, ts) && all(isfinite, ys) && all(i -> ts[i-1] < ts[i], 2:length(ts)) ||
            throw(ArgumentError("PWL requires finite levels and finite, strictly increasing times"))
        return new{typeof(ts),typeof(ys)}(ts, ys)
    end
end
PWL(; times, levels) = PWL(times, levels)
PWL(points) = PWL(first.(points), last.(points))

function (w::PWL)(time)
    t = _si_value(time, Unitful.s)
    i = _pwl_segment(w, t)
    i == 0 && return first(w.levels)
    i == length(w.times) && return last(w.levels)
    return w.levels[i] + (t - w.times[i]) * _pwl_slope(w, i)
end

function _pwl_segment(w, time)
    lo, hi = 0, length(w.times) + 1
    while lo + 1 < hi
        mid = (lo + hi) ÷ 2
        if w.times[mid] <= time
            lo = mid
        else
            hi = mid
        end
    end
    return lo
end
_pwl_slope(w, i) = (w.levels[i+1] - w.levels[i]) / (w.times[i+1] - w.times[i])

function _component_parameter(kind, name, w::PWL)
    name === :waveform || return w
    units = kind === :voltage_source ? Unitful.V : Unitful.A
    return PWL(w.times, map(y -> _si_value(y, units), w.levels))
end

"""
    Exponential(; low=0.0, high=1.0, rise_delay=0.0, rise_tau=1.0,
                fall_delay=Inf, fall_tau=1.0)

Start at `low`, then add an exponential rise of amplitude `high - low`
at `rise_delay`. Subtract a second exponential of the same amplitude
at `fall_delay`. Delays and time constants are in seconds. Use an infinite
fall delay for a rise only.
"""
struct Exponential{L,H} <: AbstractWaveform
    low::L
    high::H
    rise_delay::Float64
    rise_tau::Float64
    fall_delay::Float64
    fall_tau::Float64
    function Exponential(; low=0.0, high=1.0, rise_delay=0.0, rise_tau=1.0, fall_delay=Inf, fall_tau=1.0)
        low, high = _waveform_levels(low, high)
        rd, rt, fd, ft = map(x -> Float64(_si_value(x, Unitful.s)), (rise_delay, rise_tau, fall_delay, fall_tau))
        all(isfinite, (low, high, rd, rt, ft)) && 0 <= rd <= fd && rt > 0 && ft > 0 ||
            throw(ArgumentError("exponential requires finite levels, ordered nonnegative delays and positive finite time constants"))
        return new{typeof(low),typeof(high)}(low, high, rd, rt, fd, ft)
    end
end

function (w::Exponential)(time)
    t = _si_value(time, Unitful.s)
    t <= w.rise_delay && return w.low
    rise = -expm1(-(t - w.rise_delay) / w.rise_tau)
    fraction = t <= w.fall_delay ? rise :
        exp(-(t - w.fall_delay) / w.fall_tau) - exp(-(t - w.rise_delay) / w.rise_tau)
    return w.low + (w.high - w.low) * fraction
end

function _component_parameter(kind, name, waveform::AbstractWaveform)
    name === :waveform || return waveform
    units = kind === :voltage_source ? Unitful.V : Unitful.A
    values = (; (field => _si_value(getfield(waveform, field), field in (:low, :high, :amplitude, :offset) ? units : Unitful.NoUnits) for field in fieldnames(typeof(waveform)))...)
    return Base.typename(typeof(waveform)).wrapper(; values...)
end

(w::Step)(t) = _si_value(t, Unitful.s) < w.at ? w.low : w.rise <= 0 ? w.high : w.low + (w.high - w.low) * clamp((_si_value(t, Unitful.s) - w.at) / w.rise, 0, 1)
(w::Sine)(t) = (w.amplitude isa Unitful.AbstractQuantity && !(w.offset isa Unitful.AbstractQuantity) ? w.offset * Unitful.unit(w.amplitude) : w.offset) + w.amplitude * sin(2π * w.frequency * _si_value(t, Unitful.s) + w.phase)
function (w::Pulse)(t)
    t = _si_value(t, Unitful.s)
    t < w.delay&&return w.low
    τ = mod(t - w.delay, 1 / w.frequency); on = w.duty_cycle / w.frequency
    τ < w.rise&&w.rise > 0&&return w.low + (w.high - w.low) * τ / w.rise
    τ < on&&return w.high
    τ < on + w.fall&&w.fall > 0&&return w.high + (w.low - w.high) * (τ - on) / w.fall
    return w.low
end

function _validate_waveform(w::Pulse)
    all(name -> isfinite(getfield(w, name)), fieldnames(typeof(w)))||throw(AnalysisValidationError("pulse parameters must be finite"))
    isfinite(w.frequency)&&w.frequency > 0||throw(AnalysisValidationError("pulse frequency must be finite and positive"))
    0 <= w.duty_cycle <= 1||throw(AnalysisValidationError("pulse duty cycle must lie in [0, 1]"))
    w.rise >= 0&&w.fall >= 0||throw(AnalysisValidationError("pulse rise and fall times must be non-negative"))
    w.rise <= w.duty_cycle / w.frequency||throw(AnalysisValidationError("pulse rise time exceeds its on interval"))
    w.duty_cycle + w.fall * w.frequency <= 1||throw(AnalysisValidationError("pulse fall time exceeds its off interval"))
    return w
end
function _validate_waveform(w::Step)
    all(name -> isfinite(getfield(w, name)), fieldnames(typeof(w)))||throw(AnalysisValidationError("step parameters must be finite"))
    isfinite(w.at)&&isfinite(w.rise)&&w.rise >= 0||throw(AnalysisValidationError("step time and rise time must be finite, with non-negative rise"))
    return w
end
function _validate_waveform(w::Sine)
    all(name -> isfinite(getfield(w, name)), fieldnames(typeof(w)))||throw(AnalysisValidationError("sine parameters must be finite"))
    isfinite(w.frequency)&&w.frequency >= 0||throw(AnalysisValidationError("sine frequency must be finite and non-negative"))
    return w
end

"""Base type for Amber's parameterized built-in device models."""
abstract type AbstractDeviceModel end
"""Resistor technology with explicit power-law excess-noise parameters."""
abstract type AbstractResistorMaterial <: AbstractDeviceModel end
"""Lumped passive-package parasitics; values must be supplied for the actual part."""
abstract type AbstractPassivePackage <: AbstractDeviceModel end
"""Capacitor dielectric represented by loss at a specified reference frequency."""
abstract type AbstractCapacitorDielectric <: AbstractDeviceModel end

const _RESISTOR_MATERIAL_NAMES = (
    :ThinFilm, :ThickFilm, :MetalFilm, :CarbonFilm,
    :CarbonComposition, :MetalFoil, :Wirewound,
)
const _PASSIVE_PACKAGE_NAMES = (
    :SMD0201, :SMD0402, :SMD0603, :SMD0805, :SMD1206,
    :SMD1210, :SMD2010, :SMD2512, :Axial, :Radial, :PassivePackage,
)
const _CAPACITOR_DIELECTRIC_NAMES = (
    :C0G, :X7R, :X5R, :Polypropylene, :Polyester,
    :PPS, :Mica, :AluminumElectrolytic, :Tantalum,
)

for (T, defaults) in (
        (
            (
                name, :(;
                    tc1 = 0.0, temperature_coefficient = 0.0, voltage_coefficient = 0.0,
                    excess_noise_coefficient = 0.0, excess_current_exponent = 2.0,
                    excess_frequency_exponent = 1.0, excess_reference_frequency = 1.0,
                ),
            )
                for name in _RESISTOR_MATERIAL_NAMES
        )...,
        (
            (name, :(; series_inductance = 0.0, parallel_capacitance = 0.0, esr = 0.0, esl = 0.0))
                for name in _PASSIVE_PACKAGE_NAMES
        )...,
        (
            (name, :(; loss_tangent = 0.0, reference_frequency = 0.0))
                for name in _CAPACITOR_DIELECTRIC_NAMES
        )...,
        (:DebyeBranches, :(; time_constants = Float64[], fractions = Float64[])),
        (
            :JunctionDiode, :(;
                saturation_current = 1.0e-12, ideality = 1.2, series_resistance = 0.0,
                junction_capacitance = 0.0, junction_potential = 0.7, grading_coefficient = 0.5, transit_time = 0.0,
                breakdown_voltage = Inf, breakdown_current = 1.0e-3, flicker_coefficient = 0.0,
                flicker_current_exponent = 1.0, flicker_frequency_exponent = 1.0,
                flicker_reference_frequency = 1.0,
            ),
        ),
        (
            :GummelPoonBJT, :(;
                saturation_current = 1.0e-14, forward_beta = 100.0, reverse_beta = 1.0,
                early_voltage = 100.0, base_resistance = 0.0, cbe_zero_bias = 0.0, cbc_zero_bias = 0.0,
                transit_time = 0.0, flicker_coefficient = 0.0, flicker_current_exponent = 1.0,
                flicker_frequency_exponent = 1.0, flicker_reference_frequency = 1.0,
            ),
        ),
        (
            :Level1MOSFET, :(;
                threshold_voltage = 0.7, transconductance = 1.0e-3,
                channel_length_modulation = 0.0, body_effect = 0.0, surface_potential = 0.6,
                gate_source_capacitance = 0.0, gate_drain_capacitance = 0.0, gate_bulk_capacitance = 0.0,
                channel_thermal_coefficient = 2 / 3, flicker_coefficient = 0.0,
                flicker_current_exponent = 2.0, flicker_frequency_exponent = 1.0,
                flicker_reference_frequency = 1.0, induced_gate_noise_coefficient = 0.0,
                gate_channel_correlation = 0.0 + 0.0im,
            ),
        ),
        (
            :ChargeBasedMOSFET, :(;
                threshold_voltage = 0.7, slope_factor = 1.3, channel_length_modulation = 0.0,
                mobility_degradation = 0.0, dibl = 0.0, saturation_velocity = 0.0,
                mobility = 0.04, oxide_capacitance = 5.0e-3, width = 1.0e-6, length = 1.0e-6,
                multiplicity = 1.0, reference_temperature = 300.0, threshold_temperature_coefficient = -1.0e-3,
                mobility_temperature_exponent = -1.5, gate_source_overlap = 0.0, gate_drain_overlap = 0.0,
                gate_bulk_capacitance = 0.0, drain_area = 0.0, source_area = 0.0,
                drain_perimeter = 0.0, source_perimeter = 0.0, junction_capacitance_density = 1.0e-3,
                junction_sidewall_capacitance = 1.0e-10, junction_saturation_current_density = 1.0e-6,
                junction_potential = 0.7, junction_grading = 0.5,
                channel_thermal_coefficient = 1.0, flicker_coefficient = 0.0,
                flicker_current_exponent = 2.0, flicker_frequency_exponent = 1.0,
                flicker_reference_frequency = 1.0, induced_gate_noise_coefficient = 0.0,
                gate_channel_correlation = 0.0 + 0.0im,
            ),
        ),
        (
            :BehavioralOpAmp, :(;
                dc_gain = 1.0e5, gain_bandwidth = 1.0e6, slew_rate = Inf,
                output_resistance = 10.0, output_current_limit = Inf, input_offset = 0.0,
                input_voltage_noise_density = 0.0, input_voltage_flicker_corner = 0.0,
                input_voltage_flicker_exponent = 1.0, positive_input_current_noise_density = 0.0,
                negative_input_current_noise_density = 0.0, input_current_flicker_corner = 0.0,
                input_current_flicker_exponent = 1.0, voltage_current_noise_correlation = 0.0 + 0.0im,
                saturation_recovery = 0.0, input_bias_current = 0.0, input_capacitance = 0.0,
            ),
        ),
        (:VoltageControlledSwitch, :(; threshold = 0.5, ron = 1.0, roff = 1.0e12, charge_injection = 0.0, clock_feedthrough = 0.0)),
        (:EventSwitch, :(; threshold = 0.5, ron = 1.0, roff = 1.0e12, charge_injection = 0.0, clock_feedthrough = 0.0)),
        (:SmoothSwitch, :(; threshold = 0.5, transition = 0.05, ron = 1.0, roff = 1.0e12, charge_injection = 0.0, clock_feedthrough = 0.0)),
    )
    parent = T in _RESISTOR_MATERIAL_NAMES ? AbstractResistorMaterial :
        T in _PASSIVE_PACKAGE_NAMES ? AbstractPassivePackage :
        T in _CAPACITOR_DIELECTRIC_NAMES ? AbstractCapacitorDielectric : AbstractDeviceModel
    @eval begin
        struct $T{D <: NamedTuple} <: $parent
            data::D
        end
        function $T(; kw...)
            defaults = (; $defaults...)
            unknown = setdiff(keys(kw), keys(defaults))
            isempty(unknown)||throw(
                ArgumentError(
                    $(String(T)) * " received unsupported parameter(s): " *
                        join(string.(unknown), ", ")
                )
            )
            return _validate_model_parameters($T(_model_parameters((; defaults..., kw...))))
        end
        Base.@constprop :aggressive Base.getproperty(x::$T, s::Symbol) =
            s === :data ? getfield(x, :data) : getproperty(getfield(x, :data), s)
        model_parameters(x::$T) = x.data
        function with_model_parameter(x::$T, name::Symbol, value)
            hasproperty(x.data, name)||throw(ArgumentError("model $(nameof($T)) has no parameter $(name)"))
            return _validate_model_parameters($T(_model_parameters(merge(x.data, NamedTuple{(name,)}((value,))))))
        end
    end
end

struct IdealResistor
    value::Float64
    IdealResistor(value) = new(_si_value(value, Unitful.Ω))
end
struct IdealCapacitor
    value::Float64
    IdealCapacitor(value) = new(_si_value(value, Unitful.F))
end

# Keep neutral values readable in existing snapshots, but never accept a
# requested physical effect that the assembly kernels do not implement.
function _unsupported_model_effects(model, neutral)
    for (name, value) in pairs(neutral)
        getproperty(model, name) == value||throw(
            ArgumentError(
                "$(nameof(typeof(model))).$(name) is not implemented; only $(value) is supported"
            )
        )
    end
    return model
end
function _finite_nonnegative_parameter(name, value)
    value isa Real && isfinite(value) && value >= 0 ||
        throw(ArgumentError("$(name) must be finite and non-negative"))
    return value
end
function _validate_model_parameters(model::AbstractResistorMaterial)
    _unsupported_model_effects(model, (; tc1 = 0.0, temperature_coefficient = 0.0, voltage_coefficient = 0.0))
    for name in (:excess_noise_coefficient, :excess_current_exponent, :excess_frequency_exponent)
        _finite_nonnegative_parameter(name, getproperty(model, name))
    end
    _finite_nonnegative_parameter(:excess_reference_frequency, model.excess_reference_frequency) > 0 ||
        throw(ArgumentError("excess_reference_frequency must be positive"))
    return model
end
function _validate_model_parameters(model::AbstractPassivePackage)
    for (name, value) in pairs(model.data)
        _finite_nonnegative_parameter(name, value)
    end
    return model
end
function _validate_model_parameters(model::AbstractCapacitorDielectric)
    _finite_nonnegative_parameter(:loss_tangent, model.loss_tangent)
    frequency = get(model.data, :reference_frequency, 0.0) # Legacy lossless C0G snapshots.
    _finite_nonnegative_parameter(:reference_frequency, frequency)
    model.loss_tangent > 0 && frequency == 0 && throw(
        ArgumentError(
            "nonzero loss_tangent requires an explicit positive reference_frequency"
        )
    )
    return model
end
function _validate_model_parameters(model::DebyeBranches)
    length(model.time_constants) == length(model.fractions) ||
        throw(ArgumentError("Debye time constants and fractions must have equal lengths"))
    for tau in model.time_constants
        _finite_nonnegative_parameter(:time_constant, tau) > 0 ||
            throw(ArgumentError("Debye time constants must be positive"))
    end
    for fraction in model.fractions
        _finite_nonnegative_parameter(:fraction, fraction)
    end
    return model
end
function _validate_model_parameters(model::JunctionDiode)
    _finite_nonnegative_parameter(:series_resistance, model.series_resistance)
    return model
end
function _validate_model_parameters(model::GummelPoonBJT)
    _finite_nonnegative_parameter(:base_resistance, model.base_resistance)
    return _unsupported_model_effects(model, (; transit_time = 0.0))
end
function _validate_model_parameters(model::BehavioralOpAmp)
    _finite_nonnegative_parameter(:input_capacitance, model.input_capacitance)
    isfinite(model.input_bias_current)||throw(ArgumentError("input_bias_current must be finite"))
    for name in (:slew_rate, :output_current_limit)
        value = getproperty(model, name)
        value > 0 && !isnan(value)||throw(ArgumentError("$name must be positive"))
    end
    isfinite(model.output_resistance) && model.output_resistance >= 0 || throw(ArgumentError("output_resistance must be finite and nonnegative"))
    isfinite(model.output_current_limit) && model.output_resistance == 0 && throw(ArgumentError("finite output_current_limit requires positive output_resistance"))
    return _unsupported_model_effects(model, (; saturation_recovery = 0.0))
end
function _validate_model_parameters(model::Union{VoltageControlledSwitch, EventSwitch, SmoothSwitch})
    _finite_nonnegative_parameter(:clock_feedthrough, model.clock_feedthrough)
    isfinite(model.charge_injection)||throw(ArgumentError("charge_injection must be finite"))
    return model
end

function _validate_model_parameters(model::ChargeBasedMOSFET)
    for (name, value) in pairs(model.data)
        value isa Number && isfinite(value) || throw(ArgumentError("$(name) must be finite"))
    end
    for name in (
            :mobility, :oxide_capacitance, :width, :length, :multiplicity,
            :reference_temperature, :junction_potential, :flicker_reference_frequency,
        )
        getproperty(model, name) > 0 || throw(ArgumentError("$(name) must be positive"))
    end
    model.slope_factor >= 1 || throw(ArgumentError("slope_factor must be at least one"))
    0 <= model.junction_grading < 1 || throw(ArgumentError("junction_grading must lie in [0, 1)"))
    for name in (
            :mobility_degradation, :dibl, :saturation_velocity,
            :channel_length_modulation, :gate_source_overlap, :gate_drain_overlap, :gate_bulk_capacitance,
            :drain_area, :source_area, :drain_perimeter, :source_perimeter,
            :junction_capacitance_density, :junction_sidewall_capacitance,
            :junction_saturation_current_density, :channel_thermal_coefficient,
            :flicker_coefficient, :induced_gate_noise_coefficient,
        )
        getproperty(model, name) >= 0 || throw(ArgumentError("$(name) must be non-negative"))
    end
    abs(model.gate_channel_correlation) <= 1 || throw(ArgumentError("gate_channel_correlation magnitude must not exceed one"))
    return model
end

const _PASSIVE_MODELS = Tuple(
    getfield(@__MODULE__, name) for name in
        (_RESISTOR_MATERIAL_NAMES..., _PASSIVE_PACKAGE_NAMES..., _CAPACITOR_DIELECTRIC_NAMES...)
)

"""Adapt a user waveform's numeric or Unitful output to the source's SI kernel."""
struct SIWaveform{F}
    waveform::F
    kind::Symbol
end
SIWaveform(; waveform, kind) = SIWaveform(waveform, kind)
(w::SIWaveform)(time) = _si_value(w.waveform(time), w.kind === :voltage_source ? Unitful.V : Unitful.A)
_component_parameter(kind, name, value::SIWaveform) = kind === value.kind ? value : SIWaveform(value.waveform, kind)
