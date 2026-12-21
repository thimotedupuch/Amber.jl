module Amber

using LinearAlgebra
using AbstractFFTs
using FFTW
import Mooncake
using Random
using SparseArrays
using SHA
using Statistics
using TOML

export TemperaturePolicy, device_temperature, CompactModelCallback, compact_model_point
export save_checkpoint, resume_transient, DistributedLine, line_abcd, ideal_transmission_line
export MeasurementSpec, MeasurementAssessment, assess
export QuasiStaticDistortion, quasistatic_distortion, distortion_harmonics, distortion_intermodulation
export CompiledTopology, CompiledCircuit, SimulationResult
export AbstractCircuitDefinition, CircuitBuilder, CircuitDesign, SubcircuitTemplate
export NameId, NameSegment, InstancePath, NetPath, DevicePath, parsepath
export NetArray, InstanceArray, node_array!, instances!, instance, instance!, finish
export TemplateId, InstanceId, PathId, PartitionHint, summary, devices, nets, resolve
export ParameterStore, HierarchicalCompiledTopology, ElaborationIndex, SparsePattern
export UnknownKind, UnknownLayout, EquationKind, EquationLayout
export NodeVoltageUnknown, BranchCurrentUnknown, DeviceStateUnknown, PartitionInterfaceUnknown
export KCLCurrentEquation, VoltageConstraintEquation, DynamicStateEquation, DeviceAuxiliaryEquation
export PrimitiveBatch, ResistorBatch, with_parameters, TopologyParameterError
export ParameterUpdateError, model_parameters, with_model_parameter
export ParameterHandle, parameter_handle, parameter_dependencies
export ParallelAssemblyPlan, parallel_assembly_plan, parallel_residual_jacobian!
export CompiledSolvePlan, compiled_solve_plan
export SimulationWorkspace, residual!, jacobian!, residual_jacobian!
export invertermetrics, switchingmetrics
export storage_jacobian!
export StructuralAnalysis, structural_analysis
export StructuralSolvePlan, structural_solve_plan, structural_solve
export LinearReduction, reduce_linear_system, reduction_rhs, reconstruct_solution, solve_reduced
export reduced_operating_point
export SymbolicCompilationCache, symbolic_cache_stats, batch_execution_plan
export ConstitutiveRequest, ConstitutiveProgram, ConstitutiveWorkspace, compile_constitutive, evaluate_constitutive!
export DAEStructure, DAEInitialCondition, dae_structure, consistent_initial_conditions
export AbstractLinearSolver, SuiteSparseLU, SolverOptions, IntegrationOptions
export ConvergenceError
export CircuitValidationError, AnalysisValidationError, CircuitLookupError, LinearSolveError
export CircuitSerializationError
export node!, ground!, add!, observe!, observe, compile, check, describe
export explain, explain_failure
export circuit_snapshot, serialize_circuit, deserialize_circuit, save_circuit, load_circuit
export StorageLaw, charge_capacitor, flux_inductor, saturable_inductor, coupled_inductors
export node, ground, resistor, capacitor, inductor, conductance
export voltage_source, current_source, diode, npn, pnp, nmos, pmos, opamp, analog_switch
export logic_and, logic_or, logic_nand, logic_nor
export logic_xor, logic_xnor, logic_buffer, logic_inverter
export precision_rectifier, analog_mux, constant_power_load, current_limiter
export varicap, npn_darlington, pnp_darlington, npn_mirror
export pnp_mirror, nmos_mirror, pmos_mirror, npn_differential_pair
export pnp_differential_pair, nmos_differential_pair, pmos_differential_pair, cmos_inverter
export transmission_gate, wheatstone_bridge, pi_attenuator, t_attenuator
export ferrite_bead, supercapacitor, battery, bidirectional_tvs
export three_phase_bridge
export power_nmos, power_pmos, MillerCapacitance
export zener, schottky, led, photodiode, solar_cell, njfet, pjfet
export analog_multiplier, voltage_limiter, comparator, voltage_controlled_resistor
export varistor, thermistor, potentiometer, ideal_transformer, bridge_rectifier, crystal, transmission_line
export behavioral_current_source
export behavioral_voltage_source
export transconductance, voltage_controlled_voltage_source
export current_controlled_current_source, current_controlled_voltage_source
export voltage, current, power, charge, state, initial_voltage
export observation, observations
export differential_capacitance
export operating_point, transient, small_signal, simulate, run, sweep
export SweepFailure, SweepResult
export NoiseSource, NoiseCorrelationGroup, NoiseSourceContribution
export noise, NoiseResult, noise_psd, noise_density
export input_referred_noise_psd, input_referred_noise_density, noise_contributions, noise_figure
export transient_noise, periodic_noise, phase_noise
export PeriodicNoiseResult, PhaseNoiseResult
export OperatingPoint, Transient, TransientNoise, SmallSignal, frequencies, trace, transfer
export Port, NetworkResult, port_response, network_parameters, impedance, admittance, renormalize
export MatchedGroup, matched_group, Differential
export Gaussian, LogNormal, UniformVariation, ProcessVariation, CorrelatedVariation, MonteCarloFailure, MonteCarloResult
export monte_carlo, replay_sample, sample_values, sample_parameters, successful, failure_rate, yield_rate, confidence_interval
export yield_confidence_interval
export serialize_monte_carlo, deserialize_monte_carlo, save_monte_carlo, load_monte_carlo
export magnitude, phase, region, ForwardActive, Saturation, Cutoff, Triode
export db20, db10, group_delay, phase_delay, crossings, cutoff_frequencies, FrequencyBand, passbands, bandwidth
export Resonance, resonances, quality_factor, peaking, notch_depth, integrated_noise
export SpectrumResult, HarmonicComponent, HarmonicResult, spectrum, harmonic_analysis
export thd, thdn, snr, sinad, sfdr, enob, crest_factor, band_power
export LinearizedModel, LinearFrequencyResponse, TimeResponse, linearize, frequency_response, dcgain
export poles, transmission_zeros, natural_frequencies, damping_ratios, isstable
export gain_crossovers, phase_crossovers, StabilityMargins, stability_margins, gain_margin, phase_margin
export sensitivity, complementary_sensitivity, step_response, impulse_response
export SensitivityResult
export rise_time, settling_time, peak_time, steady_state_error, root_locus
export AbstractLoopProbe, VoltageLoopProbe, CurrentLoopProbe, LoopGainResult
export loop_gain, loop_sensitivity, closed_loop_response
export PeriodicSteadyState, PSSResult, periodic_steady_state, floquet_multipliers
export provenance, report, validity_report, available_observables
export result_table
export compare, peak_to_peak, sampling_metrics, propagation_delay, overshoot
export current_controlled_switch, hysteretic_comparator
export Step, Sine, Pulse, PWL, Exponential, ThinFilm, SMD0603, C0G, DebyeBranches
export ThickFilm, MetalFilm, CarbonFilm, CarbonComposition, MetalFoil, Wirewound
export SMD0201, SMD0402, SMD0805, SMD1206, SMD1210, SMD2010, SMD2512, Axial, Radial, PassivePackage
export X7R, X5R, Polypropylene, Polyester, PPS, Mica, AluminumElectrolytic, Tantalum
export ChargeBasedMOSFET, self_heated_operating_point, mosfet_operating_point, terminal_charges
export JunctionDiode, GummelPoonBJT, Level1MOSFET, BehavioralOpAmp, VoltageControlledSwitch
export SmoothSwitch, EventSwitch, IdealResistor, IdealCapacitor
export @circuit
export @subcircuit
export Ω, fΩ, pΩ, nΩ, μΩ, mΩ, kΩ, MΩ, GΩ, TΩ
export V, fV, pV, nV, μV, mV, kV, MV, GV, TV
export A, fA, pA, nA, μA, mA, kA, MA, GA, TA
export F, fF, pF, nF, μF, mF, kF, MF, GF, TF
export H, fH, pH, nH, μH, mH, kH, MH, GH, TH
export C, fC, pC, nC, μC, mC, kC, MC, GC, TC
export s, fs, ps, ns, μs, ms, ks, Ms, Gs, Ts
export Hz, fHz, pHz, nHz, μHz, mHz, kHz, MHz, GHz, THz
export S, fS, pS, nS, μS, mS, kS, MS, GS, TS
export K, fK, pK, nK, μK, mK, kK, MK, GK, TK
export m, fm, pm, nm, μm, mm, km, Mm, Gm, Tm
export NoUnits, @u_str, uconvert, ustrip, uconvertrp, uconvertp
export dB, percent
export °

include("Core/Units.jl")
include("Core/Ports.jl")
include("Devices/Models.jl")
include("Devices/Temperature.jl")
include("Devices/CompactModels.jl")
include("Core/Hierarchy.jl")
include("Core/Serialization.jl")
include("Devices/Ideal.jl")
include("Devices/Passive.jl")
include("Devices/Semiconductor.jl")
include("Devices/ChargeBasedMOSFET.jl")
include("Devices/Behavioral.jl")
include("Devices/Networks.jl")
include("Devices/Catalog.jl")
include("Devices/Miller.jl")
include("Devices/PowerSemiconductors.jl")
include("Diagnostics/Diagnostics.jl")
include("Core/EquationGraph.jl")
include("Core/ConstitutiveIR.jl")
include("Core/EquationDependencies.jl")
include("Core/ConstitutivePrograms.jl")
include("Core/CompilerIR.jl")
include("Core/TemplatePlans.jl")
include("Core/Compilation.jl")
include("Core/ParameterDependencies.jl")
include("Core/MatrixDependencies.jl")
include("Core/LinearSolveTypes.jl")
include("Core/CompiledSolvePlan.jl")
include("Core/Workspace.jl")
include("Core/Storage.jl")
include("Core/ResidualProgram.jl")
include("Core/ParallelAssembly.jl")
include("Core/StructuralAnalysis.jl")
include("Analysis/Analyses.jl")
include("Results/Results.jl")
include("Results/Tabular.jl")
include("Solvers/Nonlinear.jl")
include("Core/StructuralSolvePlan.jl")
include("Solvers/OperatingPoint.jl")
include("Core/LinearReduction.jl")
include("Core/DAEStructure.jl")
include("Solvers/DelayLine.jl")
include("Solvers/Transient.jl")
include("Solvers/TransientCheckpoint.jl")
include("Solvers/PeriodicSteadyState.jl")
include("Solvers/SmallSignal.jl")
include("Solvers/Network.jl")
include("Analysis/Control.jl")
include("Analysis/Feedback.jl")
include("Solvers/Noise.jl")
include("Solvers/TransientNoise.jl")
include("Solvers/PeriodicNoise.jl")
include("Solvers/PhaseNoise.jl")
include("Analysis/Sweeps.jl")
include("Analysis/Sensitivity.jl")
include("Analysis/MonteCarlo.jl")
include("Analysis/Metrics.jl")
include("Analysis/Specifications.jl")
include("Analysis/QuasiStaticDistortion.jl")
include("Analysis/DistributedLine.jl")
include("Analysis/FrequencyMetrics.jl")
include("Analysis/Spectrum.jl")
include("Results/Display.jl")
include("Documentation.jl")

end
