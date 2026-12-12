using AmberLearning
import Amber

"""
Measure cold and warm runs separately. The transient interval includes
Amber's internal assembly and trace storage. Extraction and serialization
measure only work performed after the solve. The teaching controller reads
two peaks and one decision per sample.
"""
function profile_trial(; direct = 45e-6)
    design = @timed spike_order_circuit()
    compiled = @timed Amber.compile(design.value)
    path = Amber.parameter_handle(compiled.value, "AB_Direct.value")
    program = @timed Amber.with_parameters(compiled.value, path => direct)
    @assert program.value.topology === compiled.value.topology
    trial = @timed spike_order_trial(program.value, 1e-3, 1.55e-3)
    readout = @timed AmberLearning.measure(SpikeReadout(), trial.value)
    # A portable CSV of just the measured waveforms. The IOBuffer isolates
    # encoding cost from filesystem latency.
    trace = trial.value.trace
    capture = @timed begin
        io = IOBuffer()
        a, b = Amber.voltage(trace, :membrane_AB), Amber.voltage(trace, :membrane_BA)
        println(io, "time_s,membrane_AB_V,membrane_BA_V")
        for i in eachindex(trace.axis)
            println(io, trace.axis[i], ',', Amber.ustrip(Amber.V, a[i]), ',', Amber.ustrip(Amber.V, b[i]))
        end
        position(io)
    end
    return (; design_s = design.time, compile_s = compiled.time, program_s = program.time,
        solve_s = trial.time, readout_s = readout.time, encode_s = capture.time,
        simulated_s = last(trace.axis), solve_allocated_bytes = trial.bytes,
        csv_bytes = capture.value, peak_bytes = sizeof(readout.value.peaks),
        decision = readout.value.decision)
end

if abspath(PROGRAM_FILE) == @__FILE__
    for iteration in 1:3
        point = profile_trial()
        iteration == 1 && println("iteration,", join(keys(point), ','))
        println(iteration, ',', join(values(point), ','))
    end
end
