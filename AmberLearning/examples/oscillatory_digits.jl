using AmberLearning

const DIGIT_LABELS = (0, 1, 7)
const DIGIT_TEMPLATES = ("111 101 101 101 111", "010 110 010 010 111", "111 001 010 010 010")
const FLIPPED_PIXELS = ([1, 3, 6], [1, 4, 9], [1, 3, 7])

pixel_columns() = hcat(
    (
        [bit == '1' ? 1 : -1 for bit in template if bit != ' ']
            for template in DIGIT_TEMPLATES
    )...
)

function initial_phases(pixels)
    # A small deterministic spread dislodges exactly stationary binary phase arrangements.
    return ifelse.(pixels .== 1, 0.0, π) .+ 0.21 .* sin.(2.399 .* eachindex(pixels))
end

function run_oscillatory_digits()
    stored = pixel_columns()
    banks = oscillatory_conductances(stored)
    cases = map(eachindex(DIGIT_LABELS)) do i
        original = stored[:, i]
        cue = copy(original)
        cue[FLIPPED_PIXELS[i]] .*= -1
        phases = initial_phases(cue)
        result = oscillatory_recall(banks, phases)
        errors = count(result.pixels .!= original)
        println("Digit ", DIGIT_LABELS[i], ": ", count(cue .!= original), " → ", errors, " pixel errors")
        @assert errors == 0
        return (; label = DIGIT_LABELS[i], original, cue, phases, result)
    end

    # Control run on the same initial capacitor voltages without inter-pixel conductances.
    uncoupled = (gplus = zero(banks.gplus), gminus = zero(banks.gminus))
    control = oscillatory_recall(uncoupled, last(cases).phases)
    @assert control.pixels == last(cases).cue
    println("Uncoupled digit ", last(cases).label, ": ", count(control.pixels .!= last(cases).original), " pixel errors")
    return (; cases, banks, control)
end

if abspath(PROGRAM_FILE) == @__FILE__
    run_oscillatory_digits()
end
