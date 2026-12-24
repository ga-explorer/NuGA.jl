# Running suites by name.

const FAMILIES = ("grassmann", "euclidean", "canonical", "sylvester", "witt")
const OBJECTS = ("space" => SPACE_CHECKS, "subspace" => SUBSPACE_CHECKS, "bivector" => BIVECTOR_CHECKS, "similitude" => SIMILITUDE_CHECKS)

"""
    validation_names()

Names of the suites: `"<family>-<object>"` for the families grassmann, euclidean, canonical, sylvester and witt and the objects space,
subspace, bivector and similitude; and `"cross-representation"`, `"robustness"`, `"large-dimensions"`, `"pga"`, `"cga"`, `"algebra"`,
`"linalg"`, `"signals"` and `"symmetry"`.
"""
validation_names() = [["$f-$o" for f in FAMILIES for (o, _) in OBJECTS];
                      ["cross-representation", "robustness", "large-dimensions", "pga", "cga", "algebra", "linalg", "signals", "symmetry"]]

indefinite_spaces(n, seed) = reduce(vcat, [test_spaces(f, n; seed) for f in ("canonical", "sylvester", "witt")])

# The subjects and the checks of a suite in dimension n
function suite_parts(name::AbstractString, n::Integer, seed::Integer)
    for f in FAMILIES, (o, checks) in OBJECTS
        name == "$f-$o" && return test_spaces(f, n; seed), checks
    end
    name == "cross-representation" && return Representation.(indefinite_spaces(n, seed)), REPRESENTATION_CHECKS
    name == "robustness" && return [Plain("Difficult inputs", n)], n >= 3 ? ROBUSTNESS_CHECKS : Check[]
    name == "large-dimensions" && return large_test_spaces(n, MersenneTwister(seed + n)), LARGE_CHECKS
    name == "pga" && return test_models(name, n), [MOTION_CHECKS; PGA_CHECKS; AFFINE_CHECKS]
    name == "cga" && return test_models(name, n), [MOTION_CHECKS; CGA_CHECKS; AFFINE_CHECKS]
    name == "algebra" && return n <= 6 ? test_spaces("canonical", n; seed) ∪ test_spaces("sylvester", n; seed)[2:4] : TestSpace[], ALGEBRA_CHECKS
    name == "linalg" && return [Plain("ℝⁿ", n)], LINALG_CHECKS
    name == "signals" && return [Plain("Signals", n)], SIGNAL_CHECKS
    name == "symmetry" && return [Plain("Channels", n)], n >= 3 ? SYMMETRY_CHECKS : Check[]
    throw(ArgumentError("Unknown validation \"$name\". The names are: all, " * join(validation_names(), ", ") * "."))
end

suite_dimensions(name, lo, hi) = name == "large-dimensions" ? filter(n -> lo <= n <= hi, [2 .^ (1:8); 3; 5]) : max(lo, 2):hi

"""
    run_validations(name = "all"; trials = 20, min_dimensions = 2, max_dimensions = 6, seed = 42, verbose = true, io = stdout)

Run one suite, a list of suites, or all of them, and return a vector of [`BenchmarkResult`](@ref). With `verbose`, the function prints
one line for each suite and the results that did not pass. See [`validation_names`](@ref) and [`failures`](@ref).

The references of all suites but `"large-dimensions"` are computed in `BigFloat` arithmetic, so dimensions above 8 are slow.
`"large-dimensions"` is made for `max_dimensions = 256`.
"""
function run_validations(name::AbstractString = "all"; trials::Integer = 20, min_dimensions::Integer = 2, max_dimensions::Integer = 6,
                         seed::Integer = 42, verbose::Bool = true, io::IO = stdout)
    name == "all" && return run_validations(validation_names(); trials, min_dimensions, max_dimensions, seed, verbose, io)
    trials >= 1 || throw(ArgumentError("The number of trials must be positive."))
    results = BenchmarkResult[]
    name in validation_names() || suite_parts(name, 2, seed)
    for n in suite_dimensions(name, min_dimensions, max_dimensions)
        subjects, checks = suite_parts(name, n, seed)
        for x in subjects
            append!(results, run_checks(checks, name, x, trials, seed))
        end
    end
    if verbose
        bad = failures(results)
        println(io, rpad(name, 22), " ", length(results), " results, ", length(bad), " failed")
        foreach(r -> println(io, "  ", r), bad)
    end
    return results
end
run_validations(names::AbstractVector; options...) = reduce(vcat, [run_validations(x; options...) for x in names]; init = BenchmarkResult[])

"""
    main(arguments) -> number of failures

The command line of `bin/validate.jl`: `<name> [--trials T] [--min n] [--max n] [--seed s]`.
"""
function main(arguments)
    options = Dict("--trials" => 20, "--min" => 2, "--max" => 6, "--seed" => 42)
    names, i = String[], 1
    while i <= length(arguments)
        if haskey(options, arguments[i]) && i < length(arguments)
            options[arguments[i]] = parse(Int, arguments[i+1])
            i += 2
        else
            push!(names, arguments[i])
            i += 1
        end
    end
    isempty(names) && (println("Usage: validate.jl <name> … [--trials T] [--min n] [--max n] [--seed s]\nNames: all, ", join(validation_names(), ", ")); return 0)
    names == ["all"] && (names = validation_names())
    results = run_validations(names; trials = options["--trials"], min_dimensions = options["--min"], max_dimensions = options["--max"], seed = options["--seed"])
    println(length(results), " results, ", length(failures(results)), " failed")
    return length(failures(results))
end
