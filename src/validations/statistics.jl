# Checks, the statistics of their errors, and the report.

"""
    DataStatistics(values = Float64[])

Collects errors with `push!` and gives their `minimum`, `maximum`, `median` and [`outlier_ratio`](@ref).
"""
struct DataStatistics
    values::Vector{Float64}
end
DataStatistics() = DataStatistics(Float64[])
Base.push!(s::DataStatistics, x::Real) = (push!(s.values, x); s)
Base.length(s::DataStatistics) = length(s.values)
Base.minimum(s::DataStatistics) = minimum(s.values; init = Inf)
Base.maximum(s::DataStatistics) = maximum(s.values; init = 0.0)

"""Median of the collected errors."""
function median(s::DataStatistics)
    isempty(s.values) && return NaN
    v = sort(s.values)
    n = length(v)
    return isodd(n) ? v[(n+1)÷2] : 0.5 * (v[n÷2] + v[n÷2+1])
end

"""
    outlier_ratio(statistics, threshold = 3.5)

Fraction of the errors whose modified z-score `0.6745 |x − median| / MAD` exceeds the threshold.
"""
function outlier_ratio(s::DataStatistics, threshold::Real = 3.5)
    m = median(s)
    deviations = abs.(s.values .- m)
    mad = median(DataStatistics(deviations))
    return isfinite(mad) && mad > 0.0 ? count(>(threshold * mad / 0.6745), deviations) / length(s) : 0.0
end

"""
    Check(f, name; tolerance = 1e-10, when = t -> true)

One property to test. `f(rng, t)` draws random data for the subject `t` (a [`TestSpace`](@ref) or a geometric model) and returns the
error, or `true` or `false` for a decision. The check is skipped for the subjects for which `when(t)` is false.
"""
struct Check
    name::String
    tolerance::Float64
    when::Function
    f::Function
end
Check(f, name::AbstractString; tolerance::Real = 1e-10, when = always) = Check(name, tolerance, when, f)
always(_) = true

"""
    BenchmarkResult

Outcome of a [`Check`](@ref) in one space: `suite`, `subject` (the name of the space), `dimensions`, `name`, `statistics`,
`tolerance`, and the text of the first exception in `message`. See [`passed`](@ref).
"""
struct BenchmarkResult
    suite::String
    subject::String
    dimensions::Int
    name::String
    statistics::DataStatistics
    tolerance::Float64
    message::String
end

"""True if every error of the check is at most its tolerance."""
passed(r::BenchmarkResult) = all(x -> x <= r.tolerance, r.statistics.values)
"""The results that did not pass."""
failures(results) = filter(!passed, results)

Base.show(io::IO, r::BenchmarkResult) = print(io, passed(r) ? "pass" : "FAIL", "  ", r.suite, " / ", r.subject, " (n = ", r.dimensions,
    "): ", r.name, @sprintf(": median %.1e, maximum %.1e, tolerance %.0e", median(r.statistics), maximum(r.statistics), r.tolerance),
    isempty(r.message) ? "" : "\n      " * r.message)

error_value(x::Bool) = x ? 0.0 : Inf
error_value(x::Real) = isnan(x) ? Inf : Float64(x)
error_value(x::Union{Tuple,AbstractVector}) = maximum(error_value, x; init = 0.0)

# Every check has its own random numbers, so the result does not depend on which other checks run.
function run_check(c::Check, suite, subject, trials::Integer, seed::Integer)
    rng = MersenneTwister(hash_text(string(suite, subject, dimensions(subject), c.name), seed))
    s, message = DataStatistics(), ""
    for _ in 1:trials
        try
            # The library warns if a result cannot reach the working precision. The error shows that here.
            push!(s, error_value(with_logger(() -> c.f(rng, subject), NullLogger())))
        catch e
            e isa InterruptException && rethrow()
            push!(s, Inf)
            isempty(message) && (message = first(sprint(showerror, e), 300))
        end
    end
    return BenchmarkResult(suite, string(subject), dimensions(subject), c.name, s, c.tolerance, message)
end

# A hash that stays the same in all versions of Julia (FNV-1a)
hash_text(text::AbstractString, seed::Integer) =
    Int(foldl((h, b) -> (h ⊻ b) * 0x01000193, codeunits(text); init = 0x811c9dc5 + (seed % UInt32)))

run_checks(checks, suite, subject, trials, seed) =
    [run_check(c, suite, subject, trials, seed) for c in checks if c.when(subject)]
