# Replays a file with a list of cases `{name, in, out}`, which hold results of NuGApy.

using NuGA.Calculus: BivectorTangent, QuadraticSimilitudeRate, QuadraticSubspaceRate, ScalarJet, SimilitudeTangent, SubspaceTangent, VectorTangent,
    derivative, direction_count, similarity_matrix_rate, value

struct Case
    name::String
    input::Dict{String,Any}
    out::Dict{String,Any}
    seen::Set{String}
end
Base.getindex(c::Case, key) = c.input[key]
Base.haskey(c::Case, key) = haskey(c.input, key)
expects(c::Case, key) = haskey(c.out, key)
numbers(v::AbstractArray) = reduce(vcat, (numbers(x) for x in v); init = Float64[])
numbers(v::AbstractDict) = reduce(vcat, (numbers(x) for x in values(v)); init = Float64[])
numbers(v::Number) = [Float64(v)]
numbers(v::AbstractString) = Float64[]
as_floats(v) = Float64.(v)
as_matrix(v) = isempty(v) ? zeros(0, 0) : Matrix{Float64}(reduce(vcat, (Float64.(r)' for r in v)))

"""The numbers of a result, matrices by rows as in the files."""
by_rows(x::AbstractMatrix{<:Real}) = vec(Float64.(permutedims(x)))
by_rows(x::AbstractArray{<:Complex}) = reduce(vcat, ([real(z), imag(z)] for z in (x isa AbstractMatrix ? permutedims(x) : x)); init = Float64[])
by_rows(x::AbstractVector{<:Real}) = Float64.(x)
by_rows(x::Union{Tuple,AbstractVector}) = reduce(vcat, (by_rows(y) for y in x); init = Float64[])
by_rows(x) = plain(x)
blade_coordinates(a::Subspace) = NuGA.Algebra.to_array(NuGA.Algebra.from_subspace(a), space_dimensions(a))
by_rows(a::Subspace) = [Float64(grade(a)); blade_coordinates(a)]
by_rows(f::Similitude) = by_rows(get_similarity_matrix(f))
by_rows(b::NuGA.Bivector) = by_rows(coefficients_matrix(b))
by_rows(x::ScalarJet) = x.coefficients
by_rows(x::VectorTangent) = [x.value; vec(x.rates)]
by_rows(x::BivectorTangent) = by_rows((coefficients_matrix(value(x)), x.rates))
by_rows(x::Union{SubspaceTangent,SimilitudeTangent}) = by_rows((value(x), [derivative(x, k) for k in 1:direction_count(x)]))
by_rows(x::QuadraticSubspaceRate) = NuGA.Algebra.to_array(NuGA.Algebra.Multivector(x), space_dimensions(x.subspace))
by_rows(x::QuadraticSimilitudeRate) = by_rows(similarity_matrix_rate(x))

as_vectors(v) = [as_floats(x) for x in v]
"""The space of a description `{kind, …}`."""
function space_of(d)
    kind = d["kind"]
    kind == "euclidean" && return euclidean(d["n"])
    kind == "signature" && return from_signature(CanonicalQuadraticSpace, d["signature"]...)
    kind == "witt" && return WittQuadraticSpace(d["signature"]...)
    return SylvesterQuadraticSpace(as_matrix(d["metric"]))
end

function check(c::Case, key, actual, tolerance)
    push!(c.seen, key)
    expected, found = numbers(c.out[key]), by_rows(actual)
    scale = maximum(abs, filter(isfinite, expected); init = 1.0)
    same = length(expected) == length(found) &&
           all(a === b || a == b || isnan(a) && isnan(b) || abs(a - b) <= tolerance * scale for (a, b) in zip(found, expected))
    same || @error "$(c.name): $key" found expected
    @test same
end
"""For a result that is an error in NuGApy when the expected value is the string "error"."""
function check_result(f, c::Case, key, tolerance)
    if c.out[key] == "error"
        push!(c.seen, key)
        @test_throws EXPECTED_ERRORS f()
    else
        check(c, key, f(), tolerance)
    end
end

function run_cases(run, file)
    for table in TOML.parsefile(joinpath(@__DIR__, "fixtures", file * ".toml"))["cases"]
        c = Case(table["name"], table["in"], table["out"], Set{String}())
        run(c)
        missing_results = setdiff(keys(c.out), c.seen)
        isempty(missing_results) || @error "$(c.name): not compared" missing_results
        @test isempty(missing_results)
    end
end
