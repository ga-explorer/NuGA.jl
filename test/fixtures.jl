# Replays the operations of a fixture file, which holds results of NuGApy, and compares the results.

# The numbers of a result, in the format of fixtures/common.py
plain(x::Number) = [Float64(x)]
plain(x::Complex) = [real(x), imag(x)]
plain(x::NuGA.Algebra.Multivector) = NuGA.Algebra.to_array(x, something(NuGA.Algebra.dimension(x.algebra), 6))
plain(x::AbstractArray{<:Real}) = vec(Float64.(x))
plain(x::Union{AbstractArray,Tuple}) = reduce(vcat, (plain(y) for y in x); init = Float64[])

plain(x::Bivector) = plain(coefficients_matrix(x))
plain(x::Similitude) = plain(Matrix(x))
# A blade as its grade and its coordinates in the exterior algebra
plain(x::Subspace) = [Float64(grade(x)); [weight(x) * det(basis_matrix(x)[c, :]) for c in NuGA.combinations(space_dimensions(x), grade(x))]]

agree(x::AbstractString, y::AbstractString, tol) = x == y
agree(x, y, tol) = agree(plain(x), Vector{Float64}(y), tol)
agree(x::Vector{Float64}, y::Vector{Float64}, tol) = length(x) == length(y) && all(zip(x, y)) do (a, b)
    a === b || a == b || abs(a - b) <= tol * max(1.0, maximum(abs, filter(isfinite, y); init = 0.0))
end

const EXPECTED_ERRORS = Union{GeometryError,ArgumentError,DimensionMismatch,BoundsError,OverflowError,DivideError,DomainError}

"""
Runs every operation of every case of a file. `make_case(inputs)` builds the arguments, and `tolerances` holds the tolerances
of the operations that differ from the default.
"""
function replay(file, operations, make_case; tolerance = 1e-9, tolerances = Dict{String,Float64}())
    fixtures = TOML.parsefile(joinpath(@__DIR__, "fixtures", file))
    for i in 1:length(fixtures)
        inputs = fixtures["case$i"]
        c = make_case(inputs)
        @testset "$file $i $name" for (name, expected) in inputs["results"]
            if expected == "error"
                @test_throws EXPECTED_ERRORS operations[name](c)
            else
                @test agree(operations[name](c), expected, get(tolerances, name, tolerance))
            end
        end
    end
end
