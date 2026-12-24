# Tolerances used by every space and by the objects built from it, and the error type of the library.

"""
    GeometryError(msg)

Raised when the arguments are well formed but the requested geometric object does not exist, for example the
inverse of a null blade, the reflection in a null vector or the logarithm of a map outside the image of `exp`.
Arguments of a wrong size or value raise `DimensionMismatch` or `ArgumentError` instead.
"""
struct GeometryError <: Exception
    msg::String
end
Base.showerror(io::IO, e::GeometryError) = print(io, "GeometryError: ", e.msg)

"""
    NumericalLinearAlgebraTolerances(; dimensions = 1, zero = 1e-12, geometric = 1e-9,
                                       equivalence = 1e-10, convergence = 1e-13, rank = 1e-10)

Tolerances for the numerical decisions of the library. The alias is [`Tolerances`](@ref).

| Field | Used for |
|:------|:---------|
| `zero` | exact-zero tests (zero vectors, zero weights, zero pivots) |
| `geometric` | frames that agree; tests for span, containment and isoclinic subspaces |
| `equivalence` | clusters of eigenvalues, relative skew symmetry, null vectors, validity |
| `convergence` | stopping tests of Newton and Karcher iterations |
| `rank` | cut-offs of singular values and pseudo-inverses |
| `dimensions` | the dimension that the set was built for |
"""
struct NumericalLinearAlgebraTolerances
    dimensions::Int
    zero::Float64
    geometric::Float64
    equivalence::Float64
    convergence::Float64
    rank::Float64
end

NumericalLinearAlgebraTolerances(; dimensions::Integer = 1, zero::Real = 1e-12, geometric::Real = 1e-9,
                                 equivalence::Real = 1e-10, convergence::Real = 1e-13, rank::Real = 1e-10) =
    NumericalLinearAlgebraTolerances(dimensions, zero, geometric, equivalence, convergence, rank)

"""Short name of [`NumericalLinearAlgebraTolerances`](@ref)."""
const Tolerances = NumericalLinearAlgebraTolerances

"""
    set_dimensions(tolerances, n)

The same tolerances for another dimension.
"""
set_dimensions(t::Tolerances, n::Integer) =
    Tolerances(n, t.zero, t.geometric, t.equivalence, t.convergence, t.rank)

"""
    make_tolerances(n, tolerances)

Tolerances for dimension `n`. `tolerances` is `nothing` (defaults), a number (the `zero` tolerance) or a
[`Tolerances`](@ref) object. Every space constructor accepts these three forms.
"""
make_tolerances(n::Integer, ::Nothing) = Tolerances(; dimensions = n)
make_tolerances(n::Integer, zero::Real) = Tolerances(; dimensions = n, zero = zero)
make_tolerances(n::Integer, t::Tolerances) = set_dimensions(t, n)

"""
    is_valid(tolerances)

True if every tolerance is finite and positive.
"""
is_valid(t::Tolerances) = t.dimensions >= 0 &&
    all(v -> isfinite(v) && v > 0, (t.zero, t.geometric, t.equivalence, t.convergence, t.rank))

"""
    metric_check_tolerance(tolerances, n = tolerances.dimensions)

Relative tolerance of the tests that compare Gram matrices: the larger of the geometric tolerance and a
multiple of the rounding error of a dot product of length `n`.
"""
metric_check_tolerance(t::Tolerances, n::Integer = t.dimensions) = max(t.geometric, 64eps() * max(1, n))

# Log group of the messages that say a result does not meet its documented contract to working precision.
const ACCURACY_LOG_GROUP = :nuga_accuracy

# The result is still returned, so that callers can decide what to do with it.
accuracy_warning(msg::AbstractString) = @warn msg _group = ACCURACY_LOG_GROUP
