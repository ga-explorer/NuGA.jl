# Functions of a map of a space to itself.

is_operator(f::Outermorphism{S,T}) where {S,T} = S === T && has_same_metric(f)
require_operator(f::Outermorphism) = is_operator(f) || throw(ArgumentError("This needs a map of a space to itself."))
with_matrix(f::Outermorphism, a, inverse = nothing) = Outermorphism(f.input_space, f.input_space, a; inverse)

"""
    f^k

The map applied k times. A negative exponent needs an inverse. For a number that is not an integer, this is [`fractional_power`](@ref).
"""
function Base.:^(f::Outermorphism, k::Integer)
    require_operator(f)
    base = k < 0 ? get_inverse(f) : f
    return with_matrix(f, base.matrix^abs(k), base.known_inverse === nothing ? nothing : base.known_inverse^abs(k))
end
Base.:^(f::Outermorphism, p::Real) = fractional_power(f, p)

"""
    get_invariant_eigenspaces(f::Outermorphism)

The subspaces that the map keeps, by eigenvalue. A complex pair has one real subspace.
"""
get_invariant_eigenspaces(f::Outermorphism) = (require_operator(f); get_invariant_eigenspaces(f.input_space, f.matrix))

"""True if `f(f(x)) = f(x)`."""
is_projection(f::Outermorphism) = is_operator(f) && (a = f.matrix; n = norm(a); is_near(f, a * a - a, max(n, n^2)))
"""True for a projection along the directions that are orthogonal to its image."""
is_orthogonal_projection(f::Outermorphism) = is_projection(f) && is_self_adjoint(f)
"""True if `f(f(x)) = x`, as for every reflection."""
is_involution(f::Outermorphism) = is_operator(f) && is_near(f, f.matrix * f.matrix - I, max(1.0, norm(f.matrix)^2))

weighted(f) = get_metric_weighted_column_vectors(f.input_space, f.matrix)
"""True if `f(x)·y = x·f(y)`. This also has a meaning in a degenerate metric."""
is_self_adjoint(f::Outermorphism) =
    is_operator(f) && (g = weighted(f); is_near(f, g - g', metric_entry_scale(f.input_space) * norm(f.matrix)))
"""True if `f(x)·y = -x·f(y)`, so that the map is `x -> B·x` for a bivector B."""
is_skew_adjoint(f::Outermorphism) =
    is_operator(f) && (g = weighted(f); is_near(f, g + g', metric_entry_scale(f.input_space) * norm(f.matrix)))
"""True if the map commutes with its adjoint. The metric must not be degenerate."""
is_normal(f::Outermorphism) = is_operator(f) && (a = f.matrix; b = adjoint(f).matrix; is_near(f, a * b - b * a, norm(a) * norm(b)))

"""
    tr(f)

The sum of the eigenvalues of a map of a space to itself.
"""
LinearAlgebra.tr(f::Outermorphism) = (require_operator(f); tr(f.matrix))

"""
    characteristic_coefficients(f)

The traces of the map on the k-vectors for `k = 0, …, n`, which do not depend on the coordinates. The first ones are 1 and the trace, and the last
one is the determinant. They are the coefficients in `det(1 + t f) = Σ cₖ tᵏ`.
"""
function characteristic_coefficients(f::Outermorphism)
    require_operator(f)
    c = [1.0 + 0im; zeros(ComplexF64, size(f, 1))]
    # The sums stay accurate if the eigenvalues come by size, because the largest products then come last.
    for v in sort!(complex(eigvals(f.matrix)); by = abs)
        c[2:end] += v * c[1:end-1]
    end
    return [real(c[1:end-1]); determinant(f)]
end

"""
    symmetric_part(f)

The self-adjoint part `(f + f̄)/2`. The metric must not be degenerate.
"""
symmetric_part(f::Outermorphism) = (require_operator(f); with_matrix(f, (f.matrix + adjoint(f).matrix) / 2))
"""
    skew_part(f)

The part `(f - f̄)/2`, which is `x -> B·x` for the bivector B of [`skew_bivector`](@ref).
"""
skew_part(f::Outermorphism) = (require_operator(f); with_matrix(f, (f.matrix - adjoint(f).matrix) / 2))
"""
    skew_bivector(f)

The bivector B with `f(x) = S(x) + B·x` for the self-adjoint part S.
"""
skew_bivector(f::Outermorphism) = bivector_from_isometry_generator_matrix(f.input_space, skew_part(f).matrix)

"""
    fractional_power(f, p)

The map `exp(p log f)`, also written `f^p`. The square root is the one for `p = 1/2`.
"""
fractional_power(f::Outermorphism, p::Real) = exp(log(f), p)

"""
    interpolate(f, g, t)

The map `f exp(t log(f⁻¹ g))`, which is f at `t = 0` and g at `t = 1`. Both maps must be invertible. Raises an `ArgumentError` if `f⁻¹ g` has no real
logarithm, for example if the determinants have different signs.
"""
interpolate(f::Outermorphism, g::Outermorphism, t::Real) = f * fractional_power(get_inverse(f) * g, t)

"""
    restrict(f, input_blade = nothing, output_blade = nothing)

The map limited to a subspace, in coordinates of the subspace. The spaces of the result are the small spaces of [`subspace_embedding`](@ref). With
`output_blade` the images are projected on this subspace, which must not be null. Nothing is lost if it contains them.
"""
function restrict(f::Outermorphism, input = nothing, output = nothing)
    result = input === nothing ? f : f * subspace_embedding(input)
    output === nothing && return result
    is_null(output) && throw(ArgumentError("The subspace is null (its metric is degenerate), so it defines no projection."))
    return adjoint(subspace_embedding(output)) * result
end
