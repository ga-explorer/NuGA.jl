# Conversions between multivectors and the blades, bivectors and similitudes of the quadratic spaces.
#
# A `Subspace` is a blade w q₁ ∧ … ∧ q_k, a `Bivector` is a multivector of grade 2, and a `Similitude` is a scaling times a product of
# reflections, which is a versor. The spaces work with n × k matrices, so they are the better choice for blades and isometries in
# large dimensions. Multivectors represent sums of blades of any grade, which the matrices cannot.

"""
    blade_from_columns(ga, B, w = 1)

`w b₁ ∧ … ∧ b_k` for the columns of a matrix. The coefficients are the k × k minors of the matrix.
"""
function blade_from_columns(ga, b::AbstractMatrix{<:Real}, w::Real = 1.0)
    ga = as_algebra(ga)
    n, k = size(b)
    k > n && return zero_multivector(ga)
    # For few columns the minors are cheap and exact to a few units in the last place. In high dimensions the repeated outer product
    # visits only the terms that are not zero.
    if k > 3 && binomial(n, k) <= 5000
        return multivector(ga, [c => det(b[c, :]) * w for c in NuGA.combinations(n, k)])
    end
    return outer_product(ga, vectors(ga, b)) * w
end

"""
    blade_factors(X, tolerance = 1e-10) -> (c, B)

`X = c b₁ ∧ … ∧ b_k` for the columns of the n × k matrix B, which has a k × k identity block in the rows of the largest coefficient c
and no entry above 1 in magnitude. Raises a `GeometryError` if X is not a blade to within the relative tolerance.
"""
function blade_factors(x::Multivector, tolerance::Real = 1e-10)
    is_k_vector(x) || throw(GeometryError("A blade has only one grade."))
    n = dense_size(x, nothing)
    is_zero(x) && return 0.0, zeros(n, 0)
    p = argmax(abs.(x.coefficients))
    pivot, c = x.blades[p], x.coefficients[p]
    rows = indices_of(pivot)
    b = zeros(n, length(rows))
    for (j, i) in enumerate(rows)
        # If the row m of the blade replaces the column j of the largest minor, the result is the coordinate m of b_j.
        rest = pivot ⊻ (Blade(1) << (i - 1))
        for m in 1:n
            bit = Blade(1) << (m - 1)
            rest & bit == 0 || continue
            passed = count_ones(rest >> m) - count_ones(rest >> i)
            b[m, j] = (isodd(passed) ? -1.0 : 1.0) * coefficient(x, rest | bit) / c
        end
    end
    length(rows) <= 1 || enorm(blade_from_columns(x.algebra, b, c) - x) <= tolerance * enorm(x) ||
        throw(GeometryError("The k-vector is not a blade (an outer product of vectors)."))
    return c, b
end

"""
    from_subspace(blade, ga = GeometricAlgebra(base_space(blade)))

The multivector of a [`Subspace`](@ref).
"""
from_subspace(a::Subspace, ga::GeometricAlgebra = GeometricAlgebra(base_space(a))) =
    blade_from_columns(ga, basis_matrix(a), weight(a))

"""
    to_subspace(X, space)

The [`Subspace`](@ref) of a blade in the same coordinates.
"""
function to_subspace(x::Multivector, space::Space)
    check_same_metric(x, space)
    c, b = blade_factors(x)
    return subspace(space, [b; zeros(dimensions(space) - size(b, 1), size(b, 2))], c)
end

"""
    from_bivector(b, ga = GeometricAlgebra(base_space(b)))

The multivector of a [`Bivector`](@ref).
"""
from_bivector(b::Bivector, ga::GeometricAlgebra = GeometricAlgebra(base_space(b))) = bivector(ga, coefficients_matrix(b))

"""
    to_bivector(X, space)

The [`Bivector`](@ref) of a multivector of grade 2 in the same coordinates.
"""
function to_bivector(x::Multivector, space::Space)
    check_same_metric(x, space)
    is_k_vector(x, 2) || throw(ArgumentError("The multivector has terms that are not of grade 2."))
    return bivector(space, to_skew_matrix(x, dimensions(space)))
end

"""
    from_similitude(f, ga = GeometricAlgebra(base_space(f)))

The versor `n₁ n₂ …` of the reflection normals of a [`Similitude`](@ref). A versor has no scaling factor, so it is left out; see
[`ScalingRotor`](@ref) for rotors with a scaling.
"""
from_similitude(f::Similitude, ga::GeometricAlgebra = GeometricAlgebra(base_space(f))) =
    geometric_product(ga, vectors(ga, reflection_vectors_matrix(f)))

"""
    to_similitude(V, space, scale = 1)

The [`Similitude`](@ref) `x -> scale · V x̂ V⁻¹` of a versor.
"""
function to_similitude(v::Multivector, space::Space, scale::Real = 1.0)
    check_same_metric(v, space)
    return similitude_from_isometry_matrix(space, to_matrix(Versor(v), dimensions(space)), scale)
end

function check_same_metric(x::Multivector, space::Space)
    n = dimensions(space)
    span_dimension(x) <= n || throw(DimensionMismatch("The multivector uses basis vectors beyond the dimension $n of the space."))
    something(dimension(x.algebra), n) == n && metric_matrix(x.algebra, n) == metric_matrix(space) ||
        throw(ArgumentError("The algebra and the space have different metrics."))
end
