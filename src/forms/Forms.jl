"""
    NuGA.Forms

Functions of vectors that are linear in each argument (the module `nuga.forms` of NuGApy, `NuGA.NET.QuadraticSpaces.Forms` in C#).

A [`BilinearForm`](@ref) is a number for two vectors, such as an inertia_form, a stiffness, a weight or a power:

```jldoctest
julia> using NuGA, NuGA.Forms

julia> stiffness = BilinearForm(EuclideanQuadraticSpace(2), [3 -1; -1 3]);

julia> stiffness([1, 0], [0, 1])
-1.0

julia> principal_axes(stiffness).values ≈ [2, 4]
true
```

An [`AlternatingForm`](@ref) changes its sign with the order of its vectors, and a [`DifferentialForm`](@ref) is an alternating form at every point. It has
an exterior derivative, and it can be integrated over curves, surfaces and solids.
"""
module Forms

using LinearAlgebra
using ..NuGA
using ..NuGA: Space, as_matrix, as_vector, eye, thin_qr
using ..NuGA.Outermorphisms
using ..NuGA.Algebra: Algebra, GeometricAlgebra, Multivector, algebra, as_algebra, blade_term, bivector, dimension, elcp, enorm, esp, grades, is_k_vector, is_zero,
    metric_matrix, op, pseudoscalar, scalar, to_skew_matrix, vector, vectors
using ..NuGA.Calculus: IntegrationDomain, Moments, MultivectorJet, ScalarJet, direction_truncation, gauss_legendre_rule, integrate_directed,
    integrate_directed_adaptive, outermorphism_of, scalar_to_multivector, second_moment_about
using ..NuGA.Calculus: AnyMultivector, Evaluation, derivative_of, directional
using ..NuGA.Outermorphisms: orthonormal_coordinates, require_operator, require_same_metric
import ..NuGA: base_space, hodge_dual, inner_product, is_degenerate, is_positive_definite, signature, ∧
import ..NuGA.Calculus: integrate, integrate_adaptive, laplacian
import ..NuGA.Outermorphisms: compound_matrix, from_bivector, pull_back, skew_part, symmetric_part

"""
    BilinearForm(space, B)
    BilinearForm(space)
    BilinearForm(f::Outermorphism)

The form `b(x, y) = xᵀ B y`, the inner product of a space, or the form `⟨x, f(y)⟩` of an operator. `b(x, y)` returns a number.

A form belongs to a space, but its values do not depend on the metric. So it works in every space, including the degenerate ones of PGA. The metric matters
only for the conversions to operators and bivectors, and for the principal axes. `from_bivector(BilinearForm, B)` is the skew form `⟨x, B·y⟩`.

Forms of one space can be added and multiplied by numbers. `transpose(b)` is `b(y, x)`, and `Matrix(b)` the matrix B.
"""
struct BilinearForm{S<:Space}
    space::S
    matrix::Matrix{Float64}
    function BilinearForm(space::S, b::AbstractMatrix{<:Real}) where {S<:Space}
        n = dimensions(space)
        size(b) == (n, n) && all(isfinite, b) || throw(ArgumentError("Expected a finite square matrix of the dimension of the space."))
        return new{S}(space, b)
    end
end
BilinearForm(space::Space) = BilinearForm(space, get_metric_matrix(space))
BilinearForm(f::Outermorphism) = (require_operator(f); BilinearForm(f.input_space, get_metric_weighted_column_vectors(f.input_space, f.matrix)))
from_bivector(::Type{BilinearForm}, b::Bivector) = BilinearForm(from_bivector(Outermorphism, b))

base_space(b::BilinearForm) = b.space
Base.Matrix(b::BilinearForm) = copy(b.matrix)
Base.broadcastable(b::BilinearForm) = Ref(b)
Base.show(io::IO, b::BilinearForm) = print(io, "BilinearForm(", nameof(typeof(b.space)), "(", dimensions(b.space), "))")

# -------------------------------------------------------------------------------------------------------------- values

function (b::BilinearForm)(x, y)
    n = dimensions(b.space)
    return dot(as_vector(x, n), b.matrix, as_vector(y, n))
end
"""
    evaluate_quadratic(b::BilinearForm, x)

The number `b(x, x)`. Only the symmetric part contributes.
"""
evaluate_quadratic(b::BilinearForm, x) = b(x, x)
"""
    evaluate_many(b::BilinearForm, x, y = x)

The matrix of all `b(xᵢ, yⱼ)` for the columns of two matrices.
"""
evaluate_many(b::BilinearForm, x, y = x) = (n = dimensions(b.space); as_matrix(x, n)' * b.matrix * as_matrix(y, n))
"""
    evaluate_blades(b::BilinearForm, x, y)

The extension to blades of the same grade: the determinant of the numbers `b(xᵢ, yⱼ)` for `x₁ ∧ … ∧ xₖ` and `y₁ ∧ … ∧ yₖ`.

It is 0 for different grades. For the metric it is the scalar product of x with the reverse of y, so the value of two equal blades is the square of their
volume.
"""
function evaluate_blades(b::BilinearForm, x::Subspace, y::Subspace)
    require_same_metric(b.space, base_space(x))
    require_same_metric(b.space, base_space(y))
    grade(x) == grade(y) || return 0.0
    return weight(x) * weight(y) * (grade(x) == 0 ? 1.0 : det(evaluate_many(b, basis_matrix(x), basis_matrix(y))))
end

Base.:+(a::BilinearForm, b::BilinearForm) = (require_same_metric(a.space, b.space); BilinearForm(a.space, a.matrix + b.matrix))
Base.:-(a::BilinearForm, b::BilinearForm) = (require_same_metric(a.space, b.space); BilinearForm(a.space, a.matrix - b.matrix))
Base.:-(b::BilinearForm) = BilinearForm(b.space, -b.matrix)
Base.:*(c::Real, b::BilinearForm) = BilinearForm(b.space, c * b.matrix)
Base.:*(b::BilinearForm, c::Real) = c * b
Base.:/(b::BilinearForm, c::Real) = BilinearForm(b.space, b.matrix / c)

# ------------------------------------------------------------------------------------------------ parts and properties

"""
    transpose(b::BilinearForm)

The form `b(y, x)`.
"""
Base.transpose(b::BilinearForm) = BilinearForm(b.space, permutedims(b.matrix))
"""
    symmetric_part(b::BilinearForm)

The form `(b(x, y) + b(y, x)) / 2`.
"""
symmetric_part(b::BilinearForm) = BilinearForm(b.space, (b.matrix + b.matrix') / 2)
"""
    skew_part(b::BilinearForm)

The form `(b(x, y) - b(y, x)) / 2`.
"""
skew_part(b::BilinearForm) = BilinearForm(b.space, (b.matrix - b.matrix') / 2)

is_small(b, difference) = norm(difference) <= tolerances(b.space).geometric * norm(b.matrix)
"""True if `b(x, y) = b(y, x)`."""
is_symmetric(b::BilinearForm) = is_small(b, b.matrix - b.matrix')
"""True if `b(x, x) = 0`."""
is_skew(b::BilinearForm) = is_small(b, b.matrix + b.matrix')

# Powers of two d, so that the largest entries of the rows and columns of d_i b_ij d_j have about the size 1
function balance(b::Matrix{Float64})
    a, d = abs.(b), ones(size(b, 1))
    for _ in 1:8
        sizes = [max(maximum(a[i, :]), maximum(a[:, i])) for i in eachindex(d)]
        step = [s > 0 ? ldexp(1.0, round(Int, -log2(s) / 2)) : 1.0 for s in sizes]
        all(==(1), step) && break
        a, d = step .* a .* step', d .* step
    end
    return d
end
function scaled_svd(b::BilinearForm)
    d = balance(b.matrix)
    f = svd(d .* b.matrix .* d')
    return f, d, count(>(tolerances(b.space).rank * f.S[1]), f.S)
end

"""
    rank(b::BilinearForm)

The rank of the matrix of a form. It does not depend on the units of the coordinates.
"""
LinearAlgebra.rank(b::BilinearForm) = scaled_svd(b)[3]
"""
    is_degenerate(b::BilinearForm)

True if there is a vector `x ≠ 0` with `b(x, y) = 0` for all y.
"""
is_degenerate(b::BilinearForm) = rank(b) < dimensions(b.space)
"""
    radical(b::BilinearForm)

The subspace of all x with `b(y, x) = 0` for all y, with weight 1. It is the scalar 1 if there is none.

`radical(transpose(b))` is the one of the first argument. Both are equal for symmetric and skew forms.
"""
function radical(b::BilinearForm)
    f, d, r = scaled_svd(b)
    r == dimensions(b.space) && return scalar(b.space, 1.0)
    return subspace(b.space, Matrix(qr(d .* f.V[:, r+1:end]).Q), 1.0; assume_orthonormal = true)
end
"""
    orthogonal_complement(b::BilinearForm, subspace)

The subspace of all y with `b(x, y) = 0` for all x of a subspace, with weight 1.
"""
function orthogonal_complement(b::BilinearForm, a::Subspace)
    require_same_metric(b.space, base_space(a))
    n = dimensions(b.space)
    return kernel(Outermorphism(b.space, [basis_matrix(a)' * b.matrix; zeros(n - grade(a), n)]))
end

"""
    signature(b::BilinearForm)

The numbers of positive, negative and zero squares of the symmetric part. They are the same in every basis.
"""
function signature(b::BilinearForm)
    s = (b.matrix + b.matrix') / 2
    d = balance(s)
    e = eigvals(Symmetric(d .* s .* d'))
    limit = tolerances(b.space).rank * maximum(abs, e)
    p, q = count(>(limit), e), count(<(-limit), e)
    return p, q, length(e) - p - q
end
"""
    is_positive_definite(b::BilinearForm)

True if `b(x, x) > 0` for all `x ≠ 0`.
"""
is_positive_definite(b::BilinearForm) = signature(b)[1] == dimensions(b.space)
"""True if `b(x, x) ≥ 0` for all x."""
is_positive_semidefinite(b::BilinearForm) = signature(b)[2] == 0
"""True if `b(x, x)` takes both signs."""
is_indefinite(b::BilinearForm) = all(>(0), signature(b)[1:2])

# --------------------------------------------------------------------------------------------------------------- maps

"""
    pull_back(f::Outermorphism, b::BilinearForm)

The form `b(f(x), f(y))` on the input space of a map.
"""
function pull_back(f::Outermorphism, b::BilinearForm)
    require_same_metric(f.output_space, b.space)
    return BilinearForm(f.input_space, f.matrix' * b.matrix * f.matrix)
end
"""
    compound_matrix(b::BilinearForm, k)

The matrix of [`evaluate_blades`](@ref) for the basis blades of a grade. They are in the order of ascending bit masks.
"""
compound_matrix(b::BilinearForm, k::Integer) = compound_matrix(Outermorphism(b.space, b.matrix), k)
"""
    to_operator(b::BilinearForm)

The operator f with `b(x, y) = ⟨x, f(y)⟩`. The metric must not be degenerate.
"""
function to_operator(b::BilinearForm)
    is_degenerate(b.space) && throw(ArgumentError("The metric is degenerate, so the form belongs to no operator."))
    return Outermorphism(b.space, get_metric_matrix_inverse(b.space) * b.matrix)
end
"""
    to_bivector(b::BilinearForm)

The bivector B with `⟨x, B·y⟩` equal to the skew part. The metric must not be degenerate.
"""
to_bivector(b::BilinearForm) = skew_bivector(to_operator(b))
"""
    to_quadratic_space(b::BilinearForm)

The space with the symmetric part as its metric.
"""
to_quadratic_space(b::BilinearForm) = SylvesterQuadraticSpace((b.matrix + b.matrix') / 2)

# ----------------------------------------------------------------------------------------------------- principal axes

"""
    PrincipalAxes

The principal values λ and axes v of a symmetric form, `b(x, vᵢ) = λᵢ m(x, vᵢ)` with `m(vᵢ, vⱼ) = δᵢⱼ`, from [`principal_axes`](@ref).

Fields: `space`, `values` (the numbers λ in ascending order) and `vectors` (the matrix with the axes as columns). See also [`axes_subspace`](@ref) and
[`form_with_values`](@ref).
"""
struct PrincipalAxes{S<:Space}
    space::S
    values::Vector{Float64}
    vectors::Matrix{Float64}
    rows::Matrix{Float64}
end
Base.show(io::IO, a::PrincipalAxes) = print(io, "PrincipalAxes(values = ", a.values, ")")

"""
    principal_axes(b::BilinearForm, m = nothing)

The solutions of `b(x, v) = λ m(x, v)` for all x, where b is a symmetric form and m is the metric or a second form.

m must be symmetric and positive definite. For a stiffness b and a mass m, the vectors are the modes of the vibration and `sqrt(λ)` are the angular
frequencies. Returns [`PrincipalAxes`](@ref).
"""
function principal_axes(b::BilinearForm, m::Union{Nothing,BilinearForm} = nothing)
    is_symmetric(b) || throw(ArgumentError("Only a symmetric form has principal axes. Use symmetric_part."))
    if m === nothing
        to, from = orthonormal_coordinates(b.space)
    else
        require_same_metric(b.space, m.space)
        is_symmetric(m) && is_positive_definite(m) || throw(ArgumentError("The second form must be symmetric and positive definite."))
        s = (m.matrix + m.matrix') / 2
        d = 1 ./ sqrt.(diag(s))
        upper = cholesky(Symmetric(d .* s .* d')).U
        to, from = Matrix(upper) ./ d', d .* inv(upper)
    end
    f = eigen(Symmetric(from' * b.matrix * from))
    return PrincipalAxes(b.space, f.values, from * f.vectors, f.vectors' * to)
end
"""
    axes_subspace(axes::PrincipalAxes, range)

The outer product of the axes with some numbers, for example of those with equal values.
"""
axes_subspace(a::PrincipalAxes, range) = subspace(a.space, a.vectors[:, range isa Integer ? (range:range) : range], 1.0)
"""
    form_with_values(axes::PrincipalAxes, values = axes.values)

The form with the same axes and other values.
"""
function form_with_values(a::PrincipalAxes, values = a.values)
    length(values) == length(a.values) || throw(ArgumentError("Expected one value for each axis."))
    b = a.rows' * (values .* a.rows)
    return BilinearForm(a.space, (b + b') / 2)
end
"""
    nearest_positive(b::BilinearForm, lower_limit = 0, m = nothing)

The nearest symmetric form whose principal values are not below a limit.

The principal values below the limit are raised to it. Distances are those of the metric or of the second form m, as in [`principal_axes`](@ref). A form that
is not symmetric first loses its skew part.
"""
function nearest_positive(b::BilinearForm, lower_limit::Real = 0.0, m::Union{Nothing,BilinearForm} = nothing)
    a = principal_axes(symmetric_part(b), m)
    return form_with_values(a, max.(a.values, lower_limit))
end

include("alternating.jl")
include("differential.jl")

export AlternatingForm, BilinearForm, DifferentialForm, PrincipalAxes, axes_subspace, codifferential, components_at, compound_matrix, coordinate_form,
    degree, evaluate_blades, evaluate_many, evaluate_quadratic, exterior_derivative, flux_form, form_from_multivector, form_of_field, form_with_values,
    from_bivector, inertia_form, interior_product, is_closed, is_indefinite, is_positive_semidefinite, is_skew, is_symmetric, linear_form, nearest_positive,
    orthogonal_complement, potential, principal_axes, pull_back, radical, skew_part, symmetric_part, to_bivector, to_field, to_multivector, to_operator,
    to_quadratic_space, volume_form

end # module Forms
