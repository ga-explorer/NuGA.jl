# Alternating forms ω(v₁, …, vₖ).

"""
    AlternatingForm(components[, degree])
    AlternatingForm(space, degree, values)
    AlternatingForm(b::BilinearForm)

A number `ω(v₁, …, vₖ)` that is linear in k vectors and changes its sign when two of them change places. A form of degree 1 is a linear form, and one of
degree 0 is a number.

The components are the values for the basis vectors, `ω[i, j, …] = ω(eᵢ, eⱼ, …)`. They are stored as the coefficients of a k-vector, but the values do not
depend on a metric. So the forms work in every algebra, including the degenerate ones of PGA. Only the functions for vectors, inner products and the Hodge
dual need the metric.

`values` is a list of pairs such as `[(1, 2) => 3.0]`. For each set of basis vectors give one order. The form of a [`BilinearForm`](@ref) is its skew part.
See also [`linear_form`](@ref), [`coordinate_form`](@ref), [`volume_form`](@ref) and [`form_from_multivector`](@ref).

A form is called with multivectors, with the coordinates of vectors, or with the k-vector `v₁ ∧ … ∧ vₖ`. `α ∧ β` is the wedge product, and forms of one
degree can be added and multiplied by numbers.
"""
struct AlternatingForm
    degree::Int
    components::Multivector
    function AlternatingForm(components::Multivector, degree::Union{Nothing,Integer} = nothing)
        k = degree === nothing ? (is_zero(components) ? 0 : maximum(grades(components))) : Int(degree)
        is_k_vector(components, k) || throw(ArgumentError("The components of a form have one grade, its degree."))
        n = dimension(algebra(components))
        k >= 0 && (n === nothing || k <= n) || throw(ArgumentError("The degree is between 0 and the dimension."))
        return new(k, components)
    end
end
function AlternatingForm(space, degree::Integer, values)
    ga = as_algebra(space)
    total = scalar(ga, 0.0)
    for (index, value) in values
        i = collect(Int, index)
        length(i) == degree && allunique(i) || throw(ArgumentError("Expected $degree different basis vectors, got $index."))
        total += blade_term(ga, i, value)
    end
    return AlternatingForm(total, degree)
end
AlternatingForm(b::BilinearForm) = AlternatingForm(bivector(as_algebra(b.space), (b.matrix - b.matrix') / 2), 2)

"""
    linear_form(space, coefficients)

The linear form `v ↦ Σ cᵢ vⁱ`, an [`AlternatingForm`](@ref) of degree 1.
"""
linear_form(space, coefficients) = AlternatingForm(vector(as_algebra(space), collect(Float64, coefficients)), 1)
"""
    coordinate_form(space, i, j, …)

`dxⁱ ∧ dxʲ ∧ …`, which is 1 for the basis vectors `eᵢ, eⱼ, …`.
"""
coordinate_form(space, indices::Integer...) = AlternatingForm(space, length(indices), [indices => 1.0])
"""
    volume_form(space)

The signed volume of n vectors in the metric.
"""
volume_form(space) = (ga = as_algebra(space); AlternatingForm(volume_components(ga), dimension(ga)))
"""
    form_from_multivector(x[, degree])

The form with the inner products as its values. A vector a gives `v ↦ a·v`, and a blade `a ∧ b ∧ …` gives the determinant of the inner products.
[`to_multivector`](@ref) is the inverse.
"""
form_from_multivector(x::Multivector, degree::Union{Nothing,Integer} = nothing) = AlternatingForm(lower_indices(x), degree)

Algebra.algebra(a::AlternatingForm) = algebra(a.components)
"""The number of vectors of an alternating or differential form."""
degree(a::AlternatingForm) = a.degree
Base.broadcastable(a::AlternatingForm) = Ref(a)
Base.show(io::IO, a::AlternatingForm) = print(io, "AlternatingForm(degree = ", a.degree, ", ", a.components, ")")
Base.getindex(a::AlternatingForm, indices::Integer...) = a.components[indices...]

(a::AlternatingForm)(blade::AnyMultivector) = evaluate_components(a.components, blade)
function (a::AlternatingForm)(vectors...)
    length(vectors) == a.degree || throw(ArgumentError("Expected $(a.degree) vectors."))
    ga = algebra(a)
    return evaluate_components(a.components, foldl(op, (v isa AnyMultivector ? v : vector(ga, collect(Float64, v)) for v in vectors); init = scalar(ga)))
end
function ∧(a::AlternatingForm, b::AlternatingForm)
    n = dimension(algebra(a))
    return AlternatingForm(op(a.components, b.components), n === nothing ? a.degree + b.degree : min(a.degree + b.degree, n))
end
"""
    interior_product(v, ω)

`ι_v ω`, the form `(v₂, …, vₖ) ↦ ω(v, v₂, …, vₖ)`. For a differential form, v is a vector or a function that returns one.
"""
function interior_product(v, a::AlternatingForm)
    a.degree > 0 || throw(ArgumentError("A form of degree 0 has no interior product."))
    return AlternatingForm(elcp(v isa Multivector ? v : vector(algebra(a), collect(Float64, v)), a.components), a.degree - 1)
end
"""
    pull_back(f::Outermorphism, ω::AlternatingForm)
    pull_back(matrix, space, ω::AlternatingForm)

The form `(f*ω)(v₁, …) = ω(f(v₁), …)` for a linear map f into the space of ω. A matrix needs the space or algebra of its columns. The pullback uses the
transpose of the matrix, not the adjoint, so it works in degenerate metrics.
"""
pull_back(f::Outermorphism, a::AlternatingForm) = pull_back(f.matrix, f.input_space, a)
function pull_back(matrix::AbstractMatrix{<:Real}, space, a::AlternatingForm)
    ga = as_algebra(space)
    size(matrix) == (dimension(algebra(a)), dimension(ga)) || throw(DimensionMismatch("The matrix does not fit the two spaces."))
    return AlternatingForm(outermorphism_of(vectors(ga, permutedims(matrix)), a.components), a.degree)
end

same_degree(a, b) = a.degree == b.degree || throw(ArgumentError("The forms have different degrees."))
Base.:+(a::AlternatingForm, b::AlternatingForm) = (same_degree(a, b); AlternatingForm(a.components + b.components, a.degree))
Base.:-(a::AlternatingForm, b::AlternatingForm) = (same_degree(a, b); AlternatingForm(a.components - b.components, a.degree))
Base.:-(a::AlternatingForm) = AlternatingForm(-a.components, a.degree)
Base.:*(a::AlternatingForm, x::Real) = AlternatingForm(a.components * x, a.degree)
Base.:*(x::Real, a::AlternatingForm) = a * x
Base.:/(a::AlternatingForm, x::Real) = AlternatingForm(a.components / x, a.degree)
Base.isapprox(a::AlternatingForm, b::AlternatingForm; options...) = a.degree == b.degree && isapprox(a.components, b.components; options...)

# ------------------------------------------------------------------------------------------------------------- metric

"""
    to_multivector(ω::AlternatingForm)

The k-vector whose inner products are the values of the form. For a linear form it is the vector a with `a·v = ω(v)`. A degenerate metric is an error.
"""
to_multivector(a::AlternatingForm) = raise_indices(a.components)
function BilinearForm(space::Space, a::AlternatingForm)
    a.degree == 2 || throw(ArgumentError("Only a form of degree 2 is a bilinear form."))
    return BilinearForm(space, to_skew_matrix(a.components, dimensions(space)))
end
"""
    inner_product(α::AlternatingForm, β::AlternatingForm)

`⟨α, β⟩`, the inner product of the k-vectors of both forms. For `dxⁱ ∧ dxʲ ∧ …` in a Euclidean basis it is 1.
"""
inner_product(a::AlternatingForm, b::AlternatingForm) = (same_degree(a, b); evaluate_components(a.components, to_multivector(b)))
"""
    hodge_dual(ω::AlternatingForm)
    hodge_dual(ω::DifferentialForm)

The form `⋆ω` of degree n - k with `α ∧ ⋆ω = ⟨α, ω⟩ vol` for every α of degree k.
"""
hodge_dual(a::AlternatingForm) = AlternatingForm(hodge_components(a.components), dimension(algebra(a)) - a.degree)

# ----------------------------------------------------------------- operations on components, which may carry derivatives

evaluate_components(components, blade) = esp(reverse(components), blade)
volume_components(ga) = pseudoscalar(ga) * sqrt(abs(det(metric_matrix(ga))))
function inverse_metric_rows(ga)
    m = metric_matrix(ga)
    s = svdvals(m)
    s[end] > 1e-12 * s[1] || throw(ArgumentError("This needs a metric that is not degenerate."))
    i = inv(m)
    return vectors(ga, (i + i') / 2)
end
lower_indices(x) = outermorphism_of(vectors(algebra(x), metric_matrix(algebra(x))), x)
raise_indices(components) = outermorphism_of(inverse_metric_rows(algebra(components)), components)
function hodge_components(components)
    volume = volume_components(algebra(components))
    return elcp(reverse(raise_indices(components)), volume)
end
