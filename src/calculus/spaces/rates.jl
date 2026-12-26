# The derivatives of blades and similitudes in factored form.

"""
    QuadraticSubspaceRate(blade, relative_weight_rate = 0, basis_rate = 0)

The derivative of a blade `w · q_1 ∧ … ∧ q_k` along a curve of blades. The field `relative_weight_rate` is ρ = w'/w, and `basis_rate` is an
n×k matrix N with `Qᵀ N = 0`. The derivative of the blade is `ρ w q_1 ∧ … ∧ q_k + w Σ_j q_1 ∧ … ∧ n_j ∧ … ∧ q_k`.

The part of the given `basis_rate` inside the span is a change of volume or of basis; the change of volume is added to ρ. Rates of the same
blade can be added and multiplied by numbers. `norm`, `inner_product`, [`rate_coordinates`](@ref), [`move`](@ref) and `Multivector(rate)`
are defined.
"""
struct QuadraticSubspaceRate{B<:Subspace}
    subspace::B
    relative_weight_rate::Float64
    basis_rate::Matrix{Float64}
    global subspace_rate(a::B, rho, n) where {B<:Subspace} = new{B}(a, rho, n)   # for a rate with Qᵀ N = 0
end
function QuadraticSubspaceRate(a::Subspace, rho::Real = 0.0, n::AbstractMatrix{<:Real} = zeros(size(basis_matrix(a))))
    q = basis_matrix(a)
    size(n) == size(q) || throw(DimensionMismatch("Expected a basis rate of size $(size(q)), got $(size(n))."))
    inside = q' * n
    return subspace_rate(a, rho + tr(inside), n - q * inside)
end

"""
    QuadraticSimilitudeRate(similitude, relative_scale_rate = 0, bivector_rate = 0)

The derivative of a similitude `S = s·R` along a curve of similitudes: `S' = (σ + W M) S`. The field `relative_scale_rate` is σ = s'/s, and
`bivector_rate` the skew-symmetric coefficient matrix W of the angular velocity. M is the metric matrix.

Rates of the same similitude can be added and multiplied by numbers. `norm`, `inner_product`, [`rate_coordinates`](@ref), [`move`](@ref) and
[`similarity_matrix_rate`](@ref) are defined.
"""
struct QuadraticSimilitudeRate{F<:Similitude}
    similitude::F
    relative_scale_rate::Float64
    bivector_rate::Matrix{Float64}
    global similitude_rate(f::F, sigma, w) where {F<:Similitude} = new{F}(f, sigma, w)
end
function QuadraticSimilitudeRate(f::Similitude, sigma::Real = 0.0, w = zeros(space_dimensions(f), space_dimensions(f)))
    m = w isa Bivector ? coefficients_matrix(w) : Matrix{Float64}(w)
    n = space_dimensions(f)
    size(m) == (n, n) || throw(DimensionMismatch("Expected a matrix of size $((n, n)), got $(size(m))."))
    maximum(abs, m + m'; init = 0.0) <= 1e-9 * maximum(abs, m; init = 0.0) || throw(ArgumentError("The bivector rate must be skew-symmetric."))
    return similitude_rate(f, sigma, skew(m))
end

"""The derivative of `get_similarity_matrix(S)` for a [`QuadraticSimilitudeRate`](@ref)."""
function similarity_matrix_rate(r::QuadraticSimilitudeRate)
    s = get_similarity_matrix(r.similitude)
    return r.relative_scale_rate * s + r.bivector_rate * (metric_matrix(base_space(r.similitude)) * s)
end
NuGA.bivector(r::QuadraticSimilitudeRate) = bivector(base_space(r.similitude), r.bivector_rate)

const FactoredRate = Union{QuadraticSubspaceRate,QuadraticSimilitudeRate}
point(r::QuadraticSubspaceRate) = r.subspace
point(r::QuadraticSimilitudeRate) = r.similitude
number_part(r::QuadraticSubspaceRate) = r.relative_weight_rate
number_part(r::QuadraticSimilitudeRate) = r.relative_scale_rate
matrix_part(r::QuadraticSubspaceRate) = r.basis_rate
matrix_part(r::QuadraticSimilitudeRate) = r.bivector_rate
at_point(r::QuadraticSubspaceRate, x, n) = subspace_rate(r.subspace, x, n)
at_point(r::QuadraticSimilitudeRate, x, n) = similitude_rate(r.similitude, x, n)
same_point(r, s) = point(r) === point(s) || throw(ArgumentError("The rates belong to different points."))
Base.:+(r::R, s::R) where {R<:FactoredRate} = (same_point(r, s); at_point(r, number_part(r) + number_part(s), matrix_part(r) + matrix_part(s)))
Base.:-(r::R, s::R) where {R<:FactoredRate} = r + (-s)
Base.:-(r::FactoredRate) = r * -1.0
Base.:*(r::FactoredRate, x::Real) = at_point(r, number_part(r) * x, matrix_part(r) * x)
Base.:*(x::Real, r::FactoredRate) = r * x
Base.:/(r::FactoredRate, x::Real) = at_point(r, number_part(r) / x, matrix_part(r) / x)
pair_factor(::QuadraticSubspaceRate) = 1.0
pair_factor(::QuadraticSimilitudeRate) = 0.5   # each coefficient of a skew-symmetric matrix occurs twice
inner_product(r::R, s::R) where {R<:FactoredRate} = (same_point(r, s); number_part(r) * number_part(s) + pair_factor(r) * dot(matrix_part(r), matrix_part(s)))
LinearAlgebra.norm(r::FactoredRate) = hypot(number_part(r), sqrt(pair_factor(r)) * norm(matrix_part(r)))
Base.show(io::IO, r::FactoredRate) = print(io, nameof(typeof(r)), @sprintf("(%g, |matrix| = %g)", number_part(r), norm(matrix_part(r))))

# The turned basis and its velocity after the time t on the standard curve
function turned_basis(r::QuadraticSubspaceRate, t)
    f = svd(r.basis_rate)
    start = basis_matrix(r.subspace) * f.V
    return (start .* cos.(f.S * t)' + f.U .* sin.(f.S * t)') * f.Vt, (f.U .* (f.S .* cos.(f.S * t))' - start .* (f.S .* sin.(f.S * t))') * f.Vt
end
"""
    move(rate, t)

The blade or the similitude after the time t on the standard curve with this rate: a uniform turn of the subspace with an exponential weight,
or `exp(t(σ + W M)) S`.
"""
function move(r::QuadraticSubspaceRate, t::Real)
    a = r.subspace
    w = weight(a) * exp(r.relative_weight_rate * t)
    isempty(r.basis_rate) && return with_weight(a, w)
    return subspace(base_space(a), turned_basis(r, t)[1], w)
end
move(r::QuadraticSimilitudeRate, t::Real) = (s = base_space(r.similitude);
    compose(similitude_from_bivector(s, bivector(s, r.bivector_rate * t), exp(r.relative_scale_rate * t)), r.similitude))
function Algebra.Multivector(r::QuadraticSubspaceRate)
    a = r.subspace
    ga = GeometricAlgebra(base_space(a))
    q = basis_matrix(a)
    total = blade_from_columns(ga, q, r.relative_weight_rate * weight(a))
    for j in axes(q, 2)
        b = copy(q)
        b[:, j] = r.basis_rate[:, j]
        total += blade_from_columns(ga, b, weight(a))
    end
    return total
end

# An orthonormal basis of the Euclidean complement of the span of orthonormal columns
complement_basis(q::AbstractMatrix) = size(q, 2) == 0 ? eye(size(q, 1)) : Matrix(qr(q).Q * eye(size(q, 1)))[:, size(q, 2)+1:end]
skew_coordinates(w) = [w[i, j] for i in axes(w, 1) for j in i+1:size(w, 1)]
function skew_from_coordinates(c, n)
    length(c) == n * (n - 1) ÷ 2 || throw(DimensionMismatch("Expected $(n * (n - 1) ÷ 2) bivector coordinates, got $(length(c))."))
    m = zeros(n, n)
    for (x, (i, j)) in zip(c, ((i, j) for i in 1:n for j in i+1:n))
        m[i, j], m[j, i] = x, -x
    end
    return m
end
