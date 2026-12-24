# Frames of vectors, and the subspace of a blade.

"""
    VectorFrame(vectors)
    VectorFrame(ga, M)

An ordered list of vectors, or of the columns of a matrix. A frame has a length, can be indexed and iterated.
"""
struct VectorFrame
    algebra::GeometricAlgebra
    vectors::Vector{Multivector}
    function VectorFrame(vs)
        list = collect(Multivector, vs)
        isempty(list) && throw(ArgumentError("A frame needs at least one vector."))
        all(v -> v.algebra == list[1].algebra && is_k_vector(v, 1), list) ||
            throw(ArgumentError("A frame consists of vectors of one algebra."))
        return new(list[1].algebra, list)
    end
end
VectorFrame(ga, m::AbstractMatrix{<:Real}) = VectorFrame(vectors(ga, m))

"""
    basis_frame(ga, n = nothing)

The [`VectorFrame`](@ref) of the first n basis vectors.
"""
basis_frame(ga, n::Union{Nothing,Integer} = nothing) = VectorFrame([blade_term(ga, i) for i in 1:basis_count(as_algebra(ga), n)])

Base.length(f::VectorFrame) = length(f.vectors)
Base.getindex(f::VectorFrame, i::Integer) = f.vectors[i]
Base.iterate(f::VectorFrame, i...) = iterate(f.vectors, i...)
Base.eltype(::Type{VectorFrame}) = Multivector
algebra(f::VectorFrame) = f.algebra

"""
    to_matrix(frame, n = nothing)

The vectors of a frame as the columns of a matrix.
"""
function to_matrix(f::VectorFrame, n::Union{Nothing,Integer} = nothing)
    n = something(n, dimension(f.algebra), maximum(span_dimension, f.vectors))
    return reduce(hcat, [to_vector(v, n) for v in f.vectors])
end
Base.Matrix(f::VectorFrame) = to_matrix(f)

"""
    get_metric_gram_matrix(frame)

The inner products of the vectors in the metric of the algebra.
"""
function get_metric_gram_matrix(f::VectorFrame)
    b = to_matrix(f)
    g = b' * metric_matrix(f.algebra, size(b, 1)) * b
    return 0.5 .* (g .+ g')
end

"""The matrix of the Euclidean angles between the vectors of a frame."""
function euclidean_angles(f::VectorFrame)
    q = to_matrix(f)
    q ./= sqrt.(sum(abs2, q; dims = 1))
    # The formula 2 atan(|a − b|, |a + b|) keeps small angles accurate.
    return [2atan(norm(q[:, i] - q[:, j]), norm(q[:, i] + q[:, j])) for i in axes(q, 2), j in axes(q, 2)]
end

"""
    is_orthonormal(frame, tolerance = 1e-10)

True if the vectors are orthogonal and square to ±1 in the metric.
"""
is_orthonormal(f::VectorFrame, tolerance::Real = 1e-10) = NuGA.max_abs(abs.(get_metric_gram_matrix(f)) - I) <= tolerance

"""The outer product of the vectors of a frame; zero if they are dependent."""
get_blade(f::VectorFrame) = outer_product(f.algebra, f.vectors)

"""
    get_reciprocal_frame(frame)

The vectors `fⁱ` in the span of the frame with `fⁱ · f_j = δᵢⱼ`.
"""
function get_reciprocal_frame(f::VectorFrame)
    b = to_matrix(f)
    m = metric_matrix(f.algebra, size(b, 1))
    function inverse_gram_product(q)
        λ, v = NuGA.eigh(q' * m * q)
        size = max(NuGA.max_abs(m), NuGA.max_abs(λ))
        return minimum(abs, λ) > 1e-12size ? ((q * v) ./ λ') * v' : nothing
    end
    x = Kernels.reciprocal_frame(b, 1e-12, inverse_gram_product)
    x === nothing && throw(GeometryError("The frame is dependent or spans a degenerate subspace."))
    return VectorFrame(f.algebra, x)
end

"""
    rotors_to(frame, target)

The rotors that take an orthonormal frame to another one, vector by vector; see [`from_frames`](@ref).
"""
rotors_to(f::VectorFrame, target::VectorFrame) = from_frames(Rotor, f.vectors, target.vectors)
"""True if the outer products of two frames of the whole space have the same orientation."""
has_same_handedness(f::VectorFrame, g::VectorFrame) = det(to_matrix(f)) * det(to_matrix(g)) > 0.0
"""The [`Outermorphism`](@ref) that takes `e_i` to the i-th vector of a frame."""
to_outermorphism(f::VectorFrame) = Outermorphism(f.algebra, to_matrix(f))

"""
    GramSchmidtFrame(frame)

The Euclidean orthonormal frame `unit_directions` of a list of vectors, by a QR factorization with a positive diagonal.
`direction_norms[i]` is the length of the part of the vector i that is orthogonal to the vectors before it. If the vectors are the
derivatives of a curve, the ratios of consecutive norms are the [`curvatures`](@ref) of the curve.
"""
struct GramSchmidtFrame
    unit_directions::VectorFrame
    direction_norms::Vector{Float64}
end
function GramSchmidtFrame(f::VectorFrame)
    q, r = NuGA.positive_qr(to_matrix(f, max(length(f), maximum(span_dimension, f.vectors))))
    return GramSchmidtFrame(VectorFrame(f.algebra, q), diag(r))
end
GramSchmidtFrame(vs) = GramSchmidtFrame(VectorFrame(vs))
"""The [`GramSchmidtFrame`](@ref) of a frame."""
gram_schmidt(f::VectorFrame) = GramSchmidtFrame(f)

"""The orthogonal vectors of a [`GramSchmidtFrame`](@ref), with their lengths."""
directions(g::GramSchmidtFrame) = g.unit_directions.vectors .* g.direction_norms
"""The ratios `|d_{i+1}| / |d_i|` of the lengths of a [`GramSchmidtFrame`](@ref)."""
curvatures(g::GramSchmidtFrame) = g.direction_norms[2:end] ./ g.direction_norms[1:end-1]
"""The blades `κᵢ uᵢ ∧ uᵢ₊₁` of a [`GramSchmidtFrame`](@ref)."""
darboux_blades(g::GramSchmidtFrame) =
    [op(g.unit_directions[i], g.unit_directions[i+1]) * k for (i, k) in enumerate(curvatures(g))]
"""The sum of the [`darboux_blades`](@ref)."""
darboux_bivector(g::GramSchmidtFrame) = sum(darboux_blades(g); init = zero_multivector(g.unit_directions.algebra))

"""
    BladeSubspace(A)

The subspace of a blade A that is not null, with the operations of the metric of the algebra: [`project`](@ref),
[`reject`](@ref), [`reflect`](@ref), [`versor_product`](@ref), [`complement`](@ref) and `contains`.
"""
struct BladeSubspace
    algebra::GeometricAlgebra
    blade::Multivector
    inverse::Multivector
    grade::Int
end
function BladeSubspace(a::Multivector)
    is_k_vector(a) && !is_zero(a) || throw(ArgumentError("A subspace needs a blade that is not zero."))
    abs(norm_squared(a)) > 1e-14enorm_squared(a) ||
        throw(GeometryError("The blade is null, so it has no inverse and no orthogonal projection."))
    return BladeSubspace(a.algebra, a, versor_inverse(a), grades(a)[1])
end
grade(s::BladeSubspace) = s.grade

"""
    project(subspace, X)

`(X ⌋ A⁻¹) ⌋ A`.
"""
project(s::BladeSubspace, x::Multivector) = lcp(lcp(x, s.inverse), s.blade)
"""
    reject(subspace, X)

`X − project(subspace, X)`.
"""
reject(s::BladeSubspace, x::Multivector) = x - project(s, x)
"""
    reflect(subspace, X)

`(−1)^(x(a+1)) A X A⁻¹` for each grade x: the reflection in the subspace, which keeps its vectors.
"""
reflect(s::BladeSubspace, x::Multivector) = gp(gp(s.blade, iseven(s.grade) ? grade_involution(x) : x), s.inverse)
"""
    versor_product(subspace, X)

`A X̂ A⁻¹`.
"""
versor_product(s::BladeSubspace, x::Multivector) = gp(gp(s.blade, grade_involution(x)), s.inverse)
"""
    complement(subspace, X)

`X ⌋ A`.
"""
complement(s::BladeSubspace, x::Multivector) = lcp(x, s.blade)
"""
    contains(subspace, X, tolerance = 1e-10)

True if X lies in the algebra of the subspace, to a tolerance relative to the size of X.
"""
Base.contains(s::BladeSubspace, x::Multivector, tolerance::Real = 1e-10) = enorm(reject(s, x)) <= tolerance * enorm(x)
