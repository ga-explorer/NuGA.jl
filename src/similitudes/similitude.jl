# Similitudes: scaled products of reflections (versors).

"""
    Similitude{S}

The map `x ↦ s · H(n₁) H(n₂) … H(n_k) x` of a space of type `S` with the reflections `H(n) x = x − 2 ⟨x, n⟩ n / ⟨n, n⟩`. The last
normal acts first. The normals are stored, not the matrix, so the map is an exact isometry times s for any rounding errors.

Create it with [`similitude`](@ref), [`rotation`](@ref), [`reflection`](@ref), [`similitude_from_isometry_matrix`](@ref) or
`exp(bivector)`. For a similitude `f`: `f(x)` applies it to a vector, a matrix of columns, a blade, a bivector or another
similitude (by conjugation), `f * g` or `f ∘ g` is the composition (g acts first), and `inv(f)` is the inverse.

Aliases: `GrassmannSimilitude`, `EuclideanSimilitude`, `CanonicalSimilitude`, `SylvesterSimilitude`, `WittSimilitude`.
"""
struct Similitude{S<:Space}
    space::S
    normals::Matrix{Float64}        # as given
    scale::Float64
    unit::Matrix{Float64}           # normals scaled by powers of two
    conormals::Matrix{Float64}      # M · unit
    norms_sq::Vector{Float64}       # ⟨unit, unit⟩
end

const GrassmannSimilitude = Similitude{GrassmannSpace}
const EuclideanSimilitude = Similitude{EuclideanQuadraticSpace}
const CanonicalSimilitude = Similitude{CanonicalQuadraticSpace}
const SylvesterSimilitude = Similitude{SylvesterQuadraticSpace}
const WittSimilitude = Similitude{WittQuadraticSpace}

"""
    similitude(space, normals, scale = 1)

The similitude with the given reflection normals: a matrix with one column for each normal, a list of vectors, or one vector.
Raises [`GeometryError`](@ref) for a zero or null normal.
"""
function similitude(s::S, normals, scale::Real = 1.0) where {S<:Space}
    isfinite(scale) || throw(ArgumentError("The scaling factor must be finite."))
    m = normals isa AbstractMatrix || !isempty(normals) ? copy(check_columns(s, normals)) : zeros(dimensions(s), 0)
    unit = scale_normals(m)
    conormals = apply_metric(s, unit)
    norms_sq = [dot2(view(unit, :, r), view(conormals, :, r)) for r in axes(unit, 2)]
    limit = tolerances(s).zero * metric_entry_scale(s)
    for r in axes(unit, 2)
        abs(norms_sq[r]) > limit * sum(abs2, view(unit, :, r)) ||
            throw(GeometryError("Normal vector $r is a null vector. Reflections along null vectors do not exist."))
    end
    return Similitude{S}(s, m, scale, unit, conormals, norms_sq)
end

"""The similitude `x ↦ scale · x`."""
identity_similitude(s::Space, scale::Real = 1.0) = similitude(s, zeros(dimensions(s), 0), scale)

base_space(f::Similitude) = f.space
tolerances(f::Similitude) = tolerances(f.space)
space_dimensions(f::Similitude) = size(f.normals, 1)
Base.length(f::Similitude) = size(f.normals, 2)
Base.broadcastable(f::Similitude) = Ref(f)

"""
    scaling_factor(similitude)

The factor s of a similitude.
"""
scaling_factor(f::Similitude) = f.scale

"""
    reflection_vectors_matrix(similitude)

The normals as columns. Do not modify the result; [`get_reflection_vectors_matrix`](@ref) returns a copy.
"""
reflection_vectors_matrix(f::Similitude) = f.normals
"""Copy of the normals of a similitude, as the columns of a matrix."""
get_reflection_vectors_matrix(f::Similitude) = copy(f.normals)
"""The i-th normal of a similitude."""
get_reflection_vector(f::Similitude, i::Integer) = f.normals[:, i]
"""Number of reflections of a similitude."""
reflection_count(f::Similitude) = length(f)
"""Number of normals with `⟨n, n⟩ < 0`."""
count_negative_norm_reflections(f::Similitude) = count(<(0.0), f.norms_sq)

Base.show(io::IO, f::Similitude) = @printf(io, "%s similitude in %d dimensions with %d reflections and scale %.6g",
                                           nameof(typeof(f.space)), space_dimensions(f), length(f), f.scale)

# ------------------------------------------------------------------------------------------------ predicates

"""True if the number of reflections is even."""
is_proper_rotation(f::Similitude) = iseven(length(f))

"""
    is_in_identity_component(similitude)

True if the isometry part can be deformed to the identity: the numbers of normals with positive and with negative squares are
both even.
"""
is_in_identity_component(f::Similitude) = iseven(length(f)) && iseven(count_negative_norm_reflections(f))
"""True if the scale is positive and the isometry is in the identity component."""
is_scaled_rotation(f::Similitude) = f.scale > 0.0 && is_in_identity_component(f)
"""True if the scale is 1 and the isometry is in the identity component."""
is_rotation(f::Similitude) = abs(f.scale - 1.0) <= tolerances(f).zero && is_in_identity_component(f)

"""
    has_bivector_logarithm(similitude)

True if the isometry part is the exponential of a bivector. In an indefinite metric this fails for some maps of the identity
component.
"""
function has_bivector_logarithm(f::Similitude)
    is_scaled_rotation(f) || return false
    is_definite(f.space) && return true
    r = get_isometry_matrix(f)
    try
        return norm(exp_of_isometry_generator(f.space, get_logarithm_matrix(f)) - r) <= tolerances(f).geometric * max(1.0, norm(r))
    catch e
        e isa Union{GeometryError,ArgumentError,SingularException} || rethrow()
        return false
    end
end

# ------------------------------------------------------------------------------------------------- mapping

"""
    map_vector(f, v)

Image of a vector, also written `f(v)`. The rounding errors of the reflections are compensated.
"""
map_vector(f::Similitude, v) = apply_versor(check_vector(f.space, v), f.unit, f.conormals, f.norms_sq, f.scale)

"""
    map_column_vectors(f, X)

Images of the columns of a matrix, also written `f(X)`.
"""
map_column_vectors(f::Similitude, x) =
    map_columns(check_columns(f.space, x), f.unit, f.conormals, f.norms_sq, f.scale)

apply_isometry(f::Similitude, x::Mat) = map_columns(x, f.unit, f.conormals, f.norms_sq, 1.0)

"""Matrix of the isometry part `H(n₁) … H(n_k)`."""
get_isometry_matrix(f::Similitude) = apply_isometry(f, eye(space_dimensions(f)))
"""Matrix of the map, including the scale."""
get_similarity_matrix(f::Similitude) = f.scale * get_isometry_matrix(f)
Base.Matrix(f::Similitude) = get_similarity_matrix(f)

"""
    map_subspace(f, blade)

Image of a blade, also written `f(blade)`. The weight changes by `s^k`.
"""
function map_subspace(f::Similitude, a::Subspace)
    check_same_metric(f, a)
    grade(a) > 0 && f.scale == 0.0 && return scalar_zero(a.space)
    return blade_from_image(a.space, map_column_vectors(f, a.basis), a.weight, 0.0)
end

"""Image of a bivector, also written `f(bivector)`."""
function map_bivector(f::Similitude, b::Bivector)
    check_same_metric(f, b)
    return new_bivector(b.space, map_bivector_matrix(b.coefficients, f.unit, f.conormals, f.norms_sq, f.scale))
end

"""The conjugate `f g f⁻¹` of a similitude, also written `f(g)`."""
function map_similitude(f::Similitude, g::Similitude)
    check_same_metric(f, g)
    need_scale(f)
    return similitude(g.space, apply_isometry(f, g.normals), g.scale)
end

(f::Similitude)(v::AbstractVector{<:Real}) = map_vector(f, v)
(f::Similitude)(x::AbstractMatrix{<:Real}) = map_column_vectors(f, x)
(f::Similitude)(a::Subspace) = map_subspace(f, a)
(f::Similitude)(b::Bivector) = map_bivector(f, b)
(f::Similitude)(g::Similitude) = map_similitude(f, g)
map_using(a::Subspace, f::Similitude) = map_subspace(f, a)
map_using(b::Bivector, f::Similitude) = map_bivector(f, b)

need_scale(f::Similitude) = f.scale != 0.0 || throw(GeometryError("A similitude with the scale 0 has no inverse."))

"""
    compose(f, g)

The similitude `x ↦ f(g(x))`, also written `f * g` or `f ∘ g`.
"""
function compose(f::Similitude, g::Similitude)
    check_same_metric(f, g)
    return similitude(f.space, [f.normals g.normals], f.scale * g.scale)
end
Base.:*(f::Similitude, g::Similitude) = compose(f, g)
Base.:∘(f::Similitude, g::Similitude) = compose(f, g)

"""
    get_inverse(similitude)

The inverse map. Also written `inv(f)`.
"""
function get_inverse(f::Similitude)
    need_scale(f)
    return similitude(f.space, f.normals[:, end:-1:1], 1.0 / f.scale)
end
Base.inv(f::Similitude) = get_inverse(f)
Base.:/(f::Similitude, g::Similitude) = f * inv(g)

"""The same isometry with another scale."""
with_scaling_factor(f::Similitude, scale::Real) = similitude(f.space, f.normals, scale)
"""The same map with normals of the square 1 or -1."""
normalize_reflections(f::Similitude) = similitude(f.space, f.unit ./ sqrt.(abs.(f.norms_sq))', f.scale)

"""Hyperplane of the i-th reflection as a blade."""
get_reflection_hyperplane(f::Similitude, i::Integer) = ga_undual(vector(f.space, f.normals[:, i]))
"""Hyperplanes of all reflections as blades."""
get_reflection_hyperplanes(f::Similitude) = [get_reflection_hyperplane(f, i) for i in 1:length(f)]

reflect_in_hyperplane(f::Similitude, normal) = map_similitude(similitude(f.space, normal), f)
function reflect_in_subspace(f::Similitude, mirror::Subspace)
    check_same_metric(f, mirror)
    is_null(mirror) && throw(GeometryError("The reflection in a null subspace is not an isometry."))
    return similitude(f.space, reflect_column_vectors(mirror, f.normals), f.scale)
end

# ------------------------------------------------------------------------------------------------ logarithm

"""
    get_logarithm_matrix(similitude)

The generator L with `exp(L)` equal to the isometry part. The scale must be positive and the isometry in the identity
component.
"""
function get_logarithm_matrix(f::Similitude)
    is_scaled_rotation(f) || throw(GeometryError(
        "A bivector logarithm needs a positive scale and an isometry in the identity component."))
    return bivector_isometry_generator_matrix_from_rotor_matrix(f.space, get_isometry_matrix(f))
end

"""
    get_logarithm_bivector(similitude)

The bivector B with `exp(B)` equal to the isometry part. Also written `log(f)`.
"""
get_logarithm_bivector(f::Similitude) = bivector_from_isometry_generator_matrix(f.space, get_logarithm_matrix(f))
Base.log(f::Similitude) = get_logarithm_bivector(f)

# Two similitudes are the same map if their matrices agree; their lists of reflections can differ.
Base.isapprox(a::Similitude, b::Similitude; kwargs...) = isapprox(get_similarity_matrix(a), get_similarity_matrix(b); kwargs...)

"""
    get_primary_rotation_angle(similitude)

Largest rotation angle in [0, π] of a rotation with a Euclidean metric; NaN for an odd number of reflections.
"""
function get_primary_rotation_angle(f::Similitude)
    is_euclidean(f.space) || throw(ArgumentError("The rotation angle needs a Euclidean metric."))
    is_proper_rotation(f) || return NaN
    d = OrthogonalMatrixDecomposition(get_isometry_matrix(f))
    return maximum(plane_angle, d.planes; init = 0.0)
end

# -------------------------------------------------------------------------------------------- eigenstructure

get_standard_eigenspaces(f::Similitude) = get_standard_eigenspaces(f.space, get_isometry_matrix(f))
get_generalized_eigenspaces(f::Similitude) = get_generalized_eigenspaces(f.space, get_isometry_matrix(f))

"""Blades of grade 1 that the isometry maps to multiples of themselves, one for each independent real eigenvector."""
function get_invariant_vector_subspaces(f::Similitude)
    result = Subspace{typeof(f.space)}[]
    for (l, a) in get_standard_eigenspaces(f)
        imag(l) == 0.0 && append!(result, [new_blade(f.space, a.basis[:, j:j], 1.0) for j in 1:grade(a)])
    end
    return result
end

"""Blades of grade 2 that the isometry turns inside themselves, one for each pair of complex eigenvalues."""
function get_invariant_bivector_subspaces(f::Similitude)
    r = get_isometry_matrix(f)
    result = Subspace{typeof(f.space)}[]
    for (l, a) in get_standard_eigenspaces(f)
        imag(l) == 0.0 || append!(result, [new_blade(f.space, p, 1.0) for p in invariant_planes(r, a.basis, tolerances(f))])
    end
    return result
end

# Split an eigenspace of a complex pair into planes span(x, A x)
function invariant_planes(r::Mat, basis::Mat, t::Tolerances)
    planes = Matrix{Float64}[]
    fail() = throw(GeometryError("The eigenspace does not split into invariant planes."))
    iseven(size(basis, 2)) || fail()
    while size(basis, 2) > 0
        if size(basis, 2) == 2
            push!(planes, basis)
            break
        end
        x = basis[:, 1]
        p = orthonormalize_columns([x r*x])
        rp = r * p
        norm(rp - p * (p' * rp)) <= t.geometric * norm(rp) || fail()
        push!(planes, p)
        basis = orthonormal_columns(basis - p * (p' * basis), 1e-8)
    end
    return planes
end

"""
    get_eigenvectors(similitude) -> Vector{Pair{ComplexF64, Vector{ComplexF64}}}

Eigenvalues and Euclidean unit eigenvectors of the isometry part. Complex eigenvalues are listed as conjugate pairs.
"""
function get_eigenvectors(f::Similitude)
    r = get_isometry_matrix(f)
    result = Pair{ComplexF64,Vector{ComplexF64}}[]
    for (l, a) in get_standard_eigenspaces(f)
        if imag(l) == 0.0
            append!(result, [l => complex(v) for v in a])
            continue
        end
        for p in invariant_planes(r, a.basis, tolerances(f))
            e = eigen(p' * r * p)
            append!(result, [complex(e.values[i]) => normalize(p * complex(e.vectors[:, i])) for i in (2, 1)])
        end
    end
    return result
end

"""
    is_invariant_subspace(similitude, blade)

True if the similitude maps the subspace of a blade to itself.
"""
function is_invariant_subspace(f::Similitude, a::Subspace)
    check_same_metric(f, a)
    q = a.basis
    m = apply_isometry(f, q)
    return norm(m - q * (q' * m)) <= tolerances(f).geometric * norm(m)
end
