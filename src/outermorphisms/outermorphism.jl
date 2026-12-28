# The outermorphism of a linear map between two quadratic spaces.

const MAX_COMPOUND_ENTRIES = 4_000_000

# Results that several functions need. They are computed once.
mutable struct MapCache
    svd::Union{Nothing,SVD{Float64,Float64,Matrix{Float64},Vector{Float64}}}
    rank::Int
    determinant::Union{Nothing,DeterminantData}
    same_metric::Union{Nothing,Bool}
    is_isometry::Union{Nothing,Bool}
    factor::Union{Missing,Nothing,Float64}
    principal::Any
    factors::Any
    MapCache() = new(nothing, -1, nothing, nothing, nothing, missing, nothing, nothing)
end

"""
    Outermorphism(input_space, output_space, A; inverse = nothing)
    Outermorphism(space, A; inverse = nothing)

The extension `f(a ∧ b) = f(a) ∧ f(b)` of the linear map `x -> A x` from the input space to the output space.

A is an m×n matrix, where m is the dimension of the output space and n the one of the input space. The object cannot be changed. `f(x)` maps a
vector, a matrix of column vectors, a [`Subspace`](@ref), a [`Bivector`](@ref), a multivector or a tangent, and `g ∘ f` or `g * f` is the map
"first f, then g". Other operators: `inv(f)`, `transpose(f)`, `f'` (the [`adjoint`](@ref) of the two metrics), and `f^k` for a map of a space to
itself.

A blade whose image has a smaller dimension maps to the zero blade. If A has full column rank, no blade maps to zero.

`inverse` is the matrix A⁻¹ if it is known. The factories give it for reflections, similitudes and similar maps, so that these count as
invertible however badly their matrix is scaled.
"""
struct Outermorphism{S<:Space,T<:Space}
    input_space::S
    output_space::T
    matrix::Matrix{Float64}
    known_inverse::Union{Nothing,Matrix{Float64}}
    cache::MapCache
    function Outermorphism(input::S, output::T, a::AbstractMatrix{<:Real}; inverse = nothing) where {S<:Space,T<:Space}
        m, n = dimensions(output), dimensions(input)
        size(a) == (m, n) || throw(DimensionMismatch(
            "The matrix needs the size $m×$n, one row for each output dimension and one column for each input dimension."))
        all(isfinite, a) || throw(ArgumentError("The matrix must be finite."))
        inverse === nothing || size(inverse) == size(a) == (n, m) ||
            throw(DimensionMismatch("Only a square matrix has an inverse, and the inverse has the same size."))
        return new{S,T}(input, output, a, inverse, MapCache())
    end
end
Outermorphism(space::Space, a::AbstractMatrix{<:Real}; inverse = nothing) = Outermorphism(space, space, a; inverse)

"""The space of the vectors that a map takes."""
input_space(f::Outermorphism) = f.input_space
"""The space of the images of a map."""
output_space(f::Outermorphism) = f.output_space
"""
    map_matrix(f)

The matrix A of a map `x -> A x`. Do not modify the result; `Matrix(f)` returns a copy.
"""
map_matrix(f::Outermorphism) = f.matrix
Base.Matrix(f::Outermorphism) = copy(f.matrix)
Base.size(f::Outermorphism) = size(f.matrix)
Base.size(f::Outermorphism, i::Integer) = size(f.matrix, i)
Base.broadcastable(f::Outermorphism) = Ref(f)
Base.show(io::IO, f::Outermorphism) =
    print(io, "Outermorphism(", nameof(typeof(f.input_space)), "(", size(f, 2), ") -> ", nameof(typeof(f.output_space)), "(", size(f, 1), "))")

# Whether two spaces, possibly of different types, have the same dimension and metric matrix
function same_metric(a::Space, b::Space)
    a === b && return true
    dimensions(a) == dimensions(b) || return false
    m, k = metric_matrix(a), metric_matrix(b)
    return maximum(abs, m - k) <= tolerances(a).equivalence * max(maximum(abs, m), maximum(abs, k))
end
require_same_metric(a::Space, b::Space) =
    same_metric(a, b) || throw(ArgumentError("The two spaces need the same dimension and the same metric matrix."))
between(space::Space, ::Nothing) = space
between(space::Space, output::Space) = (require_same_metric(space, output); output)

# --------------------------------------------------------------------------------------------------- images of blades

# The columns in the order of a factorization with column pivoting. A column is negated if this keeps the orientation.
function pivoted_columns(a::Matrix{Float64})
    a, rest, k = copy(a), a / maximum(abs, a), size(a, 2)
    for i in 1:k
        j = i - 1 + argmax([norm(@view rest[:, l]) for l in i:k])
        if j != i
            a[:, [i, j]], rest[:, [i, j]] = a[:, [j, i]], rest[:, [j, i]]
            a[:, j] *= -1
            rest[:, j] *= -1
        end
        len = norm(@view rest[:, i])
        if len > 0
            u = rest[:, i] / len
            rest -= u * (u' * rest)
        end
    end
    return a
end

# The exact result does not depend on the order of the rows. With the largest rows first, the factorization stays accurate if the rows have
# very different sizes.
function sorted_image(mapped::Matrix{Float64}, weight::Real, limit::Real)
    k = size(mapped, 2)
    k > size(mapped, 1) && return nothing
    order = sortperm([maximum(abs, r) for r in eachrow(mapped)]; rev = true)
    q, r = NuGA.positive_qr(mapped[order, :])
    d = diag(r)
    all(>(limit), d) || return nothing
    basis = similar(q)
    basis[order, :] = q
    return basis, value(foldl(*, d; init = DeterminantData(1.0)) * Float64(weight))
end

# The blade `weight · (A q₁) ∧ … ∧ (A q_k)` for orthonormal columns q. Lengths up to `limit` count as zero.
function blade_image(space::Space, a::Matrix{Float64}, basis::Matrix{Float64}, weight::Real, limit::Real)
    k = size(basis, 2)
    k == 0 && return scalar(space, weight)
    k > size(a, 1) && return scalar_zero(space)
    if limit == 0.0 && k > 1
        sizes = [maximum(abs, c) for c in eachcol(a)]
        if 0.0 < 100 * minimum(sizes) < maximum(sizes)
            # The columns of A have very different sizes, so the vectors A q can be nearly parallel to the largest one. A second basis of the
            # blade with the sizes in it keeps the small ones. Powers of 2 are exact.
            scale = [ldexp(1.0, last(frexp(s))) for s in sizes]
            scaled = sorted_image(pivoted_columns(scale .* basis), weight, 0.0)
            if scaled !== nothing && isfinite(scaled[2]) && scaled[2] != 0
                (basis, weight), a = scaled, a ./ scale'
            end
        end
    end
    mapped = a * basis
    all(isfinite, mapped) || throw(ArgumentError("The image of the blade is not finite."))
    result = sorted_image(mapped, weight, limit)
    result === nothing && return scalar_zero(space)
    isfinite(result[2]) || throw(GeometryError("The weight of the blade exceeds the range of Float64."))
    return subspace(space, result[1], result[2]; assume_orthonormal = true)
end

# (B, r, c) with A = 2^r B 2^c for the integers r of the rows and c of the columns, so that B has entries up to 1
function equilibrated(a::Matrix{Float64})
    power(x) = last(frexp(maximum(abs, x)))
    r = [power(x) for x in eachrow(a)]
    b = ldexp.(a, -r)
    c = [power(x) for x in eachcol(b)]
    return ldexp.(b, -c'), r, c
end

# (T, T⁻¹) for coordinates in which the metric is diagonal with first the entries 1, then −1, then 0
function canonical_coordinates(space::Space)
    one = eye(dimensions(space))
    order = sortperm([e > 0 ? 0 : e < 0 ? 1 : 2 for e in get_metric_matrix_diagonal(canonical_space(space))])
    return map_to_canonical(space, one)[order, :], map_from_canonical(space, one)[:, order]
end
function orthonormal_coordinates(space::Space)
    is_positive_definite(space) || throw(ArgumentError(
        "This needs positive definite metrics in both spaces. In PGA it exists for the linear part of an affine map."))
    return canonical_coordinates(space)
end

# --------------------------------------------------------------------------------------------------------- factories

"""
    from_images(Outermorphism, input_space, images, output_space = input_space)

The map that takes the basis vector i to `images[i]`, for a list of vectors.
"""
from_images(::Type{Outermorphism}, input::Space, images, output::Space = input) = Outermorphism(input, output, reduce(hcat, images))

"""
    from_frames(Outermorphism, input_space, input_frame, output_frame, output_space = input_space)

The map that takes the columns of one matrix to those of another one, in the sense of least squares. If the input vectors do not span the
space, the directions orthogonal to them (Euclidean) map to 0.
"""
function from_frames(::Type{Outermorphism}, input::Space, input_frame, output_frame, output::Space = input)
    x, y = as_matrix(input_frame), as_matrix(output_frame)
    size(x, 2) == size(y, 2) || throw(DimensionMismatch("The two frames need the same number of vectors."))
    return Outermorphism(input, output, y * pinv(x; rtol = tolerances(input).rank))
end

"""
    identity_outermorphism(space, output_space = space)

The identity, also between two types of spaces with the same metric matrix.
"""
identity_outermorphism(space::Space, output = nothing) = scaling_outermorphism(space, 1.0, output)

"""
    scaling_outermorphism(space, factor, output_space = space)

The map `x -> factor · x`. A blade of grade k is multiplied by `factor^k`.
"""
function scaling_outermorphism(space::Space, factor::Real, output = nothing)
    one = eye(dimensions(space))
    return Outermorphism(space, between(space, output), factor * one; inverse = factor == 0 ? nothing : one / factor)
end

"""
    coordinate_selection(input_space, indices, output_space)

The output coordinate i is the input coordinate `indices[i]`.
"""
function coordinate_selection(input::Space, indices, output::Space)
    m, n = dimensions(output), dimensions(input)
    length(indices) == m || throw(DimensionMismatch("Expected one index for each output dimension."))
    return Outermorphism(input, output, eye(n)[collect(Int, indices), :])
end

"""
    coordinate_embedding(input_space, indices, output_space)

The input coordinate i becomes the output coordinate `indices[i]`. The other ones are 0.
"""
function coordinate_embedding(input::Space, indices, output::Space)
    length(indices) == dimensions(input) && allunique(indices) ||
        throw(DimensionMismatch("Expected a different index for each input dimension."))
    return Outermorphism(input, output, eye(dimensions(output))[:, collect(Int, indices)])
end

"""
    from_similitude(Outermorphism, f, output_space = base_space(f))

The matrix `s·R` of a similitude as an outermorphism.
"""
from_similitude(::Type{Outermorphism}, f::Similitude, output = nothing) =
    Outermorphism(base_space(f), between(base_space(f), output), get_similarity_matrix(f);
                  inverse = scaling_factor(f) == 0 ? nothing : get_similarity_matrix(get_inverse(f)))

"""
    from_bivector(Outermorphism, B)

The skew-adjoint operator `x -> B·x` of a bivector. `from_bivector(OuterDerivation, B)` generates the rotation of the bivector.
"""
from_bivector(::Type{Outermorphism}, b::Bivector) = Outermorphism(base_space(b), generator_matrix(b))

"""
    subspace_embedding(blade)

An isometry from a small [`CanonicalQuadraticSpace`](@ref) whose image is a given subspace.

The small space has the dimension and the signature of the subspace, and its pseudoscalar maps to a positive multiple of the blade. In a positive
definite subspace the matrix is `Q L⁻ᵀ` for the stored basis Q and the Cholesky factor L of `Qᵀ M Q`.
"""
function subspace_embedding(a::Subspace)
    space, q = base_space(a), basis_matrix(a)
    k = size(q, 2)
    k == 0 && throw(ArgumentError("A scalar spans no subspace."))
    g = Symmetric(q' * get_metric_weighted_column_vectors(space, q))
    limit = tolerances(space).rank * metric_entry_scale(space)
    values, vectors = eigen(g)
    if values[1] > limit
        eta, basis = ones(k), q / cholesky(g).U
    else
        signs = [abs(v) <= limit ? 0.0 : sign(v) for v in values]
        order = sortperm([s > 0 ? 0 : s < 0 ? 1 : 2 for s in signs])
        units = [s == 0 ? 1.0 : sqrt(abs(v)) for (s, v) in zip(signs, values)]
        eta, turn = signs[order], vectors[:, order]
        det(turn) < 0 && (turn[:, end] *= -1)
        basis = q * (turn ./ units[order]')
    end
    weight(a) < 0 && (basis[:, end] *= -1)
    return Outermorphism(CanonicalQuadraticSpace(eta), space, basis)
end

"""
    direct_sum(maps, input_space = nothing, output_space = nothing)

The map `(x₁, x₂, …) -> (f₁(x₁), f₂(x₂), …)`, whose matrix has the matrices of the maps as blocks.

The spaces must have the metrics of the maps as blocks. Without spaces, all maps must be between Euclidean spaces.
"""
function direct_sum(maps::AbstractVector{<:Outermorphism}, input = nothing, output = nothing)
    isempty(maps) && throw(ArgumentError("Expected at least one map."))
    blocks(matrices) = Matrix{Float64}(cat(matrices...; dims = (1, 2)))
    function join_spaces(space, parts)
        if space === nothing
            all(p -> p isa EuclideanQuadraticSpace, parts) ||
                throw(ArgumentError("The direct sum needs the two spaces if a space is not Euclidean."))
            return EuclideanQuadraticSpace(sum(dimensions, parts))
        end
        metric, expected = metric_matrix(space), blocks(metric_matrix.(parts))
        size(metric) == size(expected) && all(<=(tolerances(space).equivalence * metric_entry_scale(space)), abs.(metric - expected)) ||
            throw(ArgumentError("The metric of the space must consist of the metrics of the maps."))
        return space
    end
    inverses = [f.known_inverse for f in maps]
    return Outermorphism(join_spaces(input, [f.input_space for f in maps]), join_spaces(output, [f.output_space for f in maps]),
                         blocks([f.matrix for f in maps]); inverse = any(isnothing, inverses) ? nothing : blocks(inverses))
end

function subtract_normal(space::Space, normal, factor::Real, output)
    output = between(space, output)
    n = as_vector(normal, dimensions(space))
    size = maximum(abs, n)
    0 < size < Inf || throw(ArgumentError("Normal vector must be non-zero and finite."))
    n = ldexp.(n, 1 - last(frexp(size)))
    m = get_metric_weighted_vector(space, n)
    square = NuGA.dot2(n, m)
    abs(square) > tolerances(space).zero * metric_entry_scale(space) * dot(n, n) ||
        throw(GeometryError("The normal is a null vector, so it defines no reflection or projection."))
    a = eye(length(n)) - n * (factor / square * m)'
    return Outermorphism(space, output, a; inverse = factor == 2 ? a : nothing)
end
"""
    hyperplane_reflection(space, n, output_space = space)

The reflection `x - 2 (x·n)/(n·n) n` in the hyperplane with the normal n.
"""
hyperplane_reflection(space::Space, normal, output = nothing) = subtract_normal(space, normal, 2.0, output)
"""
    hyperplane_projection(space, n, output_space = space)

The projection `x - (x·n)/(n·n) n` on the hyperplane with the normal n.
"""
hyperplane_projection(space::Space, normal, output = nothing) = subtract_normal(space, normal, 1.0, output)

function of_subspace(blade::Subspace, output, a::Real, b::Real)
    space = base_space(blade)
    output = between(space, output)
    is_null(blade) &&
        throw(GeometryError("The subspace is null (its metric is degenerate), so it defines no projection or reflection."))
    matrix = a * get_projection_matrix(blade) + b * eye(dimensions(space))
    return Outermorphism(space, output, matrix; inverse = a == 2 ? matrix : nothing)
end
"""
    subspace_projection(blade, output_space = base_space(blade))

The metric projection P on a subspace that is not null.
"""
subspace_projection(blade::Subspace, output = nothing) = of_subspace(blade, output, 1.0, 0.0)
"""
    subspace_rejection(blade, output_space = base_space(blade))

The rejection `1 - P` from a subspace that is not null.
"""
subspace_rejection(blade::Subspace, output = nothing) = of_subspace(blade, output, -1.0, 1.0)
"""
    subspace_reflection(blade, output_space = base_space(blade))

The reflection `2 P - 1` in a subspace that is not null. It keeps the vectors of the subspace.
"""
subspace_reflection(blade::Subspace, output = nothing) = of_subspace(blade, output, 2.0, -1.0)

"""
    change_of_coordinates(input_space, output_space)

An isometry between two spaces with the same signature, such as the canonical and the Witt layout of CGA. It goes through the canonical
coordinates of both spaces, so it agrees with the [`SpaceConverter`](@ref).
"""
function change_of_coordinates(input::Space, output::Space)
    signature(input) == signature(output) ||
        throw(ArgumentError("The two spaces have different signatures, so there is no isometry between them."))
    (to_in, from_in), (to_out, from_out) = canonical_coordinates(input), canonical_coordinates(output)
    return Outermorphism(input, output, from_out * to_in; inverse = from_in * to_out)
end

# -------------------------------------------------------------------------------------------------------- properties

function full_svd(f::Outermorphism)
    f.cache.svd === nothing && (f.cache.svd = svd(f.matrix; full = true))
    return f.cache.svd::SVD{Float64,Float64,Matrix{Float64},Vector{Float64}}
end

"""
    rank(f)

The number of singular values above the rank tolerance times the largest one.
"""
function LinearAlgebra.rank(f::Outermorphism)
    f.known_inverse === nothing || return size(f, 2)
    if f.cache.rank < 0
        s = full_svd(f).S
        f.cache.rank = count(>(tolerances(f.input_space).rank * s[1]), s)
    end
    return f.cache.rank
end
"""True if only 0 maps to 0."""
is_injective(f::Outermorphism) = rank(f) == size(f, 2)
"""True if the images fill the output space."""
is_surjective(f::Outermorphism) = rank(f) == size(f, 1)
"""True if the map has an inverse."""
is_invertible(f::Outermorphism) = is_injective(f) && size(f, 1) == size(f, 2)

"""
    kernel(f)

The subspace of the input space that maps to 0, with weight 1. It is the scalar 1 if there is none.
"""
function kernel(f::Outermorphism)
    r = rank(f)
    r == size(f, 2) && return scalar(f.input_space, 1.0)
    return subspace(f.input_space, full_svd(f).V[:, r+1:end], 1.0; assume_orthonormal = true)
end
"""
    image(f)

The subspace of all images, with weight 1. It is the scalar 1 for the zero map.
"""
function image(f::Outermorphism)
    r = rank(f)
    return r == 0 ? scalar(f.output_space, 1.0) : subspace(f.output_space, full_svd(f).U[:, 1:r], 1.0; assume_orthonormal = true)
end

# The number c with Aᵀ M_out A = c M_in, or nothing. With `square` only this number is tested.
function similarity_square(f::Outermorphism, square = nothing)
    a, expected = f.matrix, metric_matrix(f.input_space)
    gram = a' * get_metric_weighted_column_vectors(f.output_space, a)
    norms = column_norms(a)
    size = metric_entry_scale(f.output_space) * norms * norms'
    if square === nothing
        # Weights that make the rounding errors of all entries equal
        w = [s > 0 && e != 0 ? 1 / s : 0.0 for (s, e) in zip(size, expected)]
        total = sum(abs2, w .* expected)
        square = total > 0 ? dot(w .* gram, w .* expected) / total : 0.0
    end
    tolerance = metric_check_tolerance(f.input_space)
    return all(abs.(gram - square * expected) .<= tolerance * max.(abs.(square * expected), size)) ? square : nothing
end

# --------------------------------------------------------------------------------------------------- classification

function has_same_metric(f::Outermorphism)
    f.cache.same_metric === nothing && (f.cache.same_metric = same_metric(f.input_space, f.output_space))
    return f.cache.same_metric::Bool
end

"""
    is_isometry(f::Outermorphism)

True if the map keeps all inner products, `Aᵀ M_out A = M_in`. The matrix need not be square.
"""
function is_isometry(f::Outermorphism)
    f.cache.is_isometry === nothing && (f.cache.is_isometry = similarity_square(f, 1.0) !== nothing)
    return f.cache.is_isometry::Bool
end
"""
    get_similarity_factor(f)

The number `s > 0` for which `A / s` keeps all inner products, or `nothing`.
"""
function get_similarity_factor(f::Outermorphism)
    if f.cache.factor === missing
        square = similarity_square(f)
        f.cache.factor = square !== nothing && square > 0 ? sqrt(square) : nothing
    end
    return f.cache.factor::Union{Nothing,Float64}
end
"""
    is_similarity(f::Outermorphism)

True if the map keeps all inner products up to a common positive factor. The spaces can be different.
"""
is_similarity(f::Outermorphism) = get_similarity_factor(f) !== nothing
"""
    is_automorphism(f)

True if the map is invertible and both spaces are the same, which means that their metric matrices are equal. This is an automorphism of the
vector space. [`is_similitude`](@ref) and [`is_isometry`](@ref) also test the inner products.
"""
is_automorphism(f::Outermorphism) = has_same_metric(f) && is_invertible(f)
"""True if there is a similitude with the same matrix, so that [`to_similitude`](@ref) works."""
is_similitude(f::Outermorphism) = has_same_metric(f) && is_similarity(f) && is_invertible(f)
"""
    is_rotation(f::Outermorphism)

True for an isometry of a space with the determinant 1, which is a product of an even number of reflections.
"""
is_rotation(f::Outermorphism) = has_same_metric(f) && is_isometry(f) && is_orientation_preserving(f)
"""True if the determinant is positive. The input and the output space need the same dimension."""
is_orientation_preserving(f::Outermorphism) = is_invertible(f) && sign_and_log_determinant(f)[1] > 0
"""
    is_zero(f::Outermorphism)

True if every vector maps to 0.
"""
is_zero(f::Outermorphism) = all(iszero, f.matrix)
"""True if the map is `x -> c x` between spaces with the same metric matrix."""
is_scaling(f::Outermorphism) = has_same_metric(f) && is_multiple_of_identity(f, tr(f.matrix) / size(f, 1))
"""True if the map is `x -> x` between spaces with the same metric matrix."""
is_identity(f::Outermorphism) = has_same_metric(f) && is_multiple_of_identity(f, 1.0)
is_multiple_of_identity(f, factor) = is_near(f, f.matrix - factor * I, max(abs(factor), maximum(abs, f.matrix)))
is_near(f::Outermorphism, difference, size) = norm(difference) <= tolerances(f.input_space).geometric * size

"""
    classify(f)

All properties of the map in one step, as a list of symbols, for example `[:injective, :isometry]`. The symbols are the names of the functions
`is_…`. The single tests share their results, so this costs little more than one of them.
"""
function classify(f::Outermorphism)
    tests = [:zero => is_zero, :injective => is_injective, :surjective => is_surjective, :invertible => is_invertible,
        :automorphism => is_automorphism, :orientation_preserving => is_orientation_preserving, :similarity => is_similarity,
        :isometry => is_isometry, :similitude => is_similitude, :rotation => is_rotation, :scaling => is_scaling, :identity => is_identity]
    if is_operator(f)
        append!(tests, [:projection => is_projection, :orthogonal_projection => is_orthogonal_projection, :involution => is_involution,
            :self_adjoint => is_self_adjoint, :skew_adjoint => is_skew_adjoint])
        is_degenerate(f.input_space) || push!(tests, :normal => is_normal)
    end
    return [name for (name, test) in tests if test(f)]
end

"""
    try_to_similitude(f)

The similitude of the input space with the same matrix, or `nothing`. Both spaces need the same metric matrix, but not the same type.
"""
function try_to_similitude(f::Outermorphism)
    is_similitude(f) || return nothing
    try
        return similitude_from_similarity_matrix(f.input_space, f.matrix)
    catch e
        e isa Union{ArgumentError,GeometryError,DomainError,LinearAlgebra.LAPACKException} || rethrow()
        return nothing
    end
end
"""
    to_similitude(f)

The similitude of the input space with the same matrix. Raises an `ArgumentError` if there is none.
"""
function to_similitude(f::Outermorphism)
    result = try_to_similitude(f)
    result === nothing && throw(ArgumentError("The map is not a similitude. Use nearest_similitude for an approximation."))
    return result
end
"""
    nearest_similitude(f)

The similitude `s R` with the smallest error `Σ |f(eᵢ) - s R eᵢ|²` over an orthonormal basis. It is a reflection or rotoreflection if the
determinant is negative. Both spaces need the same positive definite metric.
"""
function nearest_similitude(f::Outermorphism)
    require_same_metric(f.input_space, f.output_space)
    polar = polar_decomposition(f)
    factor = tr(polar.stretch.matrix) / size(f, 1)
    factor > 0 || throw(ArgumentError("The zero map has no nearest similitude."))
    return similitude_from_isometry_matrix(f.input_space, polar.isometry.matrix, factor)
end

# ------------------------------------------------------------------------------------------------------ determinants

require_square(f::Outermorphism) =
    size(f, 1) == size(f, 2) || throw(DimensionMismatch("Only a map between spaces of the same dimension has a determinant."))
function determinant_parts(f::Outermorphism)
    if f.cache.determinant === nothing
        require_square(f)
        b, r, c = equilibrated(f.matrix)
        d = determinant_data(b)
        f.cache.determinant = DeterminantData(d.mantissa, d.exponent + sum(r) + sum(c))
    end
    return f.cache.determinant::DeterminantData
end
"""
    determinant(f::Outermorphism)

The number with `f(I) = det(f) I'` for the pseudoscalars I and I' of the coordinates of both spaces. Also called `det(f)`.
"""
determinant(f::Outermorphism) = value(determinant_parts(f))
LinearAlgebra.det(f::Outermorphism) = determinant(f)
"""
    sign_and_log_determinant(f)

The sign of the determinant and the logarithm of its absolute value, which cannot overflow.
"""
sign_and_log_determinant(f::Outermorphism) = (d = determinant_parts(f); (Float64(sign(d)), log_abs(d)))

"""
    adjugate(f)

The map with the matrix `adj(A)`, where `A adj(A) = det(A)`. It also exists for a singular map. Its transpose maps the coefficients of a
hyperplane, up to a factor, as [`inverse_transpose`](@ref) does.
"""
function adjugate(f::Outermorphism)
    require_square(f)
    b, r, c = equilibrated(f.matrix)
    return Outermorphism(f.output_space, f.input_space, ldexp.(adjugate_and_determinant(b)[1], (sum(r) + sum(c)) .- c .- r'))
end

"""
    volume_factor(f, blade = pseudoscalar(input_space(f)))

The factor of the metric volume in a subspace: a length for a vector, an area for a 2-blade, and so on. The subspace must not be null.
"""
function volume_factor(f::Outermorphism, blade::Subspace = pseudoscalar(f.input_space))
    check_input(f, base_space(blade))
    (is_zero(blade) || is_null(blade)) && throw(ArgumentError("The subspace has no volume, because it is zero or null."))
    return magnitude(map_subspace(f, blade)) / magnitude(blade)
end

# --------------------------------------------------------------------------------------------------- maps of objects

check_input(f, space::Space) = same_metric(f.input_space, space) || throw(ArgumentError("The object must belong to the input space."))

(f::Outermorphism)(x::AbstractVector{<:Real}) = map_vector(f, x)
(f::Outermorphism)(x::VectorTangent) = map_vector(f, x)
(f::Outermorphism)(x::AbstractMatrix{<:Real}) = map_column_vectors(f, x)
(f::Outermorphism)(x::Union{Subspace,SubspaceTangent}) = map_subspace(f, x)
(f::Outermorphism)(x::Union{Bivector,BivectorTangent}) = map_bivector(f, x)
(f::Outermorphism)(x::Multivector) = map_multivector(f, x)

"""
    map_vector(f::Outermorphism, x)

`A x`, also for a [`VectorTangent`](@ref).
"""
map_vector(f::Outermorphism, x) = f.matrix * as_vector(x, size(f, 2))
map_vector(f::Outermorphism, x::VectorTangent) = (check_input(f, x.space); VectorTangent(f.output_space, f.matrix * x.value, f.matrix * x.rates))
"""
    map_column_vectors(f::Outermorphism, X)

The images of the columns of a matrix.
"""
map_column_vectors(f::Outermorphism, x) = f.matrix * as_matrix(x, size(f, 2))

# Lengths up to this number are rounding errors of a map that loses a dimension.
length_floor(f::Outermorphism) = is_injective(f) ? 0.0 : tolerances(f.input_space).rank * norm(f.matrix)
"""
    map_subspace(f::Outermorphism, blade)

The image of a blade, with its weight and orientation, also for a [`SubspaceTangent`](@ref).
"""
function map_subspace(f::Outermorphism, a::Subspace)
    check_input(f, base_space(a))
    return blade_image(f.output_space, f.matrix, basis_matrix(a), weight(a), length_floor(f))
end
function map_subspace(f::Outermorphism, a::SubspaceTangent)
    result = map_subspace(f, a.value)
    return from_frame(result, weight(a.value), f.matrix * basis_matrix(a.value), [f.matrix * n for n in a.basis_rates], a.weight_rates)
end
"""
    map_bivector(f::Outermorphism, B)

The bivector with the coefficients `A C Aᵀ`, also for a [`BivectorTangent`](@ref).
"""
function map_bivector(f::Outermorphism, b::Bivector)
    check_input(f, base_space(b))
    return bivector(f.output_space, skew(f.matrix * coefficients_matrix(b) * f.matrix'))
end
map_bivector(f::Outermorphism, b::BivectorTangent) = BivectorTangent(map_bivector(f, b.value), [f.matrix * r * f.matrix' for r in b.rates])
"""
    map_multivector(f, X)

The image of a multivector of `GeometricAlgebra(input_space(f))` in the algebra of the output space.
"""
function map_multivector(f::Outermorphism, x::Multivector)
    Algebra.check_same_metric(x, f.input_space)
    ga = GeometricAlgebra(f.output_space)
    images = Algebra.vectors(ga, f.matrix)
    blades = Dict{Blade,Multivector}(Blade(0) => scalar(ga, 1.0))
    of_blade(b) = get!(blades, b) do
        last = 8sizeof(b) - leading_zeros(b)
        Algebra.op(of_blade(b ⊻ (one(b) << (last - 1))), images[last])
    end
    return sum((c * of_blade(b) for (b, c) in zip(x.blades, x.coefficients)); init = Algebra.zero_multivector(ga))
end
"""
    map_hyperplane_normal(f, n)

The normal of the image of a hyperplane. See [`inverse_adjoint`](@ref).
"""
map_hyperplane_normal(f::Outermorphism, normal) = map_vector(inverse_adjoint(f), normal)
"""
    map_dual_subspace(f, dual_blade)

The dual blade of the image of a subspace that is given by its dual blade (IPNS). See [`inverse_adjoint`](@ref).
"""
map_dual_subspace(f::Outermorphism, dual_blade) = map_subspace(inverse_adjoint(f), dual_blade)
"""
    pull_back(f, blade)

The subspace of all x whose image lies in a given subspace of the output space.

For a camera the result is the line of sight of an image point, or the plane of an image line. It contains the kernel of the map. As a blade it is
linear in the given one, and for a square matrix it is `det(A) f⁻¹(B)`. It is the zero blade if the image of the map and the subspace together do
not span the output space. No metric is used.
"""
function pull_back(f::Outermorphism, a::Subspace)
    same_metric(f.output_space, base_space(a)) || throw(ArgumentError("The object must belong to the output space."))
    result = map_subspace(transpose(f), hodge_dual(a))
    return is_zero(result) ? scalar_zero(f.input_space) : hodge_undual(result)
end

# -------------------------------------------------------------------------------------------------------- operations

"""
    compose(g::Outermorphism, f::Outermorphism)

The map "first f, then g". Also written `g ∘ f` or `g * f`.
"""
function compose(g::Outermorphism, f::Outermorphism)
    same_metric(g.input_space, f.output_space) ||
        throw(ArgumentError("The output space of the first map must be the input space of the second one."))
    inverse = g.known_inverse === nothing || f.known_inverse === nothing ? nothing : f.known_inverse * g.known_inverse
    return Outermorphism(f.input_space, g.output_space, g.matrix * f.matrix; inverse)
end
Base.:∘(g::Outermorphism, f::Outermorphism) = compose(g, f)
Base.:*(g::Outermorphism, f::Outermorphism) = compose(g, f)

"""
    get_inverse(f::Outermorphism)

The inverse map. Raises an `ArgumentError` if there is none. Also called `inv(f)`.
"""
function get_inverse(f::Outermorphism)
    is_invertible(f) || throw(ArgumentError("The map is not invertible."))
    inverse = f.known_inverse
    if inverse === nothing
        b, r, c = equilibrated(f.matrix)
        inverse = ldexp.(inv(b), .-c .- r')
    end
    return Outermorphism(f.output_space, f.input_space, inverse; inverse = f.matrix)
end
Base.inv(f::Outermorphism) = get_inverse(f)

permuted(::Nothing) = nothing
permuted(a::Matrix{Float64}) = permutedims(a)
"""
    transpose(f)

The map with the matrix `Aᵀ`. It uses no metric. See [`adjoint`](@ref) for the map that depends on the metrics.
"""
Base.transpose(f::Outermorphism) = Outermorphism(f.output_space, f.input_space, permutedims(f.matrix); inverse = permuted(f.known_inverse))

"""
    adjoint(f)

The map `f̄` with `f(X)·Y = X·f̄(Y)` for all blades, also written `f'`. Its matrix is `M_in⁻¹ Aᵀ M_out`.

Raises an `ArgumentError` if the metric of the input space is degenerate, as in PGA. [`transpose`](@ref) exists in every metric.
"""
function Base.adjoint(f::Outermorphism)
    inverse = f.known_inverse === nothing || is_degenerate(f.output_space) ? nothing :
        adjoint_matrix(f.output_space, f.input_space, f.known_inverse)
    return Outermorphism(f.output_space, f.input_space, adjoint_matrix(f.input_space, f.output_space, f.matrix); inverse)
end
function adjoint_matrix(input::Space, output::Space, a::Matrix{Float64})
    is_degenerate(input) && throw(ArgumentError(
        "A map from a space with a degenerate metric has no adjoint. Use transpose, or inverse_transpose for the hyperplanes of PGA."))
    return metric_matrix_inverse(input) * get_metric_weighted_column_vectors(output, a)'
end
"""
    inverse_transpose(f)

The map with the matrix `A⁻ᵀ`, which maps the coefficients p of a hyperplane `pᵀ x = 0`. The vectors of PGA are such coefficients, so this is the
map of planes, lines and points in PGA if A maps homogeneous points.
"""
inverse_transpose(f::Outermorphism) = transpose(get_inverse(f))
"""
    inverse_adjoint(f)

The map `f̄⁻¹`. If n is a normal of a hyperplane, then `f̄⁻¹(n)` is one of the image of the hyperplane, and dual (IPNS) blades map in the same way.
The metric of the output space must not be degenerate. For an isometry this is f itself.
"""
inverse_adjoint(f::Outermorphism) = adjoint(get_inverse(f))

"""
    compound_matrix(f::Outermorphism, k)

The matrix of the map on k-vectors. The basis blades are in the order of ascending bit masks.
"""
function compound_matrix(f::Outermorphism, k::Integer)
    m, n = size(f)
    k >= 0 || throw(ArgumentError("The grade must not be negative."))
    big(binomial(m, k)) * binomial(n, k) > MAX_COMPOUND_ENTRIES && throw(ArgumentError("The compound matrix is too large."))
    ordered(size, j) = sort!([Vector{Int}(c) for c in NuGA.combinations(size, j)]; by = reverse)
    # The minors of the columns J come from those of J without its last column, by expansion along this column.
    minors = Dict(Int[] => [1.0])
    for j in 1:k
        rows = ordered(m, j)
        isempty(rows) && return zeros(0, binomial(n, k))
        position = Dict(c => i for (i, c) in enumerate(ordered(m, j - 1)))
        removed = [position[deleteat!(copy(c), p)] for c in rows, p in 1:j]
        minors = Dict(c => (smaller = minors[c[1:end-1]];
            [sum((isodd(j - p) ? -1 : 1) * f.matrix[r[p], c[end]] * smaller[removed[i, p]] for p in 1:j) for (i, r) in enumerate(rows)])
            for c in ordered(n, j))
    end
    columns = ordered(n, k)
    return isempty(columns) ? zeros(binomial(m, k), 0) : reduce(hcat, [minors[c] for c in columns])
end
