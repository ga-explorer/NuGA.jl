# Principal directions, stretches and rotations of a linear map between two spaces.

"""
    OutermorphismSvd

The singular value decomposition `f(vᵢ) = sᵢ uᵢ` of a map between two spaces with positive definite metrics, from
[`singular_value_decomposition`](@ref).

The vectors vᵢ are orthonormal in the metric of the input space and the uᵢ in the one of the output space. The stretches sᵢ are in descending order. The
unit k-blades that grow most are the ones of the first k vectors, and their factor is `s₁ ⋯ sₖ`. Fields: `outermorphism`, `singular_values`,
`input_vectors` (the matrix with the columns vᵢ) and `output_vectors` (with the columns uᵢ).
"""
struct OutermorphismSvd{F<:Outermorphism}
    outermorphism::F
    singular_values::Vector{Float64}
    input_vectors::Matrix{Float64}
    output_vectors::Matrix{Float64}
    input_rows::Matrix{Float64}    # the inverse of the matrices of vectors, for the vectors of the span
    output_rows::Matrix{Float64}
end

"""
    singular_value_decomposition(f)

The principal directions and stretches, as an [`OutermorphismSvd`](@ref). Both metrics must be positive definite. Also called `svd(f)`.
"""
function singular_value_decomposition(f::F) where {F<:Outermorphism}
    if f.cache.principal === nothing
        to_in, from_in = orthonormal_coordinates(f.input_space)
        to_out, from_out = orthonormal_coordinates(f.output_space)
        d = svd(to_out * f.matrix * from_in)
        v = from_in * d.V
        # The signs of a pair (u, v) are arbitrary. The largest number in each v is positive here.
        signs = [c[argmax(abs.(c))] < 0 ? -1.0 : 1.0 for c in eachcol(v)]
        f.cache.principal = OutermorphismSvd{F}(f, d.S, v .* signs', from_out * d.U .* signs', signs .* d.V' * to_in, signs .* d.U' * to_out)
    end
    return f.cache.principal::OutermorphismSvd{F}
end
LinearAlgebra.svd(f::Outermorphism) = singular_value_decomposition(f)
Base.show(io::IO, d::OutermorphismSvd) = print(io, "OutermorphismSvd(singular_values = ", d.singular_values, ")")

"""
    rank(d::OutermorphismSvd)

The number of stretches above the rank tolerance times the largest one.
"""
LinearAlgebra.rank(d::OutermorphismSvd) = count(>(tolerances(d.outermorphism.input_space).rank * d.singular_values[1]), d.singular_values)

"""
    norm(f)

The largest factor by which the map stretches a vector. Both metrics must be positive definite.
"""
LinearAlgebra.norm(f::Outermorphism) = singular_value_decomposition(f).singular_values[1]
"""
    condition_number(f, k = 1)

The largest factor for the volume of a k-blade divided by the smallest one. It is infinite if a k-blade maps to 0.

For `k = 1` these are the lengths of vectors, and `cond(f)` is the same number. For the grade of the whole space there is only one factor, so the number is 1.
"""
condition_number(f::Outermorphism, k::Integer = 1) = condition_number(singular_value_decomposition(f), k)
function condition_number(d::OutermorphismSvd, k::Integer = 1)
    check_grade(d, k)
    s = d.singular_values
    k > 0 && (length(s) < size(d.input_vectors, 1) || s[end] == 0) && return Inf
    # The common stretches cancel.
    return prod(s[i] / s[end+1-i] for i in 1:min(k, length(s) - k); init = 1.0)
end
check_grade(d::OutermorphismSvd, k) =
    0 <= k <= size(d.input_vectors, 1) || throw(ArgumentError("The grade must be between 0 and the dimension of the input space."))
LinearAlgebra.cond(f::Outermorphism) = condition_number(f)

"""
    largest_gain(d::OutermorphismSvd, k = 1)

The largest factor for the volume of a k-blade: a length for `k = 1`, an area for 2, and so on.
"""
function largest_gain(d::OutermorphismSvd, k::Integer = 1)
    check_grade(d, k)
    return k <= length(d.singular_values) ? prod(d.singular_values[1:k]; init = 1.0) : 0.0
end
"""
    smallest_gain(d::OutermorphismSvd, k = 1)

The smallest factor for the volume of a k-blade. It is 0 if a k-blade maps to 0.
"""
function smallest_gain(d::OutermorphismSvd, k::Integer = 1)
    check_grade(d, k)
    s = d.singular_values
    return k > 0 && length(s) < size(d.input_vectors, 1) ? 0.0 : prod(s[end-k+1:end]; init = 1.0)
end

"""
    distance_to_isometry(f)

`sqrt(Σ log² sᵢ)` for the stretches sᵢ: the size of the logarithm of the stretch (the Hencky strain).

It is 0 for an isometry, and f and its inverse have the same distance. It is infinite if a vector maps to 0. Both metrics must be positive definite.
"""
function distance_to_isometry(f::Outermorphism)
    d = singular_value_decomposition(f)
    return rank(d) < size(f, 2) ? Inf : norm(log.(d.singular_values))
end
check_count(d, k) = 0 < k <= length(d.singular_values) ||
    throw(ArgumentError("The number of dimensions must be between 1 and $(length(d.singular_values))."))
"""
    input_subspace(d::OutermorphismSvd, k)

The unit k-blade of the input space that grows most.
"""
input_subspace(d::OutermorphismSvd, k::Integer) = (check_count(d, k); subspace(d.outermorphism.input_space, d.input_vectors[:, 1:k]))
"""
    output_subspace(d::OutermorphismSvd, k)

The direction of the image of [`input_subspace`](@ref), as a unit blade.
"""
output_subspace(d::OutermorphismSvd, k::Integer) = (check_count(d, k); subspace(d.outermorphism.output_space, d.output_vectors[:, 1:k]))

"""
    low_rank_approximation(f, k)

The nearest map whose image has at most k dimensions. Both metrics must be positive definite.
"""
low_rank_approximation(f::Outermorphism, k::Integer) = truncate(singular_value_decomposition(f), k)
"""
    truncate(d::OutermorphismSvd, k)

The nearest map whose image has at most k dimensions.
"""
function Base.truncate(d::OutermorphismSvd, k::Integer)
    check_count(d, k)
    f = d.outermorphism
    return Outermorphism(f.input_space, f.output_space, (d.output_vectors[:, 1:k] .* d.singular_values[1:k]') * d.input_rows[1:k, :])
end

"""
    pseudoinverse(f, k = nothing)

The map that takes y to the shortest x for which `f(x)` is as near as possible to y. Also called `pinv(f)`.

Lengths are those of the two metrics, so a metric can hold the weights of measurements. With k, the result keeps only the k largest stretches, which
suppresses noise. The metrics must be positive definite, except for an invertible map, whose inverse this is.
"""
pseudoinverse(f::Outermorphism, k = nothing) =
    k === nothing && is_invertible(f) ? get_inverse(f) : pseudoinverse(singular_value_decomposition(f), k)
function pseudoinverse(d::OutermorphismSvd, k = nothing)
    k === nothing || check_count(d, k)
    r = min(rank(d), something(k, typemax(Int)))
    f = d.outermorphism
    return Outermorphism(f.output_space, f.input_space, (d.input_vectors[:, 1:r] ./ d.singular_values[1:r]') * d.output_rows[1:r, :])
end
LinearAlgebra.pinv(f::Outermorphism) = pseudoinverse(f)

"""
    OutermorphismPolarDecomposition

The parts of a map `f = isometry ∘ stretch`, from [`polar_decomposition`](@ref).

- `isometry`: the nearest map that keeps all inner products. If the output space is smaller, it keeps those of the vectors orthogonal to the kernel. It
  is a reflection or rotoreflection if the determinant is negative.
- `stretch`: the self-adjoint operator of the input space that acts first.
- [`output_stretch`](@ref)`(p)`: the self-adjoint operator P of the output space with `f = P ∘ isometry`.
"""
struct OutermorphismPolarDecomposition{F<:Outermorphism,G<:Outermorphism}
    outermorphism::F
    isometry::F
    stretch::G
end
Base.show(io::IO, p::OutermorphismPolarDecomposition) = print(io, "OutermorphismPolarDecomposition(", p.outermorphism, ")")
"""
    output_stretch(p::OutermorphismPolarDecomposition)

The self-adjoint operator P of the output space with `f = P ∘ isometry`.
"""
output_stretch(p::OutermorphismPolarDecomposition) = p.outermorphism * adjoint(p.isometry)

"""
    polar_decomposition(f)

The parts `f = isometry ∘ stretch`, as a [`OutermorphismPolarDecomposition`](@ref).

It exists for every map between spaces with positive definite metrics. For other metrics it needs an invertible map, and it need not exist: the function
raises an `ArgumentError` then.
"""
function polar_decomposition(f::Outermorphism)
    x, y, a = f.input_space, f.output_space, f.matrix
    if is_positive_definite(x) && is_positive_definite(y)
        d = singular_value_decomposition(f)
        inverse = size(f, 1) == size(f, 2) ? d.input_vectors * d.output_rows : nothing
        return OutermorphismPolarDecomposition(f, Outermorphism(x, y, d.output_vectors * d.input_rows; inverse),
                                  Outermorphism(x, (d.input_vectors .* d.singular_values') * d.input_rows))
    end
    (is_degenerate(x) || is_degenerate(y) || !is_invertible(f)) && throw(ArgumentError(
        "The polar decomposition needs positive definite metrics, or an invertible map and metrics that are not degenerate."))
    n = dimensions(x)
    metric_in, inverse_out = metric_matrix(x), metric_matrix_inverse(y)
    goal = (logabsdet(metric_in)[1] + logabsdet(inverse_out)[1]) / 2
    w, scaled, last = a, true, Inf
    for _ in 1:100
        # Newton's method. The average of W and its inverse adjoint converges to the isometry.
        size = logabsdet(w)[1]
        isfinite(size) || break
        factor = scaled ? exp((goal - size) / n) : 1.0
        step = (factor * w + inverse_out * inv(w)' * metric_in / factor) / 2
        change = norm(step - w) / max(norm(step), 1e-300)
        w = step
        isfinite(change) || break
        if change <= 1e-15 * n || change <= 1e-10 && change >= last
            inverse = metric_matrix_inverse(x) * w' * metric_matrix(y)
            isometry, stretch = Outermorphism(x, y, w; inverse), Outermorphism(x, inverse * a)
            is_isometry(isometry) && all(>(0), real(eigvals(stretch.matrix))) && return OutermorphismPolarDecomposition(f, isometry, stretch)
            break
        end
        # Near the solution the scaling only adds rounding errors.
        scaled, last = scaled && change > 1e-2, change
    end
    throw(ArgumentError("The map has no polar decomposition in this metric."))
end
