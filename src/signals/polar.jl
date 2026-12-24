# Checks of the arguments, and the polar decomposition of the samples of a signal.

"""Status of a sample with a unique plane of rotation, `0 < θ < π`."""
const POLAR_REGULAR = 0
"""Status of a sample without a direction, `|x| ≤ zero_tolerance`."""
const POLAR_ZERO = 1
"""Status of a sample along the reference axis, whose rotation is the identity."""
const POLAR_ALIGNED = 2
"""Status of a sample opposite to the reference axis, without a unique plane of rotation."""
const POLAR_ANTIPODAL = 3

const DEFAULT_ANTIPODAL_TOLERANCE = 1e-12

function check_signal(x, n::Union{Nothing,Integer} = nothing, name::AbstractString = "x")
    a = x isa AbstractVector && n !== nothing && length(x) == n ? permutedims(Float64.(x)) : Matrix{Float64}(x)
    n === nothing || size(a, 2) == n || throw(DimensionMismatch("$name has vectors of dimension $(size(a, 2)); expected $n."))
    size(a, 2) >= 1 || throw(DimensionMismatch("$name must have at least one coordinate."))
    all(isfinite, a) || throw(ArgumentError("$name contains NaN or infinity."))
    return a
end
check_step(dt::Real) = isfinite(dt) && dt > 0 ? Float64(dt) : throw(ArgumentError("dt must be a positive finite number."))

"""
    PolarDecomposition

The polar data of a batch of vectors; see [`polar_decomposition`](@ref) and the notes of [`NuGA.Signals`](@ref).

| Field | Size | Meaning |
|:------|:-----|:--------|
| `reference` | | index of the reference axis |
| `magnitudes` | T | `|x|` |
| `cosines`, `sines` | T | `c = cos θ` and `s = sin θ ≥ 0` |
| `angles` | T | θ in [0, π] |
| `plane_vectors` | T × n | the unit vectors b, zero where they are not defined |
| `status` | T | [`POLAR_REGULAR`](@ref), [`POLAR_ZERO`](@ref), [`POLAR_ALIGNED`](@ref) or [`POLAR_ANTIPODAL`](@ref) |
"""
struct PolarDecomposition
    reference::Int
    magnitudes::Vector{Float64}
    cosines::Vector{Float64}
    sines::Vector{Float64}
    angles::Vector{Float64}
    plane_vectors::Matrix{Float64}
    status::Vector{Int}
end
Base.length(p::PolarDecomposition) = length(p.magnitudes)
dimensions(p::PolarDecomposition) = size(p.plane_vectors, 2)

"""
    polar_decomposition(x, reference = 1; antipodal_tolerance = 1e-12, zero_tolerance = 0)

Magnitude, angle from the reference axis and plane vector of each row of x, as a [`PolarDecomposition`](@ref). The sine comes from the
other coordinates, so nothing cancels, and each row is divided by its largest coordinate first, so tiny or huge vectors do not underflow
or overflow. A sample counts as aligned or antipodal if `s ≤ antipodal_tolerance`.
"""
function polar_decomposition(x, reference::Integer = 1; antipodal_tolerance::Real = DEFAULT_ANTIPODAL_TOLERANCE, zero_tolerance::Real = 0.0)
    a = check_signal(x)
    count, n = size(a)
    1 <= reference <= n || throw(ArgumentError("The reference index $reference is not in 1:$n."))
    antipodal_tolerance >= 0 && zero_tolerance >= 0 || throw(ArgumentError("Tolerances must not be negative."))
    p = PolarDecomposition(reference, zeros(count), ones(count), zeros(count), zeros(count), zeros(count, n), fill(POLAR_ZERO, count))
    for k in 1:count
        scale = maximum(abs, view(a, k, :))
        scale > 0 || continue
        u = a[k, :] / scale
        size = norm(u)
        size * scale > zero_tolerance || continue
        across = copy(u)
        across[reference] = 0.0
        c, s = clamp(u[reference] / size, -1.0, 1.0), clamp(norm(across) / size, 0.0, 1.0)
        p.magnitudes[k] = size * scale
        if s <= antipodal_tolerance  # exact values keep the rotation exactly the identity, or undefined
            p.status[k], p.cosines[k], p.angles[k] = c > 0 ? (POLAR_ALIGNED, 1.0, 0.0) : (POLAR_ANTIPODAL, -1.0, pi)
        else
            p.status[k], p.cosines[k], p.sines[k], p.angles[k] = POLAR_REGULAR, c, s, atan(s, c)
            p.plane_vectors[k, :] = across / norm(across)
        end
    end
    return p
end

# Functions of a signal also take its polar decomposition.
as_polar(p::PolarDecomposition, reference; kwargs...) = p
as_polar(x, reference; kwargs...) = polar_decomposition(x, reference; kwargs...)

# (c, s, b, active) after the rule for antipodal samples; `active` marks the samples that contribute
function resolve_antipodal(p::PolarDecomposition, antipodal)
    antipodal isa Symbol && antipodal ∉ (:skip, :raise) && throw(ArgumentError("antipodal must be :skip, :raise or a vector."))
    c, s, b = copy(p.cosines), copy(p.sines), copy(p.plane_vectors)
    opposite = p.status .== POLAR_ANTIPODAL
    active = p.status .!= POLAR_ZERO
    any(opposite) || return c, s, b, active
    antipodal === :skip && return c, s, b, active .& .!opposite
    antipodal === :raise &&
        throw(GeometryError("The sample $(findfirst(opposite)) points along −e$(p.reference): its polar rotation has no unique plane."))
    q = Vector{Float64}(antipodal)
    length(q) == dimensions(p) && all(isfinite, q) || throw(ArgumentError("The antipodal vector must be a finite vector of the space."))
    q[p.reference] = 0.0
    norm(q) > 0 || throw(ArgumentError("The antipodal vector must not be parallel to the reference axis."))
    b[opposite, :] .= (q / norm(q))'
    return c, s, b, active
end

"""
    polar_rotation_matrices(x, reference = 1; antipodal = :skip, …)

The `T × n × n` array of the matrices of the polar rotations, zero for samples that do not contribute. x is a signal or its
[`PolarDecomposition`](@ref). The other keywords are those of [`polar_decomposition`](@ref).
"""
function polar_rotation_matrices(x, reference::Integer = 1; antipodal = :skip, kwargs...)
    p = as_polar(x, reference; kwargs...)
    c, s, b, active = resolve_antipodal(p, antipodal)
    n = dimensions(p)
    e = eye(n)[:, p.reference]
    m = zeros(length(p), n, n)
    for k in findall(active)
        bk = b[k, :]
        m[k, :, :] = I + (c[k] - 1) .* (e * e' + bk * bk') + s[k] .* (bk * e' - e * bk')
    end
    return m
end

"""
    polar_similarity_matrices(x, reference = 1; antipodal = :skip, …)

The matrices `|x_k| M_k` of the polar similitudes; see [`polar_rotation_matrices`](@ref).
"""
function polar_similarity_matrices(x, reference::Integer = 1; antipodal = :skip, kwargs...)
    p = as_polar(x, reference; kwargs...)
    return p.magnitudes .* polar_rotation_matrices(p; antipodal)
end

"""
    polar_reflection_normals(x, reference = 1; antipodal = :skip, …) -> (normals, scaling, active)

The reflection normals of the polar similitudes in a `T × 2 × n` array: `normals[k, 1, :]` is m and `normals[k, 2, :]` is e, which acts first.
`scaling` holds `|x_k|`, and `active` marks the samples that contribute.
"""
function polar_reflection_normals(x, reference::Integer = 1; antipodal = :skip, kwargs...)
    p = as_polar(x, reference; kwargs...)
    c, s, b, active = resolve_antipodal(p, antipodal)
    normals = zeros(length(p), 2, dimensions(p))
    for k in 1:length(p)
        # The half angle is accurate for all angles.
        half = (p.status[k] == POLAR_ANTIPODAL && active[k] ? pi : atan(s[k], c[k])) / 2
        normals[k, 1, :] = sin(half) .* b[k, :]
        normals[k, 1, p.reference] += cos(half)
        normals[k, 2, p.reference] = 1.0
    end
    return normals, copy(p.magnitudes), active
end

"""
    polar_similitudes(space, x, reference = 1; antipodal = :skip, …)

The polar similitudes as a list of [`Similitude`](@ref) objects of a Euclidean space, `nothing` where they are not defined.
"""
function polar_similitudes(space::IdentityMetricSpace, x, reference::Integer = 1; kwargs...)
    normals, scaling, active = polar_reflection_normals(check_signal(x, dimensions(space)), reference; kwargs...)
    return [active[k] ? similitude(space, permutedims(normals[k, :, :]), scaling[k]) : nothing for k in eachindex(scaling)]
end

# v + k₁ e + k₂ b, the rotation of v by the polar rotation with the data c, s, b
function rotate_polar(v::AbstractVector, reference::Int, c::Float64, s::Float64, b::AbstractVector)
    va, vb = v[reference], dot(v, b)
    out = v .+ (va * s + vb * (c - 1.0)) .* b
    out[reference] += va * (c - 1.0) - vb * s
    return out
end

"""
    scale_rotate_batch(x, v, reference = 1; antipodal = :skip, …)

The scale-rotations `|x_k| R_{x_k}(v_k)` in O(T n). v is a signal like x, or one vector for all samples. Samples that do not contribute give
zero rows.
"""
function scale_rotate_batch(x, v, reference::Integer = 1; antipodal = :skip, kwargs...)
    p = as_polar(x, reference; kwargs...)
    n = dimensions(p)
    vs = check_signal(v isa AbstractVector ? repeat(permutedims(v), length(p)) : v, n, "v")
    size(vs, 1) == length(p) || throw(DimensionMismatch("x and v must have the same number of samples."))
    c, s, b, active = resolve_antipodal(p, antipodal)
    out = zeros(length(p), n)
    for k in findall(active)
        out[k, :] = p.magnitudes[k] .* rotate_polar(vs[k, :], p.reference, c[k], s[k], view(b, k, :))
    end
    return out
end

"""
    map_vectors_by_reflections_batch(normals, scaling, v)

One similitude for each sample, given by its reflection normals: `scaling_k · H_{k,1} ⋯ H_{k,K} v_k`. `normals` is a `T × K × n` array, and the last
normal of each sample acts first, as in `similitude(space, columns)`. The normals need not be unit vectors. `scaling` is a number or a vector.
"""
function map_vectors_by_reflections_batch(normals::AbstractArray{<:Real,3}, scaling, v)
    count, reflections, n = size(normals)
    out = copy(check_signal(v, n, "v"))
    size(out, 1) == count || throw(DimensionMismatch("normals and v must have the same number of samples."))
    all(isfinite, normals) && all(isfinite, scaling) || throw(ArgumentError("normals and scaling must be finite."))
    for k in 1:count
        for j in reflections:-1:1
            m = normals[k, j, :]
            size2 = dot(m, m)
            size2 > 0 || throw(ArgumentError("A reflection normal is zero."))
            out[k, :] .-= (2 * dot(out[k, :], m) / size2) .* m
        end
    end
    return out .* scaling
end
