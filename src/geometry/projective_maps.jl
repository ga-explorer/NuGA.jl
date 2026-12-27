# Affine maps, homographies and pinhole cameras of PGA: the C# class PGaProjectiveMap.

"""
    PGaProjectiveMap(input_space, output_space, A)

A map of points between two Euclidean spaces that takes flats to flats, such as an affine map or a camera. The spaces are two
[`PGaGeometricSpace`](@ref).

The matrix A maps the homogeneous coordinates (x, 1) of a point. A rigid motion is also a motor, which is the better choice for it. Affine maps,
homographies and cameras are not versors, so they are outermorphisms here. [`affine_map`](@ref), [`homography`](@ref),
[`pinhole_camera`](@ref) and [`motor_map`](@ref) create them. `f(x)` maps a point, `g ∘ f` is the map "first f, then g", and `inv(f)` the inverse.

PGA has two forms of a flat. In the main form the vectors are planes, and [`map_flat`](@ref) maps the blades of `point`, `line`, `hyper_plane` and
`flat`. In the dual form the vectors are points, and [`map_dual_flat`](@ref) maps the blades of `dual_point`, `dual_line`, `dual_hyper_plane` and
`dual_flat`. Both keep the join of flats. The weight of an image point is multiplied by its homogeneous coordinate, which is the depth for a camera.
"""
struct PGaProjectiveMap
    input_space::PGaGeometricSpace
    output_space::PGaGeometricSpace
    outermorphism::Outermorphism{CanonicalQuadraticSpace,CanonicalQuadraticSpace}
end
PGaProjectiveMap(input::PGaGeometricSpace, output::PGaGeometricSpace, a::AbstractMatrix{<:Real}) =
    PGaProjectiveMap(input, output, Outermorphism(input.space, output.space, a))

input_space(f::PGaProjectiveMap) = f.input_space
output_space(f::PGaProjectiveMap) = f.output_space
"""
    to_outermorphism(f::PGaProjectiveMap)

The map of the dual form, whose vectors are homogeneous points.
"""
to_outermorphism(f::PGaProjectiveMap) = f.outermorphism
map_matrix(f::PGaProjectiveMap) = map_matrix(f.outermorphism)
Base.Matrix(f::PGaProjectiveMap) = Matrix(f.outermorphism)
Base.broadcastable(f::PGaProjectiveMap) = Ref(f)
Base.show(io::IO, f::PGaProjectiveMap) = print(io, "PGaProjectiveMap(", dimensions(f.input_space), " -> ", dimensions(f.output_space), ")")

"""True if finite points have finite images."""
is_affine(f::PGaProjectiveMap) = (a = map_matrix(f); all(iszero, a[end, 1:end-1]) && a[end, end] != 0)

# ------------------------------------------------------------------------------------------------------ creation

function affine_matrix(n::Integer, linear, translation, rows = nothing)
    a = linear === nothing ? eye(n) : Matrix{Float64}(linear)
    size(a, 2) == n && rows in (nothing, size(a, 1)) || throw(DimensionMismatch(
        "The linear part must have one column for each input dimension and one row for each output dimension."))
    t = translation === nothing ? zeros(size(a, 1)) : as_vector(translation, size(a, 1))
    return [a t; zeros(1, n) 1.0]
end
of_dimensions(g::PGaGeometricSpace, n::Integer) = n == dimensions(g) ? g : PGaGeometricSpace(n)

"""
    affine_map(pga, L = nothing, t = nothing; output_space = nothing)

The map `x ↦ L x + t`, as a [`PGaProjectiveMap`](@ref). L need not be invertible or square.
"""
function affine_map(g::PGaGeometricSpace, linear = nothing, translation = nothing; output_space = nothing)
    a = affine_matrix(dimensions(g), linear, translation, output_space === nothing ? nothing : dimensions(output_space))
    return PGaProjectiveMap(g, something(output_space, of_dimensions(g, size(a, 1) - 1)), a)
end
"""
    motor_map(pga, motor)

The map of a versor. With it, a motor can be combined with a camera or an affine map.
"""
motor_map(g::PGaGeometricSpace, motor::Similitude) = (m = decode_motion(g, motor); affine_map(g, m.rotation, m.translation))
"""
    homography(pga, H; output_space = pga)

The map `(x, 1) ↦ H (x, 1)` of homogeneous coordinates, for an invertible matrix H.
"""
function homography(g::PGaGeometricSpace, h::AbstractMatrix{<:Real}; output_space = g)
    f = PGaProjectiveMap(g, output_space, h)
    is_invertible(f.outermorphism) || throw(ArgumentError("The matrix of a homography must be invertible."))
    return f
end
"""
    pinhole_camera(pga, K, R = nothing, t = nothing; image_space = nothing)

The camera `(u, 1) ∝ K (R x + t)`, which maps to a space with one dimension less.

R and t take the coordinates of the world to those of the camera, which looks along its last axis. K is the calibration matrix.
"""
function pinhole_camera(g::PGaGeometricSpace, calibration, rotation = nothing, translation = nothing; image_space = nothing)
    n = dimensions(g)
    n >= 2 && size(calibration) == (n, n) || throw(DimensionMismatch("The calibration matrix must have the size $n×$n."))
    a = calibration * affine_matrix(n, rotation, translation, n)[1:n, :]
    f = PGaProjectiveMap(g, something(image_space, of_dimensions(g, n - 1)), a)
    rank(f.outermorphism) == n || throw(ArgumentError("The calibration and the rotation must be invertible."))
    return f
end

# -------------------------------------------------------------------------------------------------------- points

"""
    map_points(f, x)

The image of a point, or of the points in the columns of a matrix.
"""
function map_points(f::PGaProjectiveMap, x::AbstractMatrix{<:Real})
    a = map_matrix(f)
    n = size(a, 2) - 1
    size(x, 1) == n || throw(DimensionMismatch("expected points of $n numbers"))
    h = a[:, 1:n] * x .+ a[:, n+1]
    limit = tolerances(f.input_space).zero
    any(c -> abs(c[end]) <= limit * norm(c), eachcol(h)) && throw(ArgumentError("the image of a point lies at infinity"))
    return h[1:end-1, :] ./ h[end:end, :]
end
map_points(f::PGaProjectiveMap, x::AbstractVector{<:Real}) = vec(map_points(f, reshape(x, :, 1)))
map_points(f::PGaProjectiveMap, x::AbstractVector) = map_points(f, reduce(hcat, x))
(f::PGaProjectiveMap)(x) = map_points(f, x)
"""
    depths(f, x)

The last homogeneous coordinate of the image of a point, or of the points in the columns of a matrix. A camera sees a point if its depth is positive.
"""
depths(f::PGaProjectiveMap, x::AbstractMatrix{<:Real}) = (a = map_matrix(f); vec(a[end:end, 1:end-1] * x .+ a[end, end]))
depths(f::PGaProjectiveMap, x::AbstractVector{<:Real}) = only(depths(f, reshape(x, :, 1)))

# --------------------------------------------------------------------------------------------------------- flats

plain_blade(a::Subspace) = a
plain_blade(a::SubspaceTangent) = a.value
if_not_zero(g, a, map) = is_zero(plain_blade(a)) ? scalar_zero(g.space) : map(a)
"""
    map_flat(f, flat)

The image of a point, line or other flat in the main form, where vectors are planes.
"""
map_flat(f::PGaProjectiveMap, a) = if_not_zero(f.output_space, f.outermorphism(hodge_dual(a)), hodge_undual)
"""
    map_dual_flat(f, dual_flat)

The image of a flat in the dual form, where vectors are points.
"""
map_dual_flat(f::PGaProjectiveMap, a) = f.outermorphism(a)
"""
    pull_back_flat(f, flat)

All points whose image lies in a flat, in the main form: the line of sight of an image point, or the plane of an image line.
"""
pull_back_flat(f::PGaProjectiveMap, a) = transpose(f.outermorphism)(a)
"""
    pull_back_dual_flat(f, dual_flat)

All points whose image lies in a flat, in the dual form.
"""
pull_back_dual_flat(f::PGaProjectiveMap, a) = if_not_zero(f.input_space, transpose(f.outermorphism)(hodge_undual(a)), hodge_dual)

"""
    center(camera::PGaProjectiveMap)

The centre of a camera, which is the only point without an image.
"""
function center(f::PGaProjectiveMap)
    k = kernel(f.outermorphism)
    grade(k) == 1 || throw(ArgumentError("Only a camera has a centre."))
    c = vec(basis_matrix(k))
    abs(c[end]) > tolerances(f.input_space).zero ||
        throw(ArgumentError("The centre lies at infinity, so this is a parallel projection."))
    return c[1:end-1] / c[end]
end

# --------------------------------------------------------------------------------------------------------- parts

"""
    linear_part(f)

The matrix L of an affine map `x ↦ L x + t`, as an [`Outermorphism`](@ref) between the Euclidean spaces.

Its stretches, polar decomposition and pseudoinverse exist, but not those of the whole map, because the metric of PGA is degenerate.
"""
function linear_part(f::PGaProjectiveMap)
    is_affine(f) || throw(ArgumentError("Only an affine map has a linear part."))
    a = map_matrix(f)
    return Outermorphism(f.input_space.euclidean, f.output_space.euclidean, a[1:end-1, 1:end-1] / a[end, end])
end

"""
    camera_parameters(camera) -> (calibration, rotation, translation)

The calibration K, the rotation R and the translation t of a camera `(u, 1) ∝ K (R x + t)`, for example of a fitted one.

K is upper triangular, with a positive diagonal and the last number 1. The determinant of R is 1 for a camera of the three-dimensional space.
"""
function camera_parameters(f::PGaProjectiveMap)
    p = map_matrix(f)
    n = size(p, 1)
    size(p, 2) == n + 1 || throw(ArgumentError("Only a camera has a calibration."))
    p = p / norm(p)
    det(p[:, 1:n]) < 0 && isodd(n) && (p = -p)
    # The factorization M = K R comes from the QR factorization of the matrix with the opposite order of rows and columns.
    q, r = thin_qr(permutedims(p[n:-1:1, 1:n]))
    k, rotation = permutedims(r)[n:-1:1, n:-1:1], permutedims(q)[n:-1:1, :]
    signs = [x < 0 ? -1.0 : 1.0 for x in diag(k)]
    k, rotation = k .* signs', signs .* rotation
    minimum(diag(k)) > tolerances(f.input_space).rank * maximum(abs, k) ||
        throw(ArgumentError("This camera is a parallel projection, which has no calibration matrix."))
    return (calibration = triu(k) / k[end, end], rotation = rotation, translation = UpperTriangular(k) \ p[:, n+1])
end

"""
    try_to_motor(f)

The versor with the same effect on points, or `nothing` if the map is not a rigid motion or reflection.
"""
function try_to_motor(f::PGaProjectiveMap)
    a = map_matrix(f)
    is_affine(f) && size(a, 1) == size(a, 2) || return nothing
    linear = linear_part(f)
    is_isometry(linear) || return nothing
    g = f.output_space
    return compose(translation(g, a[1:end-1, end] / a[end, end]), euclidean_rotation(g, map_matrix(linear)))
end

"""
    interpolate(f::PGaProjectiveMap, g::PGaProjectiveMap, t)

The affine map between f at `t = 0` and g at `t = 1`, as for an [`Outermorphism`](@ref).
"""
function interpolate(f::PGaProjectiveMap, g::PGaProjectiveMap, t::Real)
    is_affine(f) && is_affine(g) || throw(ArgumentError(
        "Only affine maps can be interpolated, because the matrix of a homography has no fixed factor."))
    normalized(m) = Outermorphism(m.input_space.space, m.output_space.space, map_matrix(m) / map_matrix(m)[end, end])
    a = Matrix(interpolate(normalized(f), normalized(g), t))
    a[end, :] = [zeros(size(a, 2) - 1); 1.0]
    return PGaProjectiveMap(f.input_space, f.output_space, a)
end

"""
    compose(g::PGaProjectiveMap, f::PGaProjectiveMap)

The map "first f, then g". Also written `g ∘ f` or `g * f`.
"""
function compose(g::PGaProjectiveMap, f::PGaProjectiveMap)
    dimensions(f.output_space) == dimensions(g.input_space) ||
        throw(DimensionMismatch("The output space of the first map must be the input space of the second one."))
    return PGaProjectiveMap(f.input_space, g.output_space, map_matrix(g) * map_matrix(f))
end
Base.:∘(g::PGaProjectiveMap, f::PGaProjectiveMap) = compose(g, f)
Base.:*(g::PGaProjectiveMap, f::PGaProjectiveMap) = compose(g, f)
get_inverse(f::PGaProjectiveMap) = PGaProjectiveMap(f.output_space, f.input_space, get_inverse(f.outermorphism))
Base.inv(f::PGaProjectiveMap) = get_inverse(f)
