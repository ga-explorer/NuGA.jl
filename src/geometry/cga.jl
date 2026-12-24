# Conformal geometric algebra: the two models and the encoders of blades.
#
# The code of both models is written in null coordinates: a vector is v + w e_o + s e_∞ with a Euclidean part v. Only the functions
# of the next section know how a model writes such a vector. In C# and Python the two models are separate classes.

"""
    CanonicalCGaGeometricSpace(n)
    CanonicalCGaGeometricSpace(minkowski_space, euclidean_space)

The space ℝⁿ in conformal geometric algebra, with the diagonal metric and the basis `(e₁, …, e_n, e₊, e₋)`.

# Example

```julia
cga = CanonicalCGaGeometricSpace(3)
circle = opns_real_round(cga, [[1, 0, 0], [0, 1, 0], [-1, 0, 0]])     # through three points
c = decode_opns_round(cga, circle)
center(c), real_radius(c)                                              # ([0, 0, 0], 1)
moved = translation(cga, [0, 0, 5])(circle)
decode_opns_round_center(cga, moved)                                   # [0, 0, 5]
```
"""
struct CanonicalCGaGeometricSpace <: GeometricModel
    space::CanonicalQuadraticSpace
    euclidean::EuclideanQuadraticSpace
    CanonicalCGaGeometricSpace(space::CanonicalQuadraticSpace, euclidean::EuclideanQuadraticSpace = EuclideanQuadraticSpace(dimensions(space) - 2)) =
        (check_model_spaces(space, euclidean); new(space, euclidean))
end

"""
    WittCGaGeometricSpace(n)
    WittCGaGeometricSpace(minkowski_space, euclidean_space)

The space ℝⁿ in conformal geometric algebra, in a Witt basis: the null pair `(e_o, −e_∞)`, then `(e₁, …, e_n)`. It has the same
functions as [`CanonicalCGaGeometricSpace`](@ref), and points far from the origin lose no digits in the difference of two
coordinates.
"""
struct WittCGaGeometricSpace <: GeometricModel
    space::WittQuadraticSpace
    euclidean::EuclideanQuadraticSpace
    WittCGaGeometricSpace(space::WittQuadraticSpace, euclidean::EuclideanQuadraticSpace = EuclideanQuadraticSpace(dimensions(space) - 2)) =
        (check_model_spaces(space, euclidean); new(space, euclidean))
end

"""Either of the two conformal models."""
const CGaGeometricSpace = Union{CanonicalCGaGeometricSpace,WittCGaGeometricSpace}

function check_model_spaces(space::Space, euclidean::EuclideanQuadraticSpace)
    signature(space)[1:2] == (dimensions(space) - 1, 1) || throw(ArgumentError("The space must have the signature (n + 1, 1)."))
    dimensions(space) == dimensions(euclidean) + 2 || throw(DimensionMismatch("The Minkowski space must have two dimensions more than the Euclidean space."))
end

for (T, S) in ((:CanonicalCGaGeometricSpace, :CanonicalQuadraticSpace), (:WittCGaGeometricSpace, :WittQuadraticSpace))
    @eval begin
        $T(euclidean::EuclideanQuadraticSpace) = $T(minkowski($S, dimensions(euclidean) + 2), euclidean)
        $T(n::Integer) = $T(EuclideanQuadraticSpace(n))
        model_name(::$T) = $(string(T))
    end
end

"""The Minkowski space of dimension n + 2 that holds the blades."""
minkowski_space_base(g::CGaGeometricSpace) = g.space

# ------------------------------------------------------------------------------------------- coordinates of the two models

# The columns v + w e_o + s e_∞, for a matrix of Euclidean parts and vectors of coefficients
from_null_coordinates(::CanonicalCGaGeometricSpace, v, w, s) = [v; (s - w / 2)'; (s + w / 2)']
from_null_coordinates(::WittCGaGeometricSpace, v, w, s) = [w'; -s'; v]

# The Euclidean parts and the coefficients of e_o and e_∞ of the columns
function to_null_coordinates(g::CanonicalCGaGeometricSpace, m::AbstractVecOrMat)
    n, x = dimensions(g), m isa AbstractVector ? reshape(m, :, 1) : m
    return x[1:n, :], x[n+2, :] - x[n+1, :], (x[n+2, :] + x[n+1, :]) / 2
end
function to_null_coordinates(::WittCGaGeometricSpace, m::AbstractVecOrMat)
    x = m isa AbstractVector ? reshape(m, :, 1) : m
    return x[3:end, :], x[1, :], -x[2, :]
end

# Euclidean squared norms of the coordinates of e_o and e_∞
null_squared_norms(::CanonicalCGaGeometricSpace) = (0.5, 2.0)
null_squared_norms(::WittCGaGeometricSpace) = (1.0, 1.0)

# An orthogonal matrix of ℝⁿ as a matrix that keeps e_o and e_∞
embed_matrix(::CanonicalCGaGeometricSpace, r) = cat(r, eye(2); dims = (1, 2))
embed_matrix(::WittCGaGeometricSpace, r) = cat(eye(2), r; dims = (1, 2))

# One vector v + w e_o + s e_∞
null_vector(g::CGaGeometricSpace, v, w::Real, s::Real) = vec(from_null_coordinates(g, reshape(Float64.(v), :, 1), [Float64(w)], [Float64(s)]))
eo_vector(g::CGaGeometricSpace) = null_vector(g, zeros(dimensions(g)), 1, 0)
ei_vector(g::CGaGeometricSpace) = null_vector(g, zeros(dimensions(g)), 0, 1)

# The hyperplanes N[:, i]·x = d[i] are the vectors n + d e_∞.
plane_columns(g::CGaGeometricSpace, normals, d) = from_null_coordinates(g, normals, zeros(length(d)), Vector{Float64}(d))
plane_sign(::CGaGeometricSpace) = 1.0

# The sphere |x − c|² = ρ² as the vector c + e_o + ½(|c|² − ρ²) e_∞, which is a point for ρ = 0
sphere_vector(g::CGaGeometricSpace, c, squared_radius::Real) = null_vector(g, c, 1, (dot(c, c) - squared_radius) / 2)

# ------------------------------------------------------------------------------------------- basic elements

"""The null vector e_o of the origin."""
eo(g::CGaGeometricSpace, w::Real = 1.0) = vector(g.space, eo_vector(g), w)

"""The null vector e_∞ of infinity."""
ei(g::CGaGeometricSpace, w::Real = 1.0) = vector(g.space, ei_vector(g), w)

"""The blade `e₁ ∧ … ∧ e_n` in the conformal space."""
euclidean_pseudoscalar(g::CGaGeometricSpace, w::Real = 1.0) = euclidean_subspace(g, pseudoscalar(g.euclidean, w))

"""
    get_cga_euclidean_part(cga, blade)

The Euclidean parts of the basis vectors of a conformal blade as a blade of ℝⁿ.
"""
function get_cga_euclidean_part(g::CGaGeometricSpace, a::Subspace)
    grade(a) == 0 && return scalar(g.euclidean, weight(a))
    return subspace(g.euclidean, to_null_coordinates(g, basis_matrix(a))[1], weight(a))
end

"""
    point(cga, p, weight = 1)

The point p as the null vector `p + e_o + ½|p|² e_∞`.
"""
point(g::CGaGeometricSpace, p, w::Real = 1.0) = ipns_hyper_sphere(g, p, 0.0, w)

"""
    ipns_hyper_plane(cga, normal, δ, weight = 1)

The hyperplane `{x : n·x = δ}` as the vector `n + δ e_∞`.
"""
ipns_hyper_plane(g::CGaGeometricSpace, normal, δ::Real, w::Real = 1.0) =
    vector(g.space, null_vector(g, euclidean_vector(g, normal), 0, need_finite(δ, "distance")), w)

"""
    ipns_hyper_sphere(cga, center, squared_radius, weight = 1)

The sphere as the vector `c + e_o + ½(|c|² − ρ²) e_∞`. A negative squared radius gives an imaginary sphere.
"""
ipns_hyper_sphere(g::CGaGeometricSpace, c, squared_radius::Real, w::Real = 1.0) =
    vector(g.space, sphere_vector(g, euclidean_vector(g, c), need_finite(squared_radius, "squared radius")), w)

"""
    opns_round_seed(cga, center, squared_radius, weight = 1)

The vector `c + e_o + ½(|c|² + ρ²) e_∞` that starts the outer product of a round.
"""
opns_round_seed(g::CGaGeometricSpace, c, squared_radius::Real, w::Real = 1.0) = ipns_hyper_sphere(g, c, -squared_radius, w)

# ------------------------------------------------------------------------------------------- blades in the OPNS encoding

"""
    opns_direction(cga, attitude, weight = 1)

The direction `E ∧ e_∞` of a Euclidean blade E.
"""
function opns_direction(g::CGaGeometricSpace, attitude::Subspace, w::Real = 1.0)
    k, size_ei = grade(attitude), sqrt(null_squared_norms(g)[2])
    e = [basis_matrix(attitude) zeros(dimensions(g))]
    m = from_null_coordinates(g, e, zeros(k + 1), [zeros(k); 1 / size_ei])
    return subspace(g.space, m, w * weight(attitude) * size_ei; assume_orthonormal = true)
end

"""
    opns_flat(cga, center, attitude, weight = 1)

The flat `c ∧ E ∧ e_∞` through a point c with the directions of a Euclidean blade E: a line for grade 1, a plane for grade 2.
"""
function opns_flat(g::CGaGeometricSpace, center, attitude::Subspace, w::Real = 1.0)
    c, k = euclidean_vector(g, center), grade(attitude)
    e = [c basis_matrix(attitude) zeros(dimensions(g))]
    m = from_null_coordinates(g, e, [1.0; zeros(k + 1)], [dot(c, c) / 2; zeros(k); 1.0])
    return subspace(g.space, m, w * weight(attitude))
end

"""
    opns_round(cga, center, attitude, squared_radius, weight = 1)

The round `(e_o + c + ½(|c|² + ρ²) e_∞) ∧ T_c[E]`: the sphere, circle or point pair with this centre in the flat of the directions E.
A Euclidean blade of grade 1 gives a point pair, of grade 2 a circle, and of grade n a sphere.
"""
function opns_round(g::CGaGeometricSpace, center, attitude::Subspace, squared_radius::Real, w::Real = 1.0)
    c = euclidean_vector(g, center)
    v, weights, infinities, factor = round_frame(c, basis_matrix(attitude), need_finite(squared_radius, "squared radius"), null_squared_norms(g)...)
    return subspace(g.space, from_null_coordinates(g, v, weights, infinities), factor * weight(attitude) * w; assume_orthonormal = true)
end

"""
    opns_tangent(cga, center, attitude, weight = 1)

The tangent `c ∧ T_c[E]`: a round of radius zero.
"""
opns_tangent(g::CGaGeometricSpace, center, attitude::Subspace, w::Real = 1.0) = opns_round(g, center, attitude, 0.0, w)

"""The flat through a list of points in the OPNS encoding."""
opns_flat_from_points(g::CGaGeometricSpace, points) = flat_from_points_with(opns_flat, g, points)

"""The sphere, circle or point pair through a list of points in the OPNS encoding."""
opns_real_round(g::CGaGeometricSpace, points) = round_from_points_with(opns_round, g, points, 1)

"""The imaginary round with the centre and size of [`opns_real_round`](@ref) and a negative squared radius."""
opns_imaginary_round(g::CGaGeometricSpace, points) = round_from_points_with(opns_round, g, points, -1)

function flat_from_points_with(encoder, g::CGaGeometricSpace, points)
    attitude, center = get_affine_flat_attitude_center(g.euclidean, points)
    return encoder(g, center, attitude)
end
function round_from_points_with(encoder, g::CGaGeometricSpace, points, sign::Int)
    attitude, center, radius = get_subspace_sphere(g.euclidean, points)
    return encoder(g, center, attitude, sign * radius^2)
end

# ------------------------------------------------------------------------------------------- blades in the IPNS encoding

"""
    ipns_direction(cga, attitude, weight = 1)

The direction of a Euclidean blade in the IPNS encoding.
"""
ipns_direction(g::CGaGeometricSpace, attitude::Subspace, w::Real = 1.0) =
    opns_direction(g, ga_dual(attitude, isodd(dimensions(g)) ? -1.0 : 1.0), w)

"""
    ipns_flat(cga, center, attitude, weight = 1)
    ipns_flat_from_normal(cga, δ, normal, weight = 1)

The flat as the outer product of hyperplanes `aᵢ + (c·aᵢ) e_∞` over a basis of the dual of the attitude. The second function takes the
dual blade itself: the hyperplane of its first basis vector has the signed distance δ from the origin and the others contain the
origin.
"""
function ipns_flat(g::CGaGeometricSpace, center, attitude::Subspace, w::Real = 1.0)
    c = euclidean_vector(g, center)
    normal = ga_dual(attitude, iseven(grade(attitude)) ? -1.0 : 1.0)
    return hyper_planes_blade(g, normal, basis_matrix(normal)' * c, w)
end
@doc (@doc ipns_flat)
ipns_flat_from_normal(g::CGaGeometricSpace, δ::Real, normal::Subspace, w::Real = 1.0) =
    hyper_planes_blade(g, normal, [i == 1 ? need_finite(δ, "distance") : 0.0 for i in 1:grade(normal)], w)

hyper_planes_blade(g::CGaGeometricSpace, normal::Subspace, d, w::Real) = grade(normal) == 0 ? scalar(g.space, w * weight(normal)) :
    subspace(g.space, plane_columns(g, basis_matrix(normal), d), w * weight(normal))

"""
    ipns_round(cga, center, attitude, squared_radius, weight = 1)

The round of [`opns_round`](@ref) in the IPNS encoding.
"""
ipns_round(g::CGaGeometricSpace, center, attitude::Subspace, squared_radius::Real, w::Real = 1.0) =
    opns_round(g, center, ga_dual(attitude, -1.0), -squared_radius, w)

"""
    ipns_tangent(cga, center, attitude, weight = 1)

The tangent of [`opns_tangent`](@ref) in the IPNS encoding.
"""
ipns_tangent(g::CGaGeometricSpace, center, attitude::Subspace, w::Real = 1.0) = opns_tangent(g, center, ga_dual(attitude, -1.0), w)

"""The flat through a list of points in the IPNS encoding."""
ipns_flat_from_points(g::CGaGeometricSpace, points) = flat_from_points_with(ipns_flat, g, points)

"""The sphere, circle or point pair through a list of points in the IPNS encoding."""
ipns_real_round(g::CGaGeometricSpace, points) = round_from_points_with(ipns_round, g, points, 1)

"""The imaginary round of [`opns_imaginary_round`](@ref) in the IPNS encoding."""
ipns_imaginary_round(g::CGaGeometricSpace, points) = round_from_points_with(ipns_round, g, points, -1)
