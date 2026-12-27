# NuGA.Geometry: projective, conformal and affine geometry

Written by `docs/make_reference.jl` from the docstrings.

- [`src/geometry/affine.jl`](#srcgeometryaffinejl)
- [`src/geometry/calculus.jl`](#srcgeometrycalculusjl)
- [`src/geometry/cga.jl`](#srcgeometrycgajl)
- [`src/geometry/cga_versors.jl`](#srcgeometrycga_versorsjl)
- [`src/geometry/components.jl`](#srcgeometrycomponentsjl)
- [`src/geometry/decoders.jl`](#srcgeometrydecodersjl)
- [`src/geometry/models.jl`](#srcgeometrymodelsjl)
- [`src/geometry/motion_models.jl`](#srcgeometrymotion_modelsjl)
- [`src/geometry/motions.jl`](#srcgeometrymotionsjl)
- [`src/geometry/pga.jl`](#srcgeometrypgajl)
- [`src/geometry/projective_maps.jl`](#srcgeometryprojective_mapsjl)

## src/geometry/affine.jl

Affine subspaces of ℝⁿ: the C# class AffineSubspace.

### AffineSubspace

    AffineSubspace(origin, directions)

The affine subspace `{origin + v : v in directions}`, for example a line or a plane. `directions` is a `Subspace` of a
Euclidean space; it holds an orthonormal basis of the directions and a weight.

### affine_subspace_from_points

    affine_subspace_from_points(space, points, k)

The k-dimensional affine subspace with the smallest sum of squared distances to the points (principal component analysis). Its
origin is the centroid.

### origin

The point that the subspace is stored with.

### linear_subspace_base

The Euclidean blade of the directions.

### ambient_dimension

The dimension n of the space ℝⁿ around the subspace.

### to_local_coordinates

    to_local_coordinates(affine_subspace, point)

Coordinates of the projection of the point in the basis of the directions, measured from the origin of the subspace.

### to_global_coordinates

The point with the given coordinates in the basis of the directions. Alias: `to_world_coordinates`.

### project

    project(affine_subspace, point)

The nearest point of the subspace.

### project_clamped

    project_clamped(affine_subspace, point, lower, upper)

The nearest point of the box `lower ≤ y ≤ upper` in local coordinates, for example the nearest point of a line segment.

### distance

    distance(affine_subspace, point)
    distance(affine_subspace, other)

The Euclidean distance to a point, or the smallest distance between two affine subspaces.

### translate

    translate(affine_subspace, t)

The subspace moved by the vector t.

### transform

    transform(affine_subspace, rotation_matrix, t)

The image under `x -> R x + t`.

### hodge_dual

    hodge_dual(affine_subspace)

The normal space through the same origin.

### is_parallel_to

True if all principal angles between the directions are below the tolerance in radians.

### is_orthogonal_to

    is_orthogonal_to(a::AffineSubspace, b::AffineSubspace, angle_tolerance = 1e-5)

True if the smallest principal angle between the directions is π/2 up to the tolerance in radians.

## src/geometry/calculus.jl

Versors, blades and decoders of the geometric spaces for arguments with rates.

### GeometryCalculus

    GeometryCalculus(model, count)
    GeometryCalculus(model, x)

A geometric space whose versors, encoders and decoders accept arguments with rates along `count` directions, or along the directions of a tangent x.

Positions and directions are vectors, plain or as a `VectorTangent` of the Euclidean space. Numbers and angles are plain or a
`ScalarJet`. Blades are plain or a `SubspaceTangent`. Plain arguments count as constants. The functions have the names of the
functions of the space.

# Example

```julia
pga = PGaGeometricSpace(3)
# How the point of a line nearest to the origin moves with a point of the line
jacobian(p -> (g = GeometryCalculus(pga, p); decode_center(g, line(g, p, [0, 0, 1]))), SpaceVector(pga.euclidean, [1.0, 2.0, 5.0]))
```

### decode_ipns_hyper_plane

    decode_ipns_hyper_plane(calculus, plane)

Normal and distance of an IPNS hyperplane `n + δ e_∞` with rates, as a named tuple.

The `CGaBladeComponents` of a hyperplane in the IPNS encoding. The centre is the point nearest to the probe point.

## src/geometry/cga.jl

Conformal geometric algebra: the two models and the encoders of blades.

### CanonicalCGaGeometricSpace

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

### WittCGaGeometricSpace

    WittCGaGeometricSpace(n)
    WittCGaGeometricSpace(minkowski_space, euclidean_space)

The space ℝⁿ in conformal geometric algebra, in a Witt basis: the null pair `(e_o, −e_∞)`, then `(e₁, …, e_n)`. It has the same
functions as `CanonicalCGaGeometricSpace`, and points far from the origin lose no digits in the difference of two
coordinates.

### CGaGeometricSpace

Either of the two conformal models.

### minkowski_space_base

The Minkowski space of dimension n + 2 that holds the blades.

### eo

The null vector e_o of the origin.

### ei

The null vector e_∞ of infinity.

### euclidean_pseudoscalar

The blade `e₁ ∧ … ∧ e_n` in the conformal space.

### get_cga_euclidean_part

    get_cga_euclidean_part(cga, blade)

The Euclidean parts of the basis vectors of a conformal blade as a blade of ℝⁿ.

### point

    point(cga, p, weight = 1)

The point p as the null vector `p + e_o + ½|p|² e_∞`.

    point(pga, p, weight = 1)

The point p as the blade `(e₁ − p₁e₀) ∧ … ∧ (e_n − p_n e₀)`.

### ipns_hyper_plane

    ipns_hyper_plane(cga, normal, δ, weight = 1)

The hyperplane `{x : n·x = δ}` as the vector `n + δ e_∞`.

### ipns_hyper_sphere

    ipns_hyper_sphere(cga, center, squared_radius, weight = 1)

The sphere as the vector `c + e_o + ½(|c|² − ρ²) e_∞`. A negative squared radius gives an imaginary sphere.

### opns_round_seed

    opns_round_seed(cga, center, squared_radius, weight = 1)

The vector `c + e_o + ½(|c|² + ρ²) e_∞` that starts the outer product of a round.

### opns_direction

    opns_direction(cga, attitude, weight = 1)

The direction `E ∧ e_∞` of a Euclidean blade E.

### opns_flat

    opns_flat(cga, center, attitude, weight = 1)

The flat `c ∧ E ∧ e_∞` through a point c with the directions of a Euclidean blade E: a line for grade 1, a plane for grade 2.

### opns_round

    opns_round(cga, center, attitude, squared_radius, weight = 1)

The round `(e_o + c + ½(|c|² + ρ²) e_∞) ∧ T_c[E]`: the sphere, circle or point pair with this centre in the flat of the directions E.
A Euclidean blade of grade 1 gives a point pair, of grade 2 a circle, and of grade n a sphere.

### opns_tangent

    opns_tangent(cga, center, attitude, weight = 1)

The tangent `c ∧ T_c[E]`: a round of radius zero.

### opns_flat_from_points

The flat through a list of points in the OPNS encoding.

### opns_real_round

The sphere, circle or point pair through a list of points in the OPNS encoding.

### opns_imaginary_round

The imaginary round with the centre and size of `opns_real_round` and a negative squared radius.

### ipns_direction

    ipns_direction(cga, attitude, weight = 1)

The direction of a Euclidean blade in the IPNS encoding.

### ipns_flat

    ipns_flat(cga, center, attitude, weight = 1)
    ipns_flat_from_normal(cga, δ, normal, weight = 1)

The flat as the outer product of hyperplanes `aᵢ + (c·aᵢ) e_∞` over a basis of the dual of the attitude. The second function takes the
dual blade itself: the hyperplane of its first basis vector has the signed distance δ from the origin and the others contain the
origin.

### ipns_flat_from_normal

Same function as above.

### ipns_round

    ipns_round(cga, center, attitude, squared_radius, weight = 1)

The round of `opns_round` in the IPNS encoding.

### ipns_tangent

    ipns_tangent(cga, center, attitude, weight = 1)

The tangent of `opns_tangent` in the IPNS encoding.

### ipns_flat_from_points

The flat through a list of points in the IPNS encoding.

### ipns_real_round

The sphere, circle or point pair through a list of points in the IPNS encoding.

### ipns_imaginary_round

The imaginary round of `opns_imaginary_round` in the IPNS encoding.

## src/geometry/cga_versors.jl

Conformal maps as similitudes of the Minkowski space. The rigid motions are in models.jl.

### transversion

    transversion(cga, v)

The special conformal transformation `1 − v e_o`: an inversion in the unit sphere, a translation, and the inversion again.

### dilation

    scaling(cga, s)
    scaling(cga, center, s)
    dilation(cga, s, center)

The map `x -> c + s (x − c)` for a scale s > 0. The centre is the origin by default.

### scaling

Same function as above.

### euclidean_similitude

    euclidean_similitude(cga, f)

The conformal form of a `Similitude` of ℝⁿ. A negative scale adds the reflection `x -> −x` in the origin.

### origin_reflection

The map `x -> −x` as the versor `e_o ∧ e_∞`.

### spherical_inversion

    spherical_inversion(cga, center, squared_radius)

The inversion in a sphere.

### circle_reflection

    circle_reflection(cga, center, squared_radius, plane, δ)

The reflection in the circle where a sphere meets the hyperplane `n·x = δ`. The plane is given by its Euclidean blade of grade n − 1 or
by its normal.

### circular_rotation

    circular_rotation(cga, center, squared_radius, plane, δ, θ)
    circular_rotation(cga, center, radius, normal, θ)

The conformal rotation by θ radians about a circle, which moves points around the circle on orbits that are circles themselves. The
circle is the intersection of a sphere with the hyperplane `n·x = δ` (see `circle_reflection`), or the circle of the given
centre, radius and normal vector.

### pga_rigid_body_motion

    scaled_rigid_body_motion(cga, s, t, plane, δ, θ)
    pga_rigid_body_motion(cga, t, plane, δ, θ)

The map `x -> s R(x) + t`. R turns by θ radians in the plane of a Euclidean blade of grade 2 about the flat through `δ u`, where u is
the first basis vector of the blade. The second function has s = 1.

### scaled_rigid_body_motion

Same function as above.

### loxodromic_transformation

    loxodromic_transformation(cga, a, b, factor)
    loxodromic_transformation(cga, direction, distance, s)

The first form moves points from the fixed point a to the fixed point b, with a rate that grows with the factor. The second form is the
map `x -> s x + d u` with the unit vector u of the direction.

### musical_isomorphism

    musical_isomorphism(cga)
    musical_isomorphism_matrix(cga)

The reflection in `e_o + e_∞`, which exchanges `e_o` and `−e_∞`: it maps a blade to the blade that acts on it through the Euclidean scalar
product of the coordinates.

### musical_isomorphism_matrix

Same function as above.

### euclidean_rotation

Alias of `euclidean_rotation`, the name in the C# conformal classes.

    euclidean_rotation(model, matrix)

The rotation (or rotation with reflection) `x -> R x` about the origin for an orthogonal matrix.

### euclidean_rotation_2d

Alias of `euclidean_rotation_2d`, the name in the C# conformal classes.

Counterclockwise rotation of the plane ℝ² about the origin by θ radians.

### euclidean_rotation_3d

Alias of `euclidean_rotation_3d`, the name in the C# conformal classes.

Alias of `euclidean_rotation_from_axis_angle_3d`, the name in the C# conformal classes.

Rotation of ℝ³ about an axis through the origin by θ radians, in the right-hand sense. Alias: `euclidean_rotation_from_axis_angle_3d`.

Alias of `euclidean_rotation_3d`.

### euclidean_rotation_around_axis_3d

Alias of `euclidean_rotation_around_axis_3d`, the name in the C# conformal classes.

Rotation of ℝ³ by θ radians about the axis through a point, in the right-hand sense.

### euclidean_rotation_around_point_2d

Alias of `euclidean_rotation_around_point_2d`, the name in the C# conformal classes.

Counterclockwise rotation of the plane ℝ² about a point by θ radians.

### euclidean_rotation_from_axis_angle_3d

Same function as above.

### euclidean_rotation_from_plane_angle

Alias of `euclidean_rotation_from_plane_angle`, the name in the C# conformal classes.

    euclidean_rotation_from_plane_angle(model, plane, θ)
    euclidean_rotation_from_plane_angle(model, u, v, θ)

Rotation about the origin by θ radians in the plane of a Euclidean blade of grade 2, in the sense of its orientation, or in the
plane of two vectors, from u towards v.

### euclidean_rotation_from_quaternion_3d

Alias of `euclidean_rotation_from_quaternion_3d`, the name in the C# conformal classes.

    euclidean_rotation_from_quaternion_3d(model, q)

The rotation of a quaternion. A `Quaternion` gives the rotation `x -> q(x)`. Four numbers
`(w, x, y, z)` are read in the common convention with the vector part `+sin(θ/2) axis`.

### glide_reflection

Alias of `glide_reflection`, the name in the C# conformal classes.

    glide_reflection(model, normal, δ, t)

Reflection in a hyperplane (see `hyper_plane_reflection`) together with a translation along it.

### hyper_plane_reflection

Alias of `hyper_plane_reflection`, the name in the C# conformal classes.

    hyper_plane_reflection(model, normal, δ)

Reflection in the hyperplane with this normal. In CGA it is `{x : n·x = δ}`. In PGA it is the vector `n + δ e₀`, which is
`{x : n·x = −δ}`; this is the sign of the C# library.

### line_reflection_3d

Alias of `line_reflection_3d`, the name in the C# conformal classes.

The half-turn of ℝ³ about the line through a point.

### motor_from_dual_quaternion_3d

Alias of `motor_from_dual_quaternion_3d`, the name in the C# conformal classes.

    motor_from_dual_quaternion_3d(model, q)

The rigid motion of a `DualQuaternion`.

### motor_to_align_planes

Alias of `motor_to_align_planes`, the name in the C# conformal classes.

    motor_to_align_planes(model, normal_a, δ_a, normal_b, δ_b)

A rigid motion that takes the oriented hyperplane A to the oriented hyperplane B: the reflection in A and then in the bisector.
For opposite normals it is a half-turn in the plane halfway between them. The signs of δ are those of
`hyper_plane_reflection`.

### origin_hyper_plane_reflection

Alias of `origin_hyper_plane_reflection`, the name in the C# conformal classes.

Reflection in the hyperplane through the origin with this normal.

### pga_euclidean_rotation

Same function as above.

### pga_euclidean_rotation_2d

Same function as above.

### pga_euclidean_rotation_3d

Same function as above.

### pga_euclidean_rotation_around_axis_3d

Same function as above.

### pga_euclidean_rotation_around_point_2d

Same function as above.

### pga_euclidean_rotation_from_axis_angle_3d

Same function as above.

### pga_euclidean_rotation_from_plane_angle

Same function as above.

### pga_euclidean_rotation_from_quaternion_3d

Same function as above.

### pga_glide_reflection

Same function as above.

### pga_hyper_plane_reflection

Same function as above.

### pga_line_reflection_3d

Same function as above.

### pga_motor_from_dual_quaternion_3d

Same function as above.

### pga_motor_to_align_planes

Same function as above.

### pga_origin_hyper_plane_reflection

Same function as above.

### pga_point_reflection

Alias of `point_reflection`, the name in the C# conformal classes.

The reflection `x -> 2p − x` in a point.

### pga_screw_motion_3d

Alias of `screw_motion_3d`, the name in the C# conformal classes.

    screw_motion_3d(model, point, axis, θ, distance)

Rotation of ℝ³ by θ radians about the axis through a point, together with a translation along the axis.

### pga_translation

Alias of `translation`, the name in the C# conformal classes.

    translation(model, t)

The translation `x -> x + t`.

### pga_translation_from_points

Alias of `translation_from_points`, the name in the C# conformal classes.

The translation that takes one point to another.

### point_reflection

Same function as above.

### screw_motion_3d

Same function as above.

### translation

Same function as above.

### translation_from_points

Same function as above.

## src/geometry/components.jl

The Euclidean description of a conformal blade: the C# structs CanonicalCGaBladeComponents and WittCGaBladeComponents.

### CGaBladeKind

    CGaBladeKind

The kind of a conformal blade: `DIRECTION`, `TANGENT`, `FLAT`, `ROUND`, or `UNDEFINED`.

### CGaBladeComponents

    CGaBladeComponents{G}

What a conformal blade means in ℝⁿ: its `kind`, its weighted attitude (a Euclidean blade with the directions) or its normal
(the dual blade), its `center` and its `squared_radius`. The decoders such as `decode_opns_blade` return
it. `get_opns_blade(c)` and `get_ipns_blade(c)` turn it back into a blade.

Aliases: `CanonicalCGaBladeComponents`, `WittCGaBladeComponents`.

### CanonicalCGaBladeComponents

Components of a blade of a `CanonicalCGaGeometricSpace`.

### WittCGaBladeComponents

Components of a blade of a `WittCGaGeometricSpace`.

### direction_from_attitude

    direction_from_attitude(cga, blade)
    direction_from_normal(cga, blade)

Components of a direction with this Euclidean attitude, or with the dual blade.

### direction_from_normal

Same function as above.

### flat_from_attitude

    flat_from_attitude(cga, blade, center)
    flat_from_normal(cga, blade, center)

Components of a flat through a point.

### flat_from_normal

Same function as above.

### tangent_from_attitude

    tangent_from_attitude(cga, blade, center)
    tangent_from_normal(cga, blade, center)

Components of a tangent at a point.

### tangent_from_normal

Same function as above.

### round_from_attitude

    round_from_attitude(cga, blade, center, squared_radius)
    round_from_normal(cga, blade, center, squared_radius)

Components of a round with this centre and squared radius.

### round_from_normal

Same function as above.

### cga_space

The conformal model of the components.

### kind

The `CGaBladeKind` of the components.

### center

    center(components)

The centre of a round, the point of a tangent, or a point of a flat. It is zero for a direction.

    center(camera::PGaProjectiveMap)

The centre of a camera, which is the only point without an image.

### squared_radius

    squared_radius(components)

The squared radius of a round, negative for an imaginary round, and zero for the other kinds.

### signed_radius

The square root of the size of the squared radius, with the sign of the squared radius.

### real_radius

The square root of the size of the squared radius.

### is_direction

    is_direction(components)
    is_direction(cga, blade)

True for a direction.

### is_flat

    is_flat(components)
    is_flat(cga, blade)

True for a flat.

### is_tangent

    is_tangent(components)
    is_tangent(cga, blade)

True for a tangent.

### is_round

    is_round(components)
    is_round(cga, blade)

True for a round.

### is_real_round

True for a round with a squared radius that is not negative.

### is_imaginary_round

True for a round with a negative squared radius.

### get_weight

The weight of the blade: the magnitude of its attitude.

### get_cga_attitude

    get_vga_attitude(components; normalize = false)
    get_cga_attitude(components; normalize = false)

The blade of the directions, in ℝⁿ or in the conformal space.

### get_vga_attitude

Same function as above.

### get_cga_normal

    get_vga_normal(components; normalize = false)
    get_cga_normal(components; normalize = false)

The dual blade of the attitude, in ℝⁿ or in the conformal space.

### get_vga_normal

Same function as above.

### is_same_as

    is_same_as(a, b; normalize = false, tolerance = 1e-12)

True if the components have the same kind, centre, squared radius and attitude. With `normalize` the size of the weights is ignored.

### is_same_as_unoriented

    is_same_as_unoriented(a, b; normalize = false)

`is_same_as` without the orientation of the attitudes, with the equivalence tolerance of the space.

### is_attitude_same_as

    is_attitude_same_as(components, attitude; normalize = false)

True if the attitude is this Euclidean blade.

### get_ipns_direction_blade

The direction with the attitude of the components in the IPNS encoding.

### get_opns_direction_blade

Same function as above.

### get_ipns_flat_blade

The flat with the centre and attitude of the components in the IPNS encoding.

### get_opns_flat_blade

Same function as above.

### get_ipns_tangent_blade

The tangent with the centre and attitude of the components in the IPNS encoding.

### get_opns_tangent_blade

Same function as above.

### get_ipns_round_blade

The round with the centre and attitude of the components in the IPNS encoding. The second argument replaces the squared radius.

### get_opns_round_blade

Same function as above.

### get_ipns_blade

The blade that the components describe in the IPNS encoding.

### get_opns_blade

Same function as above.

### get_point_pair_endpoints

    get_point_pair_endpoints(components) -> (a, b)

The two points of a point pair, `c ± ρ d` with the unit direction d of the attitude. A tangent gives its point twice.

### get_supporting_simplex_points

    get_supporting_simplex_points(components, radius = real radius or 1)

The k + 1 corners of a regular simplex around the centre in an attitude of grade k. They span the flat, or lie on the round.

### get_supporting_points

    get_supporting_points(components, count, radius = real radius or 1)

Points on the sphere with this radius around the centre in the attitude: the simplex for k + 1 points, equal angles on a circle, a
Fibonacci spiral on a sphere, and a Halton sequence for higher grades. For grade 1 they are the two ends of a real point pair in turn, or
equal steps along the segment.

## src/geometry/decoders.jl

Decoders of conformal blades.

### get_blade_kind

    get_blade_kind(cga, blade)
    get_opns_blade_kind(cga, blade)
    get_ipns_blade_kind(cga, blade)

The `CGaBladeKind` of a blade. The first function accepts both encodings. The other two raise an error for a flat in the other
encoding.

### get_ipns_blade_kind

Same function as above.

### get_opns_blade_kind

Same function as above.

### is_round_or_tangent

    is_round_or_tangent(cga, blade)

True for a round or a tangent, the blades with a centre.

### is_point_or_hyper_sphere

True for a point or a sphere in either encoding.

### is_hyper_plane

True for a hyperplane in either encoding.

### is_ipns_direction

True for a direction (its form is the same in both encodings).

### is_opns_direction

Same function as above.

### is_ipns_flat

True for a flat in the IPNS encoding.

### is_opns_flat

Same function as above.

### is_ipns_tangent

True for a tangent.

### is_opns_tangent

Same function as above.

### is_ipns_round

True for a round.

### is_opns_round

Same function as above.

### is_ipns_round_or_tangent

True for a round or a tangent.

### is_opns_round_or_tangent

Same function as above.

### is_ipns_hyper_plane

True for a hyperplane in the IPNS encoding.

### is_opns_hyper_plane

Same function as above.

### is_ipns_hyper_sphere

True for a sphere in the IPNS encoding.

### is_opns_hyper_sphere

Same function as above.

### is_ipns_point_or_hyper_sphere

True for a point or a sphere in the IPNS encoding.

### is_opns_point_or_hyper_sphere

Same function as above.

### decode_opns_direction_vga_attitude

The attitude of a direction in the OPNS encoding, as a blade of ℝⁿ.

### decode_opns_flat_vga_attitude

Same function as above.

### decode_opns_hyper_plane_vga_attitude

Same function as above.

### decode_opns_hyper_sphere_vga_attitude

Same function as above.

### decode_opns_round_vga_attitude

Same function as above.

### decode_opns_tangent_vga_attitude

Same function as above.

### decode_opns_direction_vga_normal

The normal of a direction in the OPNS encoding, as a blade of ℝⁿ.

### decode_opns_flat_vga_normal

Same function as above.

### decode_opns_hyper_plane_vga_normal

Same function as above.

### decode_opns_hyper_sphere_vga_normal

Same function as above.

### decode_opns_round_vga_normal

Same function as above.

### decode_opns_tangent_vga_normal

Same function as above.

### decode_ipns_direction_vga_normal

The normal of a direction in the IPNS encoding, as a blade of ℝⁿ.

### decode_ipns_flat_vga_normal

Same function as above.

### decode_ipns_hyper_plane_vga_normal

Same function as above.

### decode_ipns_hyper_sphere_vga_normal

Same function as above.

### decode_ipns_round_vga_normal

Same function as above.

### decode_ipns_tangent_vga_normal

Same function as above.

### decode_ipns_direction_vga_attitude

The attitude of a direction in the IPNS encoding, as a blade of ℝⁿ.

### decode_ipns_flat_vga_attitude

Same function as above.

### decode_ipns_hyper_plane_vga_attitude

Same function as above.

### decode_ipns_hyper_sphere_vga_attitude

Same function as above.

### decode_ipns_round_vga_attitude

Same function as above.

### decode_ipns_tangent_vga_attitude

Same function as above.

### decode_opns_direction_cga_attitude

The attitude of a direction in the OPNS encoding, as a blade of the conformal space.

### decode_opns_flat_cga_attitude

Same function as above.

### decode_opns_hyper_plane_cga_attitude

Same function as above.

### decode_opns_hyper_sphere_cga_attitude

Same function as above.

### decode_opns_round_cga_attitude

Same function as above.

### decode_opns_tangent_cga_attitude

Same function as above.

### decode_opns_direction_cga_normal

The normal of a direction in the OPNS encoding, as a blade of the conformal space.

### decode_opns_flat_cga_normal

Same function as above.

### decode_opns_hyper_plane_cga_normal

Same function as above.

### decode_opns_hyper_sphere_cga_normal

Same function as above.

### decode_opns_round_cga_normal

Same function as above.

### decode_opns_tangent_cga_normal

Same function as above.

### decode_ipns_direction_cga_attitude

The attitude of a direction in the IPNS encoding, as a blade of the conformal space.

### decode_ipns_flat_cga_attitude

Same function as above.

### decode_ipns_hyper_plane_cga_attitude

Same function as above.

### decode_ipns_hyper_sphere_cga_attitude

Same function as above.

### decode_ipns_round_cga_attitude

Same function as above.

### decode_ipns_tangent_cga_attitude

Same function as above.

### decode_ipns_direction_cga_normal

The normal of a direction in the IPNS encoding, as a blade of the conformal space.

### decode_ipns_flat_cga_normal

Same function as above.

### decode_ipns_hyper_plane_cga_normal

Same function as above.

### decode_ipns_hyper_sphere_cga_normal

Same function as above.

### decode_ipns_round_cga_normal

Same function as above.

### decode_ipns_tangent_cga_normal

Same function as above.

### decode_opns_blade_vga_attitude

The attitude in ℝⁿ of an OPNS blade of any kind.

### decode_opns_blade_vga_normal

The normal in ℝⁿ of an OPNS blade of any kind.

### decode_opns_blade_cga_attitude

The attitude of an OPNS blade of any kind in the conformal space.

### decode_opns_blade_cga_normal

The normal of an OPNS blade of any kind in the conformal space.

### decode_ipns_blade_vga_normal

The normal in ℝⁿ of an IPNS blade of any kind.

### decode_ipns_blade_vga_attitude

The attitude in ℝⁿ of an IPNS blade of any kind.

### decode_ipns_blade_cga_attitude

The attitude of an IPNS blade of any kind in the conformal space.

### decode_ipns_blade_cga_normal

The normal of an IPNS blade of any kind in the conformal space.

### decode_ipns_flat_center

    decode_opns_flat_center(cga, blade, probe = origin)
    decode_ipns_flat_center(cga, blade, probe = origin)

The point of a flat that is nearest to a probe point.

### decode_opns_flat_center

Same function as above.

### decode_ipns_hyper_plane_center

    decode_opns_hyper_plane_center(cga, blade, probe = origin)
    decode_ipns_hyper_plane_center(cga, blade, probe = origin)

The point of a hyperplane that is nearest to a probe point.

### decode_opns_hyper_plane_center

Same function as above.

### decode_opns_tangent_center

The point of a tangent in the OPNS encoding.

### decode_ipns_tangent_center

The point of a tangent in the IPNS encoding.

### decode_opns_round_center

The centre of a round in the OPNS encoding.

### decode_ipns_round_center

The centre of a round in the IPNS encoding.

### decode_opns_round_squared_radius

The squared radius of a round in the OPNS encoding.

### decode_ipns_round_squared_radius

The squared radius of a round in the IPNS encoding.

### decode_opns_round_center_and_squared_radius

The named tuple `(center, squared_radius)` of a round in the OPNS encoding.

### decode_ipns_round_center_and_squared_radius

The named tuple `(center, squared_radius)` of a round in the IPNS encoding.

### decode_ipns_hyper_sphere_center

The centre of a sphere in the IPNS encoding.

### decode_ipns_hyper_sphere_squared_radius

The squared radius of a sphere in the IPNS encoding.

### decode_ipns_hyper_sphere_weight_and_center

The named tuple `(weight, center)` of a sphere in the IPNS encoding.

### decode_ipns_hyper_sphere_center_and_squared_radius

The named tuple `(center, squared_radius)` of a sphere in the IPNS encoding.

### decode_opns_hyper_sphere_center

The center of a sphere in the OPNS encoding.

### decode_opns_hyper_sphere_center_and_squared_radius

Same function as above.

### decode_opns_hyper_sphere_squared_radius

Same function as above.

### decode_opns_hyper_sphere_weight_and_center

Same function as above.

### decode_direction_weight

The weight of a direction: the magnitude of its attitude.

### decode_round_weight

The weight of a round: the magnitude of its attitude.

### decode_tangent_weight

The weight of a tangent: the magnitude of its attitude.

### decode_opns_flat_weight

The weight of a flat in the OPNS encoding.

### decode_ipns_flat_weight

The weight of a flat in the IPNS encoding.

### decode_ipns_hyper_plane_weight

The weight of a hyperplane in the IPNS encoding: the length of its normal.

### decode_opns_hyper_plane_weight

The weight of a hyperplane in the OPNS encoding.

### decode_ipns_hyper_sphere_weight

The weight of a sphere in the IPNS encoding: the size of its e_o coefficient.

### decode_opns_hyper_sphere_weight

The weight of a sphere in the OPNS encoding.

### decode_flat_weight

The weight of a flat in either encoding.

### decode_blade_weight

The weight of a blade of any kind in either encoding.

### decode_ipns_direction_weight

The weight of a direction in the IPNS encoding.

### decode_opns_direction_weight

Same function as above.

### decode_ipns_tangent_weight

The weight of a tangent in the IPNS encoding.

### decode_opns_tangent_weight

Same function as above.

### decode_ipns_round_weight

The weight of a round in the IPNS encoding.

### decode_opns_round_weight

Same function as above.

### decode_ipns_blade_weight

The weight of a blade of any kind in the IPNS encoding.

### decode_opns_blade_weight

Same function as above.

### decode_ipns_blade_center

The centre of a blade of any kind in the IPNS encoding, zero for a direction. The probe point is used for flats.

### decode_opns_blade_center

Same function as above.

### decode_ipns_blade_squared_radius

The squared radius of a blade of any kind in the IPNS encoding, zero if it is not a round.

### decode_opns_blade_squared_radius

Same function as above.

### decode_vga_direction

    decode_vga_direction(cga, blade)

The components of a Euclidean blade that is embedded in the conformal space, read as a direction.

### decode_ipns_hyper_sphere

    decode_ipns_hyper_sphere(cga, blade)
    decode_opns_hyper_sphere(cga, blade)

The `CGaBladeComponents` of a sphere. A sphere of radius zero, that is, a point, is a tangent.

### decode_opns_hyper_sphere

Same function as above.

### decode_opns_hyper_plane

The `CGaBladeComponents` of a hyperplane in the OPNS encoding. The centre is the point nearest to the probe point.

### decode_ipns_direction

The `CGaBladeComponents` of a direction in the IPNS encoding.

### decode_opns_direction

Same function as above.

### decode_ipns_flat

The `CGaBladeComponents` of a flat in the IPNS encoding. The centre is the point nearest to the probe point (default: the origin).

### decode_opns_flat

Same function as above.

### decode_ipns_tangent

The `CGaBladeComponents` of a tangent in the IPNS encoding.

### decode_opns_tangent

Same function as above.

### decode_ipns_round

The `CGaBladeComponents` of a round in the IPNS encoding.

### decode_opns_round

Same function as above.

### decode_ipns_blade

The `CGaBladeComponents` of a blade of any kind in the IPNS encoding. The probe point is used for flats.

### decode_opns_blade

Same function as above.

### is_same_ipns_blade

True if two blades of any kind in the IPNS encoding have the same components, see `is_same_as`.

### is_same_ipns_direction

Same function as above.

### is_same_ipns_flat

Same function as above.

### is_same_ipns_round

Same function as above.

### is_same_ipns_tangent

Same function as above.

### is_same_opns_blade

Same function as above.

### is_same_opns_direction

Same function as above.

### is_same_opns_flat

Same function as above.

### is_same_opns_round

Same function as above.

### is_same_opns_tangent

Same function as above.

### ipns_flat_distance_to_point

    opns_flat_distance_to_point(cga, blade, p)
    ipns_flat_distance_to_point(cga, blade, p)

The Euclidean distance of a point from a flat.

### opns_flat_distance_to_point

Same function as above.

### ipns_tangent_distance_to_point

    opns_tangent_distance_to_point(cga, blade, p)
    ipns_tangent_distance_to_point(cga, blade, p)

The Euclidean distance of a point from the point of a tangent.

### opns_tangent_distance_to_point

Same function as above.

### ipns_round_distance_to_point

    opns_round_distance_to_point(cga, blade, p)
    ipns_round_distance_to_point(cga, blade, p)

The Euclidean distance of a point from a round. An imaginary round counts as its centre.

### opns_round_distance_to_point

Same function as above.

### opns_flat_contains_point

True if a point is on a flat in the OPNS encoding, up to the geometric tolerance.

### opns_round_contains_point

True if a point is on a round in the OPNS encoding, up to the geometric tolerance.

### ipns_flat_contains_point

True if a point is on a flat in the IPNS encoding: its vector is orthogonal to the blade.

### ipns_round_contains_point

True if a point is on a round in the IPNS encoding: its vector is orthogonal to the blade.

### decode_ipns_flat_simplex_points

Points that span a flat in the IPNS encoding, see `get_supporting_simplex_points`.

### decode_opns_flat_simplex_points

Same function as above.

### decode_ipns_round_simplex_points

Points on a round in the IPNS encoding that determine it, see `get_supporting_simplex_points`.

### decode_opns_round_simplex_points

Same function as above.

### ipns_direction_to_flat

The flat through a point with the attitude of a direction, in the IPNS encoding.

### opns_direction_to_flat

Same function as above.

### ipns_direction_to_tangent

The tangent at a point with the attitude of a direction, in the IPNS encoding.

### opns_direction_to_tangent

Same function as above.

### ipns_direction_to_round

The round around a point with the attitude of a direction, in the IPNS encoding.

### opns_direction_to_round

Same function as above.

### ipns_flat_to_tangent

The tangent with the attitude of a flat at its point nearest to the probe point, in the IPNS encoding.

### opns_flat_to_tangent

Same function as above.

### ipns_flat_to_round

The round with the attitude of a flat around its point nearest to the probe point, in the IPNS encoding.

### opns_flat_to_round

Same function as above.

### ipns_tangent_to_flat

The flat that contains a tangent, in the IPNS encoding.

### opns_tangent_to_flat

Same function as above.

### ipns_tangent_to_round

The round with the point and attitude of a tangent, in the IPNS encoding.

### opns_tangent_to_round

Same function as above.

### ipns_round_to_flat

The flat that contains a round (its carrier), in the IPNS encoding.

### opns_round_to_flat

Same function as above.

### ipns_round_to_tangent

The tangent with the centre and attitude of a round, in the IPNS encoding.

### opns_round_to_tangent

Same function as above.

### ipns_flat_to_direction

The direction with the attitude of a flat, in the IPNS encoding.

### ipns_round_to_direction

Same function as above.

### ipns_tangent_to_direction

Same function as above.

### opns_flat_to_direction

Same function as above.

### opns_round_to_direction

Same function as above.

### opns_tangent_to_direction

Same function as above.

### normalize_ipns_blade

The blade of any kind in the IPNS encoding divided by its weight.

### normalize_ipns_direction

Same function as above.

### normalize_ipns_flat

Same function as above.

### normalize_ipns_round

Same function as above.

### normalize_ipns_tangent

Same function as above.

### normalize_opns_blade

Same function as above.

### normalize_opns_direction

Same function as above.

### normalize_opns_flat

Same function as above.

### normalize_opns_round

Same function as above.

### normalize_opns_tangent

Same function as above.

### normalize_blade

The blade of any kind in either encoding divided by its weight.

### normalize_direction

Same function as above.

### normalize_flat

Same function as above.

### normalize_round

Same function as above.

### normalize_tangent

Same function as above.

## src/geometry/models.jl

What the projective and the conformal models have in common.

### GeometricModel

    GeometricModel

Supertype of the models of ℝⁿ in a larger quadratic space: `PGaGeometricSpace`, `CanonicalCGaGeometricSpace` and
`WittCGaGeometricSpace`.

### euclidean_space_base

The Euclidean space ℝⁿ that the model describes. The attitudes and normals of blades are blades of this space.

### euclidean_subspace

    euclidean_subspace(model, blade; set_unit_weight = false)

The blade of ℝⁿ as a blade of the space of the model.

## src/geometry/motion_models.jl

Versors as Euclidean motions, and their velocity fields.

### decode_motion

    decode_motion(model, versor)

The `EuclideanMotion` `x -> s R x + t` of a versor. A versor of a conformal space must keep `e_∞` up to a factor. The matrix R has the
determinant −1 for an odd versor.

### motion_versor

    motion_versor(model, motion)

The versor of a `EuclideanMotion`, the inverse of `decode_motion`. PGA has no scaling, so it needs the scaling factor 1.

### with_velocity_field

    with_velocity_field(model, versor, field)

The `SimilitudeTangent` of a versor whose map moves the points with a `VelocityField`.

### velocity_field

    velocity_field(model, versor)

The `VelocityField` of a versor with rates.

### get_velocity

    get_velocity(model, versor, direction = 1; in_body = false)

The `RigidVelocity` of a moving body along a direction, from its versor with rates. The result is in the fixed frame, or in the frame of
the body.

### is_ideal

    is_ideal(pga, blade)

Whether the element lies at infinity: `e₀ ∧ X = 0`, so the blade has no finite point.

### decode_center

    decode_center(pga, flat, probe = origin)

The point of a flat nearest to a probe point.

### decode_attitude

The weighted Euclidean attitude of a flat, the inverse of `flat`.

### decode_flat

Attitude and centre of a finite flat, as a named tuple. The centre is the point nearest to a probe point or to the origin.

### decode_point

The position of a finite point.

### decode_direction

The weighted direction of an ideal point, the inverse of `direction`.

### decode_hyper_plane

Unit normal, distance and weight of a finite hyperplane, for `weight · (n + δ e₀)`, as a named tuple.

### decode_line_3d

Direction, moment and weight of a finite line of the three-dimensional space, as a named tuple. The moment is `c × d` for a point c of the line.

## src/geometry/motions.jl

Velocities of moving points, and Euclidean motions with their rates.

### EuclideanMotion

    EuclideanMotion(rotation, translation, scaling_factor = 1)

The map `x -> s R x + t`. See `decode_motion`.

### VelocityField

    VelocityField(linear, angular, scale, special)
    VelocityField(n, p; linear, angular, scale, special)

The velocity fields `v(y) = a + Ω y + λ y + ½|y|² b − (b·y) y` of p directions in n dimensions. `linear` and `special` are n×p matrices with a
column for each direction, `angular` is a list of matrices and `scale` a vector. The second form fills the parts that are not given with zeros.

### RigidVelocity

    RigidVelocity(linear, angular, scale = 0)

The velocity of a moving body: the velocity field `v(x) = a + Ω x + λ x`. `linear` is the velocity of the point at the origin, `angular` the
skew-symmetric matrix Ω and `scale` the relative rate λ of the lengths. In three dimensions the field with λ = 0 is a screw. See
`velocity_at`, `angular_speed`, `angular_velocity`, `pitch`, `axis_point` and `in_body`.

### velocity_at

The velocity of the point of a body that is at the position x now.

### angular_speed

`√(½ Σ Ωᵢⱼ²)`, the usual angular speed in two and three dimensions.

### angular_velocity

The vector ω with `Ω x = ω × x`, in three dimensions.

### pitch

The advance along the screw axis for each radian. It is infinite for a translation.

### axis_point

The point of the screw axis nearest to the origin.

### in_body

    in_body(velocity, motion)

The same velocity in the coordinates of the body, whose position is a `EuclideanMotion`.

## src/geometry/pga.jl

Projective geometric algebra: the C# class PGaGeometricSpace.

### PGaGeometricSpace

    PGaGeometricSpace(n)
    PGaGeometricSpace(galilean_space, euclidean_space)

The space ℝⁿ in projective geometric algebra: a Galilean space of dimension n + 1 whose last basis vector `e₀` is null.

A hyperplane is the vector `n + δ e₀`, and other flats are the outer product of hyperplanes, so a point has grade n (the *dual* or
IPNS form). Rigid motions are products of reflections in hyperplanes.

# Example

```julia
pga = PGaGeometricSpace(3)
m = screw_motion_3d(pga, [1, 0, 0], [0, 0, 1], π / 2, 2.0)
is_same_unoriented_subspace(m(point(pga, [2, 0, 0])), point(pga, [1, 1, 2]))   # true
```

### galilean_space_base

The Galilean space of dimension n + 1 that holds the blades.

### e0

The null vector e₀, which is the hyperplane at infinity.

### hyper_plane

    hyper_plane(pga, normal, δ, weight = 1)

The vector `n + δ e₀`: the hyperplane `{x : n·x + δ = 0}`.

### flat

    flat(pga, center, attitude, weight = 1)

The flat through a point whose directions are a Euclidean blade.

### flat_from_points

The flat through a list of points.

### line

    line(pga, point, direction, weight = 1)

The line through a point.

### line_from_plucker

    line_from_plucker(pga, direction, moment, weight = 1)

The line of ℝ³ with the Plücker coordinates `d` and `m = p × d`.

### direction

    direction(pga, d, weight = 1)

The point at infinity in the direction d.

### ideal_line

The line at infinity of the planes with this normal, `n ∧ e₀`.

### dual_point

The Hodge dual of `point`, a vector.

### dual_hyper_plane

The Hodge dual of `hyper_plane`.

### dual_line

The Hodge dual of `line`.

### dual_direction

The vector of ℝⁿ as a vector of the Galilean space, the dual form of `direction`.

### dual_flat

The Hodge dual of `flat`.

### reflection

    reflection(pga, flat)

The reflection in a finite flat of the model: in a plane, about a line, or in a point.

### motor_from_bivector

    motor_from_bivector(pga, blade)

The motor `exp(B)` of a blade of grade 2: a rotation about a flat or a translation. A reducible bivector (a screw motion) is a
`Bivector`, for which `exp` is enough.

### bivector_from_motor

    bivector_from_motor(pga, motor)

The blade B of grade 2 with `exp(B) = motor`. The logarithm of a screw motion is not a blade and gives an error; use `log(motor)`.

### motor_interpolate

    motor_interpolate(pga, a, b, t)

The motion on the way from a to b with constant velocity: `exp(t log(b a⁻¹)) a`, with t limited to [0, 1].

### motor_look_at_3d

    motor_look_at_3d(pga, position, target, up)

The motion from camera coordinates to world coordinates of a camera that looks along its local −z axis, with x to the right and y up.

## src/geometry/projective_maps.jl

Affine maps, homographies and pinhole cameras of PGA: the C# class PGaProjectiveMap.

### PGaProjectiveMap

    PGaProjectiveMap(input_space, output_space, A)

A map of points between two Euclidean spaces that takes flats to flats, such as an affine map or a camera. The spaces are two
`PGaGeometricSpace`.

The matrix A maps the homogeneous coordinates (x, 1) of a point. A rigid motion is also a motor, which is the better choice for it. Affine maps,
homographies and cameras are not versors, so they are outermorphisms here. `affine_map`, `homography`,
`pinhole_camera` and `motor_map` create them. `f(x)` maps a point, `g ∘ f` is the map "first f, then g", and `inv(f)` the inverse.

PGA has two forms of a flat. In the main form the vectors are planes, and `map_flat` maps the blades of `point`, `line`, `hyper_plane` and
`flat`. In the dual form the vectors are points, and `map_dual_flat` maps the blades of `dual_point`, `dual_line`, `dual_hyper_plane` and
`dual_flat`. Both keep the join of flats. The weight of an image point is multiplied by its homogeneous coordinate, which is the depth for a camera.

### is_affine

True if finite points have finite images.

### affine_map

    affine_map(pga, L = nothing, t = nothing; output_space = nothing)

The map `x ↦ L x + t`, as a `PGaProjectiveMap`. L need not be invertible or square.

### motor_map

    motor_map(pga, motor)

The map of a versor. With it, a motor can be combined with a camera or an affine map.

### homography

    homography(pga, H; output_space = pga)

The map `(x, 1) ↦ H (x, 1)` of homogeneous coordinates, for an invertible matrix H.

### pinhole_camera

    pinhole_camera(pga, K, R = nothing, t = nothing; image_space = nothing)

The camera `(u, 1) ∝ K (R x + t)`, which maps to a space with one dimension less.

R and t take the coordinates of the world to those of the camera, which looks along its last axis. K is the calibration matrix.

### map_points

    map_points(f, x)

The image of a point, or of the points in the columns of a matrix.

### depths

    depths(f, x)

The last homogeneous coordinate of the image of a point, or of the points in the columns of a matrix. A camera sees a point if its depth is positive.

### map_flat

    map_flat(f, flat)

The image of a point, line or other flat in the main form, where vectors are planes.

### map_dual_flat

    map_dual_flat(f, dual_flat)

The image of a flat in the dual form, where vectors are points.

### pull_back_flat

    pull_back_flat(f, flat)

All points whose image lies in a flat, in the main form: the line of sight of an image point, or the plane of an image line.

### pull_back_dual_flat

    pull_back_dual_flat(f, dual_flat)

All points whose image lies in a flat, in the dual form.

### linear_part

    linear_part(f)

The matrix L of an affine map `x ↦ L x + t`, as an `Outermorphism` between the Euclidean spaces.

Its stretches, polar decomposition and pseudoinverse exist, but not those of the whole map, because the metric of PGA is degenerate.

### camera_parameters

    camera_parameters(camera) -> (calibration, rotation, translation)

The calibration K, the rotation R and the translation t of a camera `(u, 1) ∝ K (R x + t)`, for example of a fitted one.

K is upper triangular, with a positive diagonal and the last number 1. The determinant of R is 1 for a camera of the three-dimensional space.

### try_to_motor

    try_to_motor(f)

The versor with the same effect on points, or `nothing` if the map is not a rigid motion or reflection.

## Other names

- `DIRECTION` = `DIRECTION`
- `FLAT` = `FLAT`
- `ROUND` = `ROUND`
- `TANGENT` = `TANGENT`
- `UNDEFINED` = `UNDEFINED`
