# NuGA.LinAlg: quaternions, dual quaternions, linear maps

Written by `docs/make_reference.jl` from the docstrings.

- [`src/linalg/dual_quaternions.jl`](#srclinalgdual_quaternionsjl)
- [`src/linalg/maps.jl`](#srclinalgmapsjl)
- [`src/linalg/quaternions.jl`](#srclinalgquaternionsjl)

## src/linalg/dual_quaternions.jl

Dual quaternions for rigid motions, points, lines and planes of 3D space.

### DualNumber

A dual number `real + ε dual`.

### ScrewParameters

The rotation by `angle` about the line through `point` with the direction `axis`, with the translation `pitch · angle` along it. A pure
translation has the angle 0, an infinite pitch and its length in `distance`.

### DualQuaternion

    DualQuaternion(real, dual = zero)

`real + ε dual` with two quaternions.

| Object | Real part | Dual part |
|:-------|:----------|:----------|
| motion | unit quaternion | `½ t · real` |
| point | weight w | w · position (imaginary) |
| line | direction v | moment `m = p × v` (Plücker coordinates) |
| plane `n·x + d = 0` | normal n | d (real) |

In motions, the real part has the usual sign `(cos θ/2, +sin θ/2 · n)`, the conjugate of the convention of `Quaternion`, so
`a * b` applies b first. A motion M is applied with `transform_points`, `transform_vectors`, `transform_point`,
`transform_line` and `transform_plane`.

Factories: `motion`, `translation`, `screw`, `dual_point`, `dual_line`, `line_through`,
`dual_plane` and `from_matrix`. `one(DualQuaternion)` is the motion that moves nothing.

### dual_point

    dual_point(x, w = 1)

The point `x / w`: like in homogeneous coordinates, the position is not multiplied by the weight.

### dual_line

    dual_line(v, m)

The line with the Plücker coordinates v (direction) and m (moment), which must be orthogonal.

### line_through

The line from the position p to the position q.

### dual_plane

    dual_plane(n, d)

The plane `{x : n·x + d = 0}`.

### translation

The motion `x -> x + t`.

### motion

    motion(t, q)

The motion `x -> q(x) + t` with a `Quaternion` q.

### from_matrix

    from_matrix(DualQuaternion, M)

The motion of a 4 × 4 rigid transformation that acts on column vectors.

    from_matrix(Quaternion, M)

The quaternion with w ≥ 0 of a 3 × 3 rotation matrix.

### screw

    screw(axis, θ, pitch = 0, point = (0, 0, 0))

The rotation about a line with the translation `pitch · θ` along it.

### swapped

The two parts of a dual quaternion exchanged (the "dual" of the C# library).

### dual_conjugate

The dual part negated.

### combined_conjugate

Both conjugations together: `conj` and `dual_conjugate`.

### scalar_product

    scalar_product(a::DualQuaternion, b::DualQuaternion)

The scalar product as a `DualNumber`.

### screw_product

The dual cross product of two lines: the vector part of the product.

### normalized_flat

A line with a unit direction, or a plane with a unit normal.

### is_motion

    is_motion(q, tolerance = 1e-12)

True for a unit real part and a dual part orthogonal to it.

### rotation_part

The rotation of a motion, in the convention of `Quaternion`.

### translation_vector

The translation t of the motion `x -> R x + t`.

### to_matrix

    to_matrix(q::DualQuaternion)

The 4 × 4 matrix of a motion, which acts on column vectors.

    to_matrix(f)

The matrix of a map.

    to_matrix(q)

The 3 × 3 rotation matrix. The quaternion need not be normalized.

### transform_points

    transform_points(motion, x)

Moves a position or the columns of a matrix.

### transform_vectors

    transform_vectors(motion, v)

Rotates a free vector or the columns of a matrix.

### transform_line

Moves a line.

### transform_plane

Moves a plane.

### transform_point

Moves a point given as a dual quaternion.

### screw_parameters

The `ScrewParameters` of a motion, with an angle in [0, π] and the point of the axis nearest to the origin.

### blend

    blend(motions, weights)

The normalized weighted sum of motions. The signs are chosen so that all real parts agree.

### lerp

    lerp(a::DualQuaternion, b::DualQuaternion, t)

Normalized linear interpolation (dual linear blending of two motions).

    lerp(a, b, t)

Normalized linear interpolation along the shorter arc.

### sclerp

    sclerp(a, b, t)

Screw interpolation: constant-speed motion along the screw from a to b.

### reflect_point

Reflects a point in a plane.

### reflect_plane

Reflects the plane q in a plane.

### reflect_line

Reflects a line in a plane.

### join_points

The line through two weighted points.

### join_line_point

The plane that contains a line and a point.

### meet_planes

The line in which two planes meet.

### meet_line_plane

The point in which a line meets a plane.

### perpendicular_line

The line through a point orthogonal to a plane.

### perpendicular_plane

The plane through a point orthogonal to a line.

### closest_point_to_origin

The point of a line or a plane nearest to the origin.

### distance_point_point

The distance of two points.

### distance_point_line

The distance of a point from a line.

### distance_point_plane

The distance of a point from a plane.

### distance_line_line

The distance of two lines, also of parallel ones.

## src/linalg/maps.jl

Rotations, reflections and directional scalings of ℝⁿ stored by their planes and directions.

### DirectedMap

    DirectedMap

Base type of `PlanarRotation`, `DirectionalScaling` and `DirectedMapSequence`. A map f is applied with `f(x)` to a
vector or to the columns of a matrix. Applying it costs O(n) for each vector instead of the O(n²) of a matrix.
`to_matrix`, `inv`, `then` and `swaps_handedness` work for every map.

### angle_between

The angle in [0, π] of two vectors, accurate also near 0 and π.

### half_angle

    half_angle(cos θ, sin θ) -> (cos θ/2, sin θ/2)

For θ in [0, 2π), without cancellation.

### then

    then(f, others...)

The map f followed by the others in order.

    then(q, others...)

The rotation q followed by the others in order.

### PlanarRotation

    PlanarRotation(u, v, angle)

The rotation in the plane of the orthonormal vectors u and v that turns u towards v. The vectors are not checked; see
`from_spanning_vectors` and `from_axes` for other data.

### from_spanning_vectors

    from_spanning_vectors(PlanarRotation, a, b, angle = nothing)

The rotation in the plane of a and b, from a towards b, by default by the angle between them, so that a turns into b. Opposite vectors
turn by π in an arbitrary plane through a, and parallel vectors give the identity.

### from_axes

    from_axes(PlanarRotation, n, i, j, angle)

The rotation in the coordinate plane `(eᵢ, eⱼ)` of ℝⁿ (a Givens rotation).

### swaps_handedness

True if the determinant of a map is negative.

### with_angle

The rotation in the same plane by another angle.

### project

    project(rotation, x)

The orthogonal projection of a vector or of columns on the plane of rotation.

### reflections

    reflections(rotation)

The two hyperplane reflections whose product is the rotation.

### interpolate_to

    interpolate_to(rotation, target, t)

Turns the plane and the angle of a rotation into those of `target` for t from 0 to 1.

### DirectionalScaling

    DirectionalScaling(direction, factor)

Multiplies the component along a direction by a factor and keeps the orthogonal complement. The factor −1 is a reflection; see
`HyperplaneReflection`.

### HyperplaneReflection

    HyperplaneReflection(normal)

The reflection in the hyperplane orthogonal to a vector: a `DirectionalScaling` by −1.

### is_reflection

True for a `DirectionalScaling` by −1.

### DirectedMapSequence

    DirectedMapSequence(n, maps)

Maps of ℝⁿ applied one after the other, in the order of the list. (NuGApy calls it `MapSequence`, the name of the sequences of maps on
multivectors.) `rotations_of`, `orthogonal_factors`, `reflections_of` and `scalings_of` factor a matrix.

### rotations_of

    rotations_of(M, tolerance = 1e-10)

A rotation matrix as rotations in mutually orthogonal planes.

### orthogonal_factors

    orthogonal_factors(M, tolerance = 1e-10)

An orthogonal matrix as rotations in orthogonal planes and at most one reflection.

### reflections_of

    reflections_of(M, tolerance = 1e-10)

An orthogonal matrix as the smallest number of hyperplane reflections (theorem of Cartan and Dieudonné).

### scalings_of

    scalings_of(M)

Any square matrix as directional scalings. A symmetric matrix gives its eigenvalues and eigenvectors. Any other matrix is `R P` with P
symmetric and R orthogonal; the scalings of P are followed by the reflections of R.

### to_reflections

Every rotation of a sequence replaced by its two reflections.

### reduced

An equal sequence with the fewest planes: at most n/2 rotations and one reflection. For orthogonal maps only.

### interpolate_orthonormal_frames

    interpolate_orthonormal_frames(A, B, t)

Turns an orthonormal frame (n × k, vectors as columns) into another one along the rotation planes between them. For k = n the frames must
have the same handedness. t = 0 gives A and t = 1 gives B.

## src/linalg/quaternions.jl

Quaternions as rotors of 3D space.

### Quaternion

    Quaternion(w, x = 0, y = 0, z = 0)

`w + x i + y j + z k`. The rotation by θ about the unit axis n (right-hand rule) is `(cos θ/2, −sin θ/2 · n)`: the imaginary part is the
bivector part of a rotor of geometric algebra. This is the convention of the C# library, so stored components can be exchanged.

With this convention the product `a * b` rotates by a first and then by b, which is what `then``(a, b)` says in words. (The real
parts of a `DualQuaternion` compose the other way round.) `q(v)` rotates a vector or the columns of a matrix.

Factories: `from_axis_angle`, `from_rotation_vector`, `from_matrix`, `from_yaw_pitch_roll` and
`from_two_vectors`. `one(Quaternion)` and `zero(Quaternion)` are the constants 1 and 0.

    Quaternion(w, v)

The quaternion with the real part w and the imaginary part v (three coordinates).

### from_axis_angle

    from_axis_angle(Quaternion, axis, θ)

The right-handed rotation by θ radians about an axis.

### from_rotation_vector

    from_rotation_vector(Quaternion, v)

The rotation about v by its length in radians.

### from_yaw_pitch_roll

    from_yaw_pitch_roll(Quaternion, yaw, pitch, roll)

Roll about z first, then pitch about x, then yaw about y.

### from_two_vectors

    from_two_vectors(Quaternion, source, target)

The shortest rotation from the direction of `source` to that of `target`. (NuGApy calls this `Quaternion.between`.) Opposite vectors are
rotated by a half-turn about an axis orthogonal to `source`.

### vector_part

The imaginary part (x, y, z) of a quaternion as a vector.

### is_same_rotation

    is_same_rotation(a, b, tolerance = 1e-12)

True if two quaternions are the same rotation; q and −q are.

### rotate

    rotate(q, v)

The rotation of a vector or of the columns of a matrix, the same as `q(v)`.

### angle_and_axis

    angle_and_axis(q) -> (θ, n)

The angle in [0, 2π] and the unit axis. The identity gives the angle 0 and the axis (1, 1, 1)/√3.

### to_rotation_vector

The axis times the angle in radians, for the equivalent rotation by at most π.

### slerp

    slerp(a::Quaternion, b::Quaternion, t)

Interpolation of two unit quaternions at constant speed along the shorter arc.

### to_multivector

    to_multivector(q, ga = euclidean(GeometricAlgebra, 3))

The rotor `w + z e₁₂ + x e₂₃ + y e₃₁` of a Euclidean algebra. For a unit quaternion, `R v ~R` with this rotor is `q(v)`.
