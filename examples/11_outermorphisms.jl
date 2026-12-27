# Linear maps between spaces: images, decompositions, flows, cameras, and fits to measured points.
#
# A comment `# → value` states the result of a line. The tests check it.
using NuGA, NuGA.Outermorphisms, NuGA.Geometry, NuGA.Estimation, NuGA.Filtering, LinearAlgebra

# --------------------------------------------------------------------------------------------- a map between two spaces
# From a space with signature (3, 1) to a Euclidean space
space, e3 = from_signature(3, 1), EuclideanQuadraticSpace(3)
f = Outermorphism(space, e3, [1 0 0 1; 0 2 0 0; 0 0 1 1])
f([1, 2, 3, 4])                                      # → [5, 4, 7]
a, b = subspace(space, [1, 0, 0, 0]), subspace(space, [0, 1, 1, 0])
f(a ∧ b) ≈ f(a) ∧ f(b)                               # → true
rank(f)                                              # → 3
grade(kernel(f))                                     # → 1

# The adjoint moves the map to the other side of an inner product.
x, y = [1.0, 2, 3, 4], [1.0, -1, 2]
inner_product(e3, f(x), y)                           # → 15
inner_product(space, x, adjoint(f)(y))               # → 15

# ------------------------------------------------------------------------------------------ the parts of a deformation
g = Outermorphism(EuclideanQuadraticSpace(2), [1.2 0.5; 0.0 0.9])
singular_value_decomposition(g).singular_values      # → [1.370899, 0.787804]
det(g)                                               # → 1.08
parts = polar_decomposition(g)                       # first the stretch, then the isometry
Matrix(parts.isometry * parts.stretch) ≈ Matrix(g)   # → true
turn = to_similitude(parts.isometry)
rad2deg(get_primary_rotation_angle(turn))            # → 13.392498
is_rotation(parts.isometry)                          # → true
is_similitude(g)                                     # → false
:automorphism in classify(g)                          # → true

# The constant velocity that gives this deformation after the time 1
velocity = log(g)
exp(tr(velocity))                                    # → 1.08
half = exp(velocity, 0.5)
Matrix(half * half) ≈ Matrix(g)                      # → true

# The pseudoinverse uses the metric of the measurements. Here it holds the inverse variances of three sensors.
measured = SylvesterQuadraticSpace(Diagonal([100.0, 100.0, 1.0]))
h = Outermorphism(EuclideanQuadraticSpace(2), measured, [1 0; 1 1; 0 1])
pseudoinverse(h)([1.0, 3.0, 5.0])                    # → [0.970588, 2.058824]

# --------------------------------------------------------------------------------------------------------------- cameras
pga, image = PGaGeometricSpace(3), PGaGeometricSpace(2)
camera = pinhole_camera(pga, [800 0 320; 0 800 240; 0 0 1], nothing, [0.1, -0.2, 6])
camera([0.0, 0.0, 0.0])                              # → [333.333333, 213.333333]
center(camera)                                       # → [-0.1, 0.2, -6]

# The corners and the face centres of a cube, seen with whole pixels. One corner has a wrong match.
points = hcat([Float64[x, y, z] for x in (-1, 1) for y in (-1, 1) for z in (-1, 1)]..., Matrix(1.0I, 3, 3), -Matrix(1.0I, 3, 3))
seen = round.(map_points(camera, points))
seen[:, 4] += [40, -25]
fit = fit_projective_map(pga, image; points = points => seen, loss = StudentTLoss())
found = camera_parameters(fit.map)
found.calibration[1, 1], found.calibration[2, 2]     # the focal lengths are 801.1 and 800.4 pixels
norm(found.translation - [0.1, -0.2, 6]) < 0.02      # → true
fit.weights[4] < 0.001                               # → true
sqrt.(diag(point_covariance(fit, zeros(3)))) .< 0.15 # the uncertainty of the image of the origin, in pixels
