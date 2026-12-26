# Derivatives of functions of multivectors, blades and versors, moving bodies, fits and curved surfaces.
#
# A comment `# → value` states the result of a line. The tests check it.
using NuGA, NuGA.Calculus, NuGA.Estimation, NuGA.Geometry, LinearAlgebra
import NuGA: Algebra

# ------------------------------------------------------------------------------------------- functions of multivectors
ga = euclidean(Algebra.GeometricAlgebra, 3)
x, a = Algebra.vector(ga, 1, 2, 2), Algebra.vector(ga, 0, 1, 0)
# There is no step size: the function gets a number system that carries derivatives, so the results are exact up to rounding.
string(differential(y -> y * y, x, a))               # → "4"
string(gradient(Algebra.enorm, x))                   # → "0.333333*e1 + 0.666667*e2 + 0.666667*e3"
string(vector_derivative(y -> y, x))                 # → "3"
laplacian(y -> Algebra.scalar_part(y * y), x)
# Derivatives of any order along a direction
string(higher_differential(y -> y * y * y, x, a, 3)) # → "6*e2"

# ------------------------------------------------------------------------------- functions of bivectors, blades and versors
e3 = EuclideanQuadraticSpace(3)
p = [1.0, 2, 3]
spin = bivector_from_outer_product(e3, [1, 0, 0], [0, 0, 1])
# the velocity of a point that a rotor moves
differential(b -> map_vector(exp(b), p), 0.5 * spin, spin)               # → [2.153322, 0, -2.315859]
# the rate of steepest ascent of a function of a plane is the rate of a blade
plane = subspace(e3, [1.0 0; 0 1; 0 0])
rate = gradient(u -> norm_squared(project_vector(u, p)), plane)
# the shortest path between two subspaces, and the point halfway
target = subspace(e3, [1.0 0; 0 1; 0 1])
path = geodesic_logarithm(plane, target)
halfway = geodesic_exponential(plane, 0.5 * path)
get_max_principal_angle(halfway, target)             # → 0.392699

# ------------------------------------------------------------------------------------------------------- moving bodies
pga = PGaGeometricSpace(3)
G = GeometryCalculus(pga, 1)                         # encoders and decoders for objects with rates in one direction
# A body on a screw with the axis z. It turns at 2 rad/s and is now at the angle 0.8.
motor = screw_motion_3d(G, [0, 0, 0], [0, 0, 1], scalar_from_rates(0.8, [2.0]), 0.3)
get_velocity(pga, motor).angular[2, 1]               # → 2.0

# ---------------------------------------------------------------------------------------------------------------- fits
points = [1.0 0 0 1; 0 2 0 1; 0 0 3 1]
moved = reduce(hcat, [decode_point(pga, map_subspace(value(motor), point(pga, q))) for q in eachcol(points)])
fit = fit_points(TransformationFit(pga, :rigid), points, moved)
fit_error(fit) < 1e-12                               # → true
decode_motion(pga, fit.transformation).translation   # → [0, 0, 0.3]
ring = [1 .+ 2cos.(1:7)'; 2sin.(1:7)']
circle = fit_round(ring, 2)
circle.center, circle.radius                         # → ([1, 0], 2.0)

# ----------------------------------------------------------------------------------------------------- curved surfaces
# A torus with the radii 3 and 1. The Gaussian curvature is half of the scalar curvature of a surface.
e = [Algebra.vector(ga, 1, 0, 0), Algebra.vector(ga, 0, 1, 0), Algebra.vector(ga, 0, 0, 1)]
torus = manifold_from_parametrization((u, v) -> (3 + cos(v)) * (cos(u) * e[1] + sin(u) * e[2]) + sin(v) * e[3], 2)
q = at(torus, 0.4, 0.9)
0.5 * scalar_curvature(q)                            # → 0.171639
