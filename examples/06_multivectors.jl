# Tutorial 6: multivectors, rotors, quaternions and dual quaternions

using NuGA, LinearAlgebra
import NuGA.Algebra as A
import NuGA.LinAlg as L

ga = euclidean(A.GeometricAlgebra, 3)
e1, e2, e3 = A.vector(ga, 1, 0, 0), A.vector(ga, 0, 1, 0), A.vector(ga, 0, 0, 1)

# ------------------------------------------------------------------------------------------- the geometric product
e1 * e1 ≈ 1                                          # → true
e1 * e2 ≈ -(e2 * e1)                                 # → true
x = 3 + 2 * e1 - e1 * e2                             # not `2e1`, which Julia reads as the number 20
println("x = ", x, ",  reverse: ", ~x)
A.grade(x, 2) ≈ -(e1 ∧ e2)                           # → true
x[1], x[1, 2], x[]                                   # → (2, -1, 3)

# Vectors can be divided, also elements of mixed grades if they are not singular.
a, b = A.vector(ga, 1, 2, 0), A.vector(ga, 0, 1, 3)
(a * b) * inv(b) ≈ a                                 # → true
(1 + A.pseudoscalar(ga)) * inv(1 + A.pseudoscalar(ga)) ≈ 1               # → true

# ---------------------------------------------------------------------------------------------------------- rotors
R = A.from_angle(A.Rotor, π / 2, e2 ∧ e1)            # e₁ to e₂: the plane is given as "target ∧ source"
R(e1) ≈ e2                                           # → true
Matrix(R)                                            # → [0 -1 0; 1 0 0; 0 0 1]
S = A.from_two_vectors(A.Rotor, a, b)                # the shortest rotation between two directions
S(a) / A.enorm(a) ≈ b / A.enorm(b)                   # → true

# The rotor of a similitude of the core, and back:
s3 = EuclideanQuadraticSpace(3)
f = rotation(s3, basis_subspace(s3, 1, 2), π / 2)
versor = A.from_similitude(f, ga)
versor * e1 * inv(versor) ≈ e2                       # → true

# ------------------------------------------------------------------------------------------- Maxwell in one equation
# In the algebra of space-time, a boost mixes electric and magnetic fields: F = E + I B is a bivector.
sta = A.GeometricAlgebra(minkowski(4))
t, X, Y = A.blade_term(sta, 4), A.blade_term(sta, 1), A.blade_term(sta, 2)
field = Y * t                                        # a pure electric field along y
boost = exp(atanh(0.6) / 2 * (X * t))
seen = boost * field * ~boost                        # the field for a moving observer
round(A.sp(seen, seen)[] - A.sp(field, field)[]; digits = 12)            # → 0.0
abs(seen[1, 2]) / abs(seen[2, 4])                    # → 0.6

# ------------------------------------------------------------------------------------------------------ quaternions
q = L.from_axis_angle(L.Quaternion, [1, 1, 1], 2π / 3)
L.rotate(q, [1, 0, 0])                               # → [0, 1, 0]
halfway = L.slerp(one(L.Quaternion), q, 0.5)
θ, n = L.angle_and_axis(halfway)
θ                                                    # → 1.047198

# --------------------------------------------------------------------------- dual quaternions: a camera on a crane
# A rigid motion, its screw axis, and distances of lines
m = L.motion([1, 0, 2], L.from_axis_angle(L.Quaternion, [0, 0, 1], π / 2))
L.transform_points(m, [1, 0, 0])                     # → [1, 1, 2]
sc = L.screw_parameters(m)
sc.axis, sc.point                                    # → ([0, 0, 1], [0.5, 0.5, 0])
ℓ1 = L.line_through([0, 0, 0], [1, 0, 0])
ℓ2 = L.line_through([0, 0, 3], [0, 1, 3])
L.distance_line_line(ℓ1, ℓ2)                         # → 3.0
