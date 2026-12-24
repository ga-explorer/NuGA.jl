# Tutorial 4: rigid motions with projective geometric algebra (PGA)

using NuGA, NuGA.Geometry, LinearAlgebra
import NuGA.LinAlg

pga = PGaGeometricSpace(3)

# --------------------------------------------------------------------------------------- planes, lines and points
# Elements are given by the planes that contain them. The outer product intersects.
floor3 = hyper_plane(pga, [0, 0, 1], 0)              # z = 0
wall = hyper_plane(pga, [1, 0, 0], -2)               # x = 2
edge = floor3 ∧ wall                                 # the line in both planes
is_same_span(edge, line(pga, [2, 0, 0], [0, 1, 0]))  # → true
corner = edge ∧ hyper_plane(pga, [0, 1, 0], -1)      # with y = 1
is_same_span(corner, point(pga, [2, 1, 0]))          # → true

# A plane through three points:
P = [[1, 0, 0], [0, 1, 0], [0, 0, 1]]
sum_plane = flat_from_points(pga, P)
all(edge -> sum_plane ⊆ edge, (point(pga, p) for p in P))                # → true

# --------------------------------------------------------------------------------------------------------- motors
# Euclidean motions are products of reflections in planes. A rotation needs two planes that intersect in its axis, a translation
# two parallel ones.
turn = euclidean_rotation_around_axis_3d(pga, [1, 0, 0], [0, 0, 1], π / 2)     # about the vertical line through (1, 0, 0)
is_same_span(turn(point(pga, [2, 0, 0])), point(pga, [1, 1, 0]))         # → true
two_mirrors = reflection(pga, hyper_plane(pga, [1, 0, 0], -3)) * reflection(pga, hyper_plane(pga, [1, 0, 0], -1))
is_same_span(two_mirrors(point(pga, [0, 0, 0])), point(pga, [4, 0, 0]))  # → true

# ---------------------------------------------------------------------------------------- screws and interpolation
start = translation(pga, [0, 0, 0.5])
stop = screw_motion_3d(pga, [0, 0, 0], [0, 0, 1], π, 2.0)
"The coordinates of the image of a point"
function image(motor, p)
    a = Matrix(motor)
    # Planes map by the inverse transpose of the points, so read the point from the homogeneous matrix.
    h = inv(a)' * [p; 1]
    return h[1:3] / h[4]
end
image(stop, [1, 0, 0])                               # → [-1, 0, 2]
println("Path of the point (1, 0, 0) between two motions:")
for t in 0:0.25:1
    println("  t = ", rpad(t, 5), round.(image(motor_interpolate(pga, start, stop, t), [1, 0, 0]); digits = 4))
end

# The same motion as a dual quaternion:
dq = LinAlg.motion([0, 0, 2], LinAlg.from_axis_angle(LinAlg.Quaternion, [0, 0, 1], π))
Matrix(motor_from_dual_quaternion_3d(pga, dq)) ≈ Matrix(stop)            # → true

# ------------------------------------------------------------------------------ forward kinematics of a robot arm
# Two links of the lengths 1 and 0.7 in the plane. The second joint moves with the first one.
flat2 = PGaGeometricSpace(2)
function hand(α, β)
    shoulder = euclidean_rotation_around_point_2d(flat2, [0, 0], α)
    elbow = euclidean_rotation_around_point_2d(flat2, [1, 0], β)
    h = inv(Matrix(shoulder * elbow))' * [1.7, 0, 1]
    return h[1:2] / h[3]
end
hand(0.4, 0.9)                                       # → [1.108310, 1.063909]
hand(0.4, 0.9) ≈ [cos(0.4) + 0.7cos(1.3), sin(0.4) + 0.7sin(1.3)]        # → true
