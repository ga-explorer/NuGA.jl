# Tutorial 5: circles, spheres and conformal maps (CGA)

using NuGA, NuGA.Geometry, LinearAlgebra

cga = CanonicalCGaGeometricSpace(3)

# -------------------------------------------------------------------------------------------- points and distances
p, q = point(cga, [1, 2, 3]), point(cga, [4, 6, 3])
is_null(p)                                           # → true
sqrt(-2 * (p ⋅ q))                                   # → 5.0

# ------------------------------------------------------------------------------------------------ rounds and flats
# The outer product of points is the smallest round through them; with infinity it is a flat.
A, B, C = [2, 0, 1], [0, 2, 1], [-2, 0, 1]
circle = point(cga, A) ∧ point(cga, B) ∧ point(cga, C)
found = decode_opns_blade(cga, circle)
kind(found) == ROUND                                 # → true
center(found), real_radius(found)                    # → ([0, 0, 1], 2.0)
its_plane = opns_round_to_flat(cga, circle)
opns_flat_contains_point(cga, its_plane, [7, 5, 1])  # → true

# Dual spheres are vectors. The outer product of two of them is their intersection.
s1, s2 = ipns_hyper_sphere(cga, [0, 0, 0], 4), ipns_hyper_sphere(cga, [2, 0, 0], 4)
common = decode_ipns_blade(cga, s1 ∧ s2)
center(common), squared_radius(common)               # → ([1, 0, 0], 3.0)

# Spheres that do not meet have an imaginary intersection, with a negative squared radius.
far = decode_ipns_blade(cga, s1 ∧ ipns_hyper_sphere(cga, [6, 0, 0], 4))
squared_radius(far)                                  # → -5.0
is_imaginary_round(far)                              # → true

# Two that touch have a tangent element.
touching = s1 ∧ ipns_hyper_sphere(cga, [4, 0, 0], 4)
get_ipns_blade_kind(cga, touching) == TANGENT        # → true

# ------------------------------------------------------------------------------------------------- conformal maps
# Every conformal map is a product of reflections and inversions, and acts on all blades alike.
move = translation(cga, [0, 0, 5]) * scaling(cga, 2)       # first the scaling
moved = decode_opns_blade(cga, move(circle))
center(moved), real_radius(moved)                    # → ([0, 0, 7], 4.0)

# An inversion turns a line that misses the centre into a circle through the centre.
inversion = spherical_inversion(cga, [0, 0, 0], 1)
straight = opns_flat_from_points(cga, [[1, -1, 0], [1, 0, 0], [1, 1, 0]])
bent = decode_opns_blade(cga, inversion(straight))
kind(bent) == ROUND                                  # → true
center(bent), real_radius(bent)                      # → ([0.5, 0, 0], 0.5)
opns_round_contains_point(cga, inversion(straight), [0, 0, 0])           # → true

# A loxodromic map spirals from one fixed point to another. Applied again and again it moves every point to the second one.
swirl = loxodromic_transformation(cga, [-1, 0, 0], [1, 0, 0], 0.5)
function orbit(x, steps)
    path = [Float64.(x)]
    for _ in 1:steps
        push!(path, decode_ipns_round_center(cga, swirl(point(cga, path[end]))))
    end
    return path
end
path = orbit([-0.9, 0.3, 0], 25)
println("Points of an orbit between two fixed points:")
foreach(x -> println("  ", round.(x; digits = 4)), path[1:5:end])
minimum(norm(path[end] - e) for e in ([1, 0, 0], [-1, 0, 0])) < 1e-4     # → true

# ------------------------------------------------------------------------------------------- the two layouts agree
wcga = WittCGaGeometricSpace(3)
wcircle = ∧((point(wcga, x) for x in (A, B, C))...)
decode_opns_round_center(wcga, wcircle)              # → [0, 0, 1]
to_vector(point(wcga, [1, 2, 3]))                    # → [1, -7, 1, 2, 3]
