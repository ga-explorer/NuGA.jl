# Tutorial 3: bivectors generate isometries, similitudes apply them

using NuGA, LinearAlgebra, Printf, Random

# ------------------------------------------------------------------------------------- a double rotation in 4D
# A bivector is a skew-symmetric matrix C. In 4D it is a sum of two rotations in orthogonal planes.
e4 = EuclideanQuadraticSpace(4)
b = bivector_from_outer_product(e4, [1, 0, 0, 0], [0, 1, 0, 0]) + 2 * bivector_from_outer_product(e4, [0, 0, 1, 0], [0, 0, 0, 1])
is_simple_blade(b)                                   # → false
sort([round(abs(weight(p)); digits = 6) for p in decompose_to_blades(b)])          # → [1, 2]
f = exp(b)                                           # a similitude: a list of reflections
reflection_count(f)                                  # → 4

# Several ways to the same exponential:
v = [1.0, 2, 3, 4]
reference = exp(generator_matrix(b)) * v
f(v) ≈ reference                                     # → true
exp_as_matrix(b) * v ≈ reference                     # → true
apply_exponential(b, 1.0, v) ≈ reference             # → true
apply_exponential_closed_form(b, 1.0, v) ≈ reference # → true
apply_exponential_via_krylov(b, v, 1.0, 4) ≈ reference                   # → true

# ------------------------------------------------------------------------------------------------ rotations in 3D
e3 = EuclideanQuadraticSpace(3)
xy, yz = basis_subspace(e3, 1, 2), basis_subspace(e3, 2, 3)
r = rotation(e3, yz, 0.3) * rotation(e3, xy, 0.5)    # the right one acts first
get_primary_rotation_angle(r) ≈ acos((tr(Matrix(r)) - 1) / 2)            # → true

# log and exp are inverse to each other. Fractions of the logarithm give a smooth motion.
ℓ = log(r)
exp(ℓ) ≈ r                                           # → true
println("Interpolated rotation of e₁:")
for t in 0:0.25:1
    println("  t = ", rpad(t, 5), round.(exp(t * ℓ)([1, 0, 0]); digits = 4))
end

# The commutator measures how much two rotations fail to commute, and the Baker–Campbell–Hausdorff formula corrects for it.
x, y = 0.05 * bivector_from_subspace(e3, xy), 0.05 * bivector_from_subspace(e3, yz)
plain_error = norm(exp_as_matrix(x) * exp_as_matrix(y) - exp_as_matrix(x + y))
bch_error = norm(exp_as_matrix(x) * exp_as_matrix(y) - exp_as_matrix(bch_combinator(x, y)))
@printf("Error of exp(x) exp(y) = exp(x + y): %.1e, with the BCH formula: %.1e\n", plain_error, bch_error)
bch_error < 1e-3 * plain_error                       # → true

# ------------------------------------------------------------------------------------- Lorentz boosts
# The same functions work in Minkowski space. The rapidities of boosts along one axis add up, their velocities do not.
st = minkowski(2)
boost(rapidity) = exp(rapidity * bivector_from_outer_product(st, [1, 0], [0, 1]))
velocity(f) = abs(Matrix(f)[1, 2] / Matrix(f)[2, 2])
β₁, β₂ = 0.6, 0.7
both = boost(atanh(β₁)) * boost(atanh(β₂))
velocity(both)                                       # → 0.915493
velocity(both) ≈ (β₁ + β₂) / (1 + β₁ * β₂)           # → true
is_isometry(st, Matrix(both))                        # → true

# ------------------------------------------------------------------------------------------- similitudes as versors
# An odd number of reflections reverses the orientation, and only maps in the identity component have a logarithm.
mirror = similitude(e3, [1, 1, 0])                   # the reflection with the normal (1, 1, 0)
is_proper_rotation(mirror), has_bivector_logarithm(mirror)               # → (false, false)
mirror([1, 1, 0])                                    # → [-1, -1, 0]

# A long product has many factors. The factorisation of its matrix gives the shortest list for the same map.
rng = MersenneTwister(5)
long = foldl(∘, (random_similitude(e3, rng, 2) for _ in 1:10))
reflection_count(long)                               # → 20
short = similitude_from_isometry_matrix(e3, Matrix(long))
reflection_count(short)                              # → 2
short ≈ long                                         # → true

# Similitudes map every kind of object, and keep relations between them.
s = similitude(e3, [1 0; 1 0; 0 1], 2.0)
s(xy ∧ [0, 0, 1]) ≈ s(xy) ∧ s([0.0, 0, 1])           # → true
s(r) ≈ s * r * inv(s)                                # → true
