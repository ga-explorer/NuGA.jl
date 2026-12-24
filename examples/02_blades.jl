# Tutorial 2: blades, that is, weighted and oriented subspaces

using NuGA, LinearAlgebra, Random

e3 = EuclideanQuadraticSpace(3)

# ---------------------------------------------------------------------------------------------------- construction
# The columns span the subspace. The weight is the area of the parallelogram, and the frame is orthonormal.
a = subspace(e3, [1.0 1; 0 2; 0 0])
grade(a), weight(a)                                  # → (2, 2.0)
basis_matrix(a)' * basis_matrix(a)                   # → [1 0; 0 1]
println("a = ", to_ga_text(a))

# The order of the columns decides the orientation.
b = subspace(e3, [1.0 1; 2 0; 0 0])
is_same_span(a, b), is_same_oriented_span(a, b), is_negative_subspace(a, b)        # → (true, false, true)

# -------------------------------------------------------------------------------------------------------- products
x = vector(e3, 0, 0, 3)
v = a ∧ x                                            # a box with the volume 6
weight(v)                                            # → 6.0
to_vector(left_contraction(vector(e3, 1, 0, 0), a))  # → [0, 2, 0]
to_vector(hodge_dual(a))                             # → [0, 0, 2]
inv(a) ⋅ a                                           # → 1.0
~a ≈ -a                                              # → true

# Dependent factors: the outer product is zero, but `subspace` returns the span.
is_zero(a ∧ vector(e3, 1, 1, 0))                     # → true
grade(subspace(e3, [1.0 2 3; 1 2 3; 0 0 0]))         # → 1

# Blades of the same grade can be added if the sum is a blade. In three dimensions that is always so.
to_ga_text(basis_subspace(e3, 1, 2) + 2 * basis_subspace(e3, 2, 3))      # → "<1,2> + 2 <2,3>"
e4 = EuclideanQuadraticSpace(4)
sum_exists = try basis_subspace(e4, 1, 2) + basis_subspace(e4, 3, 4); true catch e; e isa GeometryError ? false : rethrow() end
sum_exists                                           # → false

# -------------------------------------------------------------------------------------------------- set operations
s, t = basis_subspace(e4, 1, 2, 3), basis_subspace(e4, 2, 3, 4)
is_same_span(intersect(s, t), basis_subspace(e4, 2, 3))                  # → true
grade(join(s, t))                                    # → 4
is_same_span(symdiff(s, t), basis_subspace(e4, 1, 4))                    # → true
basis_subspace(e4, 2, 3) ⊆ s                         # → true

# ----------------------------------------------------------------------------------- projections and reflections
p = [1.0, 2, 3]
project_vector(a, p), reject_vector(a, p)            # → ([1, 2, 0], [0, 0, 3])
reflect_vector(a, p)                                 # → [1, 2, -3]

# These use the metric of the space. In Minkowski space the projection on a space-like plane is orthogonal in the metric:
st = minkowski(4)
plane = subspace(st, [1.0 0; 0 1; 0 0; 0.5 0])
r = reject_vector(plane, [1.0, 1, 1, 1])
abs(inner_product(st, r, basis_vector(plane, 1))) < 1e-12                # → true

# -------------------------------------------------------------------------------- angles, interpolation and means
rng = MersenneTwister(3)
planes = [subspace(e4, [1.0 0; 0 1; 0 0; 0 0] + 0.1 * randn(rng, 4, 2)) for _ in 1:20]
mean = get_karcher_mean(planes)
println("Largest angle of the mean to the common plane: ",
        round(get_max_principal_angle(mean, basis_subspace(e4, 1, 2)); digits = 3))
# The mean minimises the sum of the squared distances, so any other candidate is worse.
get_frechet_variance(mean, planes) < get_frechet_variance(planes[1], planes)       # → true

half = slerp(planes[1], planes[2], 0.5)
get_geodesic_distance(planes[1], half) ≈ get_geodesic_distance(half, planes[2])    # → true

# --------------------------------------------------------------------------------------------------- fits to points
points = [[x, y, 0.5x - 0.2y] + 1e-3 * randn(rng, 3) for x in -1:0.5:1 for y in -1:0.5:1]
fit = subspace_from_points(e3, points, 2)
normal = to_vector(hodge_dual(fit))
normal / normal[3]                                   # the plane is z = 0.5 x − 0.2 y
println("Fitted normal: ", round.(normal / normal[3]; digits = 3), " instead of [-0.5, 0.2, 1]")
norm(normal / normal[3] - [-0.5, 0.2, 1]) < 2e-3     # → true

# Least squares with the solution in a subspace:
A, y = randn(rng, 6, 3), randn(rng, 6)
z = solve_constrained_least_squares(fit, A, y)
z ∈ fit                                              # → true
