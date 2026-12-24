# Tutorial 1: spaces and their metrics
#
# Run a script with `julia --project=. examples/01_spaces.jl`. A comment `# → value` states the result of a line, with rounded
# numbers; the tests of the package check these comments.

using NuGA, LinearAlgebra, Random

# A space is ℝⁿ with an inner product uᵀ M v. The signature (p, q, r) counts the positive, negative and zero directions.
for (name, s) in ("Euclidean" => euclidean(3), "Minkowski" => minkowski(4), "Galilean" => galilean(4),
                  "null pairs" => WittQuadraticSpace(3, 1), "general" => SylvesterQuadraticSpace([2.0 1 0; 1 -1 0; 0 0 3]))
    println(rpad(name, 12), "signature ", signature(s), "   degenerate: ", is_degenerate(s))
end

# ------------------------------------------------------------------------------------------------- the light cone
# In a Minkowski space the squared norm can have either sign. Vectors with the norm zero lie on the light cone.
st = minkowski(4)
norm_squared(st, [1, 0, 0, 0])                       # → 1.0
norm_squared(st, [0, 0, 0, 1])                       # → -1.0
is_null_vector(st, [0.6, 0.8, 0, 1])                 # → true

# Two null vectors can have a nonzero product. The Witt layout uses such a pair as basis vectors.
wit = WittQuadraticSpace(3, 1)
is_null_vector(wit, [1, 0, 0, 0]), is_null_vector(wit, [0, 1, 0, 0])     # → (true, true)
inner_product(wit, [1, 0, 0, 0], [0, 1, 0, 0])       # → 1.0

# ------------------------------------------------------------------------------------------- any symmetric metric
# Sylvester's law of inertia: M = Q diag(s η) Qᵀ with signs η that depend only on M.
M = [2.0 1 0; 1 -1 0; 0 0 3]
syl = SylvesterQuadraticSpace(M)
Q, s, η = orthogonal_frame(syl), squared_scaling_vector(syl), get_metric_matrix_diagonal(canonical_space(syl))
Q * Diagonal(s .* η) * Q' ≈ M                        # → true

# A vector has the same norm in both coordinate systems.
x = [1.0, 1, 1]
norm_squared(syl, x)                                 # → 6.0
norm_squared(canonical_space(syl), map_to_canonical(syl, x))             # → 6.0

# A basis that is orthogonal in this metric:
B = get_metric_orthogonal_basis(syl, [1.0 1; 0 1; 0 1])
G = get_metric_gram_matrix(syl, B)
abs(G[1, 2]) < 1e-12                                 # → true

# ----------------------------------------------------------------------------------------- isometries of a metric
# Matrices that keep the metric can be tested, factored into reflections, and written as exponentials.
rng = MersenneTwister(1)
A = exp_of_isometry_generator(st, random_bivector_isometry_generator_matrix(st, rng))
is_isometry(st, A)                                   # → true
normals = get_reflection_normals(st, A)
Matrix(similitude(st, normals)) ≈ A                  # → true
println("\nA random Lorentz transformation is a product of ", size(normals, 2), " reflections.")

# Not every isometry is an exponential: time reversal is not connected to the identity.
is_isometry_in_exp_image(st, diagm([1.0, 1, 1, -1])) # → false

# ----------------------------------------------------------------------------------------------- optimal rotations
# The rotation that takes one set of vectors as closely as possible to another one (the orthogonal Procrustes problem):
e3 = EuclideanQuadraticSpace(3)
from = randn(rng, 3, 8)
R = Matrix(rotation(e3, basis_subspace(e3, 1, 3), 0.8))
measured = R * from + 1e-3 * randn(rng, 3, 8)
found = get_optimal_frame_rotation_matrix(e3, from, measured)
println("Rotation from 8 noisy vectors: error ", round(norm(found - R); sigdigits = 2))
norm(found - R) < 5e-3                               # → true

# --------------------------------------------------------------------------------------------- eigenspaces of a map
# A Jordan block has fewer eigenvectors than its size, but its generalised eigenspace is complete.
J = [2.0 1 0; 0 2 0; 0 0 5]
[grade(a) for (λ, a) in get_standard_eigenspaces(e3, J)] |> sort         # → [1, 1]
[grade(a) for (λ, a) in get_generalized_eigenspaces(e3, J)] |> sort      # → [1, 2]
