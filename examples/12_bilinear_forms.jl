# Bilinear forms, and more operations of linear maps
# Run: julia --project=. examples/12_bilinear_forms.jl

using NuGA, NuGA.Forms, NuGA.Outermorphisms
using LinearAlgebra

# ------------------------------------------------------------------------------------------------- vibrations of a building
# Three floors. The masses are in tonnes, and the stiffnesses in MN/m.
space = EuclideanQuadraticSpace(3)
mass = BilinearForm(space, Diagonal([20.0, 20.0, 15.0]))
stiffness = BilinearForm(space, [40 -20 0; -20 35 -15; 0 -15 15])
evaluate_quadratic(stiffness, [0.01, 0.02, 0.03]) / 2 # → 0.00275
is_positive_definite(stiffness)                      # → true

modes = principal_axes(stiffness, mass)              # K v = λ M v
sqrt.(1000 * modes.values) / 2π                      # → [2.374612, 6.099210, 8.802259]
evaluate_many(mass, modes.vectors) ≈ I               # → true

# A model with two coordinates: the displacement of the roof, and the bending between the floors
f = Outermorphism(EuclideanQuadraticSpace(2), space, [0.4 1; 0.75 0.5; 1 -1])
small = principal_axes(pull_back(f, stiffness), pull_back(f, mass))
sqrt(1000 * small.values[1]) / 2π < 2.3755           # → true

# Correlations that were measured one by one do not belong together. This is the nearest matrix that can be a covariance.
measured = BilinearForm(space, [1 0.9 0.2; 0.9 1 0.9; 0.2 0.9 1])
signature(measured)                                  # → (2, 1, 0)
nearest_positive(measured).matrix[1, :]              # → [1.040718, 0.837714, 0.240718]

# ------------------------------------------------------------------------------------------- equations, means and distances
g = Outermorphism(space, [2 1 0; 0 1 0.5; 0 0 0.5])
g \ [3, 1.5, 0.5]                                    # → [1, 1, 1]
condition_number(g, 2) ≈ condition_number(g)         # → true
distance_to_isometry(g)                              # → 1.197785

# The mean of three deformations keeps the mean of the logarithms of their volumes.
maps = [Outermorphism(space, Diagonal(d)) for d in ([1.1, 1.0, 1.0], [1.0, 1.2, 1.0], [1.0, 1.0, 0.9])]
diag(Matrix(mean_map(maps; weights = [2, 1, 1])))    # → [1.048809, 1.046635, 0.974004]

# ------------------------------------------------------------------------------------- a rotation axis that moves on a cone
turn(t) = OuterDerivation(space, [0 -2 3sin(5t); 2 0 -3cos(5t); -3sin(5t) 3cos(5t) 0])
exact = Matrix(magnus_exp(turn, 0, 1, 1000))
norm(Matrix(magnus_exp(turn, 0, 1, 20)) - exact) < 3e-5   # → true

# A Lorentz transformation, split for an observer
time_space = from_signature(3, 1)
boost = boost_and_rotation(exp(OuterDerivation(time_space, [0 -0.3 0 0.5; 0.3 0 0 0; 0 0 0 0; 0.5 0 0 0])), [0, 0, 0, 1])
boost.rapidity                                       # → 0.498203
