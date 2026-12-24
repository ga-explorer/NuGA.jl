# Tutorial 8: numerical accuracy, errors and validations

using NuGA, NuGA.Validations, LinearAlgebra, Printf, Random

# ---------------------------------------------------------------------------------- sums and products without loss
# The kernels keep the rounding errors of sums and products and add them back.
x, y = [1e16, 1.0, -1e16], [1.0, 1.0, 1.0]
dot(x, y)                                            # → 0.0
NuGA.Kernels.dot2(x, y)                              # → 1.0

# The determinant data keep the exponent apart, so nothing overflows in between.
d = NuGA.Kernels.from_product(fill(1e200, 3)) / NuGA.Kernels.from_product(fill(1e199, 3))
NuGA.Kernels.value(d)                                # → 1000.0

# --------------------------------------------------------------------------------------------- small angles
# An angle from the cosine is useless below 1e-8. The principal angles come from sines and cosines.
e3 = EuclideanQuadraticSpace(3)
a = basis_subspace(e3, 1, 2)
θ = 1e-10
tilted = map_subspace(rotation(e3, basis_subspace(e3, 2, 3), θ), a)
isapprox(get_max_principal_angle(a, tilted), θ; rtol = 1e-4)             # → true
n1, n2 = to_vector(hodge_dual(a)), to_vector(hodge_dual(tilted))
@printf("Angle 1e-10: %.6e from the principal angles, %.6e from the cosine\n",
        get_max_principal_angle(a, tilted), acos(min(1.0, dot(n1, n2))))

# ----------------------------------------------------------------------------------- products of many reflections
rng = MersenneTwister(4)
f = random_similitude(e3, rng, 2)
many = foldl(∘, fill(f, 500))
v = randn(rng, 3)
@printf("1000 reflections change the length of a vector by %.1e\n", abs(norm(many(v)) / norm(v) - 1))
isapprox(norm(many(v)), norm(v); rtol = 1e-13)       # → true

# ---------------------------------------------------------------------------------------------------------- errors
# Impossible requests raise a GeometryError with an explanation.
st = minkowski(4)
null = vector(st, 1, 0, 0, 1)
for (what, action) in ("inverse of a null vector" => () -> inv(null),
                       "reflection in a null vector" => () -> reflection(st, null),
                       "logarithm of a reflection" => () -> log(similitude(e3, [1, 0, 0])),
                       "vector of the wrong length" => () -> norm_squared(st, [1, 2, 3]))
    try
        action()
    catch e
        println(rpad(what, 29), typeof(e), ": ", first(sprint(showerror, e), 90))
    end
end

# ------------------------------------------------------------------------------------------------------ validations
# Compare a family of functions with BigFloat references. More trials and dimensions take longer.
results = run_validations("euclidean-bivector"; trials = 3, max_dimensions = 4, verbose = false)
isempty(failures(results))                           # → true
exponentials = filter(r -> r.name == "Exponential", results)
println(length(results), " checks. Largest relative error of the exponentials: ",
        @sprintf("%.1e", maximum(r -> maximum(r.statistics), exponentials)))
