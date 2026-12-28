# Integrals over curves, surfaces and solids, and differential forms
# Run: julia --project=. examples/13_integrals_and_forms.jl

using NuGA, NuGA.Algebra, NuGA.Calculus, NuGA.Forms
using LinearAlgebra

ga = euclidean(GeometricAlgebra, 3)
e1, e2, e3 = vectors(ga, [1 0 0; 0 1 0; 0 0 1])
origin = 0 * e1

# --------------------------------------------------------------------------------------------------- lengths, areas, volumes
torus = parametrized_domain((s, t) -> (2 + cos(t)) * (cos(s) * e1 + sin(s) * e2) + sin(t) * e3, [(0, 2π), (0, 2π)]; periodic = [true, true])
measure(torus) / 8π^2                                # → 1
abs(moments(cone(torus, origin); signed = true).mass) / 4π^2   # → 1
boundary(torus) === nothing                          # → true

# A function with a peak needs an adaptive integral.
peak = integrate_adaptive(x -> 1 / (1e-4 + x[1]^2), curve_domain(t -> t * e1, -1, 2))
peak.value ≈ 100 * (atan(200) + atan(100))           # → true
peak.error < 1e-7                                    # → true

# ------------------------------------------------------------------------------------- mass and inertia of a body from its surface
corners = [0 0 0 0 0.1 0.1 0.1 0.1; 0 0 0.2 0.2 0 0 0.2 0.2; 0 0.3 0 0.3 0 0.3 0 0.3]     # the columns are points, in metres
quads = [(1, 2, 4, 3), (5, 7, 8, 6), (1, 5, 6, 2), (3, 4, 8, 7), (1, 3, 7, 5), (2, 6, 8, 4)]
surface = mesh_domain(ga, corners, [k for q in quads for k in ([q[1], q[2], q[3]], [q[1], q[3], q[4]])])
measure(surface)                                     # → 0.22
body = moments(cone(surface, origin), x -> 7850; signed = true)
body.mass                                            # → 47.1
principal_axes(inertia_form(EuclideanQuadraticSpace(3), body)).values   # → [0.19625, 0.3925, 0.51025]

# --------------------------------------------------------------------------------------------- the work of a force along a path
force = DifferentialForm(ga, 1, [1 => x -> x[2], 2 => x -> x[1], 3 => -9.81])
path = curve_domain(t -> cos(t) * e1 + sin(t) * e2 + 0.1 * t * e3, 0, π / 4)
work = integrate(force, path)                        # → -0.270476
is_closed(force, [e1, e2 + e3])                      # → true

# The force is closed, so the work is the difference of a potential.
U = potential(force)
U(sqrt(0.5) * e1 + sqrt(0.5) * e2 + 0.025π * e3)() - U(e1)() ≈ work   # → true

# -------------------------------------------------------------------------------------------------------------- Faraday's law
# A ring of 10 cm in a magnetic field along e3 that falls by 50π T/s. The electric field turns around the axis.
electric = DifferentialForm(ga, 1, [1 => x -> -25π * x[2], 2 => x -> 25π * x[1]])
disk = parametrized_domain((r, p) -> r * (cos(p) * e1 + sin(p) * e2), [(0, 0.1), (0, 2π)]; periodic = [false, true])
integrate(electric, boundary(disk)) ≈ π^2 / 2        # the voltage along the ring, → true
integrate(exterior_derivative(electric), disk)       # → 4.934802

# ------------------------------------------------------------------------------------ the area that a three-phase voltage sweeps
function swept_area(drop)
    voltage = t -> 325 * (cos(t) * e1 + drop * cos(t - 2π / 3) * e2 + cos(t + 2π / 3) * e3)
    return directed_measure(cone(curve_domain(voltage, 0, 2π; periodic = true), origin))
end
norm(swept_area(1.0)) ≈ 1.5π * 325^2                 # → true
norm(swept_area(0.8)) / norm(swept_area(1.0))        # → 0.871780
