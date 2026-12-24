# Tutorial 7: vector-valued signals and operators with a symmetry

using NuGA, LinearAlgebra, Random
import NuGA.Signals
import NuGA.Symmetry as Y

# ------------------------------------------------------------------------------------------- symmetrical components
# An unbalanced set of three phasors is the sum of a zero, a positive and a negative sequence (Fortescue 1918).
unit(θ) = cis(deg2rad(θ))
currents = [10.0 * unit(0), 8.0 * unit(-110), 9.0 * unit(125)]
transform = Y.SequenceTransform(3)
components = Y.analyze(transform, currents)
Y.synthesize(transform, components) ≈ currents       # → true
sum(abs2, components) ≈ sum(abs2, currents)          # → true
for k in 1:3
    println(rpad(Y.sequence_label(3, k - 1), 10), round(abs(components[k]) / √3; digits = 3), " A in each phase")
end

# ------------------------------------------------------------------------------------ operators close to a symmetry
# A transposed line has a circulant impedance matrix. `project` finds the nearest one and `rho` the relative distance.
z = [2.0 0.5 0.4; 0.4 2.0 0.5; 0.5 0.4 2.2]
cyclic = Y.cyclic_channel_shift(3)
nearest = Y.project(z, cyclic)
norm(z - nearest) / norm(z) ≈ Y.rho(z, cyclic)       # → true
# In the sequence components the nearest operator is diagonal, so the three sequences do not mix.
D = transform.matrix' * nearest * transform.matrix
norm(D - Diagonal(D)) < 1e-12                        # → true
# The passivity of the operator follows from three numbers instead of a 3 × 3 eigenvalue problem.
Y.is_passive(z)                                      # → true

# ---------------------------------------------------------------------------------------- filters on whole signals
# A convolution that commutes with the cyclic shift of the channels has circulant transfer matrices.
rng = MersenneTwister(2)
T = 16
h = Y.random_equivariant_convolution(rng, cyclic, T)
x = randn(rng, T, 3)
shift(u) = circshift(u, (0, 1))
h(shift(x)) ≈ shift(h(x))                            # → true

# ----------------------------------------------------------------------------------------------------- polarization
# Each harmonic of a vector-valued signal runs along an ellipse.
t = 2π * (0:T-1) / T
orbit = [3cos.(2t) sin.(2t) zeros(T)]
ellipse = Y.polarization(Y.phasor(orbit, 2))
abs(Y.semi_major(ellipse)) / abs(Y.semi_minor(ellipse))                  # → 3.0

# ------------------------------------------------------------------------------------------------- the polar form
# The VV convolution multiplies signals with the rotation and scaling that take the first axis to each sample.
samples = [cos.(t) sin.(t) zeros(T)]
echo = [1.0 0 0; 0 0 0; 0.5 0 0]                     # an impulse and an echo, along the reference axis
y = Signals.vv_convolve(samples, echo; antipodal = :skip)
y.y[4, :] ≈ samples[4, :] + 0.5 * samples[2, :]      # → true

# A bivector generates a signal with one frequency in each of its planes.
e4 = EuclideanQuadraticSpace(4)
B = 2 * bivector_from_outer_product(e4, [1, 0, 0, 0], [0, 1, 0, 0]) + 5 * bivector_from_outer_product(e4, [0, 0, 1, 0], [0, 0, 0, 1])
planes, rates = Signals.invariant_planes(B)
sort(abs.(rates))                                    # → [2, 5]
δ, x₀ = 2π / 100, [1.0, 0, 1, 0]
generated = reduce(vcat, [apply_exponential(B, k * δ, x₀)' for k in 0:99])
ω, spectra = Signals.planar_spectra_dft(generated, δ, 0.0, planes)
[ω[argmax(abs.(line))] for line in eachrow(spectra)] ≈ -rates            # → true
