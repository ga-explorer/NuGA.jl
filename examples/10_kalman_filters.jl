# Kalman filters for vectors, poses, polyphase signals and systems with a symmetry.
#
# A comment `# → value` states the result of a line. The tests check it.
using NuGA, NuGA.Filtering, NuGA.Geometry, LinearAlgebra, Random
import NuGA: Symmetry

# ------------------------------------------------------------------------------------------------------ linear filters
# Position and velocity from positions with the variance 1. Nothing is known at the start, and no large number stands for that.
f = LinearKalmanFilter([0.0, 0.0], unknown_covariance(2))
update!(f, [3.0], [1.0 0], 1.0)
is_finite(f.covariance)                              # → false
predict!(f, [1 0.1; 0 1], 0.0)                       # the matrix and the noise of the step
update!(f, [3.2], [1.0 0], 1.0)
f.mean                                               # → [3.2, 2]
# The estimates of all times with all measurements
length(smooth(f))                                    # → 2

# The steady state of a scalar random walk is the golden ratio.
s = steady_state(FilterStep([1.0;;], 1.0, [1.0;;], 1.0))
covariance_matrix(s.prediction)[1]                   # → 1.618034

# One update is a projection in a space with one axis for each source of uncertainty.
g = UpdateGeometry([1.0, 0.0], [2.0 0; 0 1], [1.6], [1.0 0], 0.5)
E = error_vectors(g)
E * E' ≈ covariance_matrix(estimate(g).covariance)    # → true

# --------------------------------------------------------------------------------------------------- nonlinear functions
# A distance from the origin. The filter computes the derivative and iterates.
h = KalmanFilter(Gaussian(VectorStates(2), [3.0, 4.0], 0.1))
update!(h, StateMeasurement(x -> sqrt(x[1]^2 + x[2]^2), 5.2, 0.01))
estimate(h).mean                                     # → [3.109091, 4.145455]

# --------------------------------------------------------------------------------------------------------- a moving body
pga = PGaGeometricSpace(3)
poses = MotorStates(pga)                             # the state is a motor, the error a bivector
start = Gaussian(poses, translation(pga, zeros(3)), covariance_of(poses; linear = 1.0, angular = 0.7))
body = KalmanFilter(start)
marks = [4.0 0 0 -3; 0 5 0 2; 0 0 3 1]               # known points of the world, as columns
seen = MotorMeasurements(poses)
update!(body, measured_points(seen, marks, marks .- [1, 0, 0], 0.01))
turning = [0 -0.3 0; 0.3 0 0; 0 0 0]
predict_velocity!(body, change_of(poses; linear = [0.5, 0, 0], angular = turning), 1.0, covariance_of(poses; linear = 0.02, angular = 0.02))
update!(body, measured_points(seen, marks[:, 1:1], [2.4, -0.8, 0.0], 0.01); gate = 0.999).is_accepted     # → true
decode_motion(pga, estimate(body).mean).translation  # → [1.482886, 0.06938, 0.000191]
deviations(estimate(body).covariance)                # of the position, then of the angles

# ------------------------------------------------------------------------------------ wrong measurements and unknown noise
# Each of five points is wrong with a probability of 10 %. A robust loss gives such a point a small weight.
rng = MersenneTwister(3)
points = [4.0 0 0 -3 2; 0 5 0 2 -3; 0 0 3 1 1]
known = covariance_of(poses; linear = 1.0, angular = 0.3)
filters = [KalmanFilter(Gaussian(poses, translation(pga, zeros(3)), known); loss) for loss in (nothing, HuberLoss(), StudentTLoss())]
errors = zeros(3)
for k in 1:60                                        # the body rests at (0.5, 0, 0)
    z = points .- [0.5, 0, 0] .+ 0.05randn(rng, 3, 5)
    for i in 1:5
        rand(rng) < 0.1 && (z[:, i] += 2randn(rng, 3))
    end
    for (i, k) in enumerate(filters)
        predict_velocity!(k, zeros(6), 1.0, covariance_of(poses; linear = 0.02, angular = 0.02))
        update!(k, measured_points(seen, points, z, 0.05^2))
        errors[i] += norm(decode_motion(pga, estimate(k).mean).translation - [0.5, 0, 0]) / 60
    end
end
errors[3] < errors[2] < errors[1] / 3                # → true

# The noise of a random walk and of its sensor, from the data alone. The true variances are 0.04 and 0.25.
walk = cumsum(0.2randn(rng, 2000))
data = walk + 0.5randn(rng, 2000)
q, r = NoiseEstimate(1, 1.0), NoiseEstimate(1, 1.0)
function run_walk()
    k = LinearKalmanFilter([0.0], unknown_covariance(1))
    for z in data
        predict!(k, [1.0;;], q)
        update!(k, [z], [1.0;;], r)
    end
    return k
end
run_walk()                                           # the estimates learn while the filter runs
only(noise_matrix(q)), only(noise_matrix(r))
fit = fit_noise(run_walk, [q, r])                    # the largest likelihood for all data
abs(only(noise_matrix(q)) - 0.04) < 3only(variance_deviations(q)), abs(only(noise_matrix(r)) - 0.25) < 3only(variance_deviations(r))   # → (true, true)

# ------------------------------------------------------------------------------------------------------- a voltage sag
# Phase a falls to 40 % at 0.1 s. The tracker follows the zero, the negative and the positive sequence.
time = (0:399) / 2000
size_of_a = [t >= 0.1 ? 0.4 : 1.0 for t in time]
volts = [(i == 0 ? size_of_a[k] : 1.0) * cos(2π * (50time[k] - i / 3)) for k in 1:400, i in 0:2]
tracker = PolyphaseTracker(2000, 50; noise = 0.0025, amplitude_noise = 1.0)
live = track!(tracker, volts)                        # after each sample
later = smooth(tracker)                              # with all samples
amplitudes(later[301])                               # → [0.2, 0.2, 0.8]
ellipse = UncertainEllipse(phase_phasors(later[301])...)
ellipse.semi_major, abs(ellipse.semi_minor)          # → (1.224745, 0.812404)

# ------------------------------------------------------------------------------------------------- systems with symmetry
# Six coupled cells in a ring: one small filter for each mode gives the same result as the full filter.
group = Symmetry.dihedral(6)
modes = Symmetry.ModeDecomposition(group)
ring(a, b) = [i == j ? a : mod(i - j, 6) in (1, 5) ? b : 0.0 for i in 1:6, j in 1:6]
start = zeros(6), 1.0 * I(6)
small, full = SymmetricKalmanFilter(group, start...), LinearKalmanFilter(start...)
for k in (small, full)
    predict!(k, ring(0.8, 0.05), ring(0.3, 0.1))
    update!(k, collect(1.0:6), ring(1.0, 0.2), 0.4)
end
estimate(small).mean ≈ full.mean                     # → true
# The smallest perturbation that makes a stable loop unstable. The eigenvalues are at −1.
Symmetry.StabilityMargin([-1.0 20; 0 -1]).modes[1].margin                # → 0.049876

# --------------------------------------------------------------------------------------------- is the covariance right?
# The normalised squared errors of 200 independent starts
rng = MersenneTwister(1)
squares = map(1:200) do _
    truth = randn(rng, 2)
    k = LinearKalmanFilter(zeros(2), 1.0 * I(2))
    update!(k, [truth[1] + 0.5randn(rng)], [1.0 0], 0.25)
    normalized_square(k.covariance, truth - k.mean)
end
is_consistent(check_consistency(squares, 2))         # → true
