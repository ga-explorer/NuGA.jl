# NuGA.Filtering: Kalman filters

Written by `docs/make_reference.jl` from the docstrings.

- [`src/algebra/geometric_algebra.jl`](#srcalgebrageometric_algebrajl)
- [`src/calculus/spaces/rates.jl`](#srccalculusspacesratesjl)
- [`src/filtering/consistency.jl`](#srcfilteringconsistencyjl)
- [`src/filtering/covariance.jl`](#srcfilteringcovariancejl)
- [`src/filtering/covariance_symmetry.jl`](#srcfilteringcovariance_symmetryjl)
- [`src/filtering/ellipse.jl`](#srcfilteringellipsejl)
- [`src/filtering/extended_poses.jl`](#srcfilteringextended_posesjl)
- [`src/filtering/filters.jl`](#srcfilteringfiltersjl)
- [`src/filtering/gaussian.jl`](#srcfilteringgaussianjl)
- [`src/filtering/linear.jl`](#srcfilteringlinearjl)
- [`src/filtering/motors.jl`](#srcfilteringmotorsjl)
- [`src/filtering/noise_estimation.jl`](#srcfilteringnoise_estimationjl)
- [`src/filtering/polyphase.jl`](#srcfilteringpolyphasejl)
- [`src/filtering/pose_symmetry.jl`](#srcfilteringpose_symmetryjl)
- [`src/filtering/riccati.jl`](#srcfilteringriccatijl)
- [`src/filtering/robust.jl`](#srcfilteringrobustjl)
- [`src/filtering/rotating_frame.jl`](#srcfilteringrotating_framejl)
- [`src/filtering/spectral.jl`](#srcfilteringspectraljl)
- [`src/filtering/states.jl`](#srcfilteringstatesjl)
- [`src/filtering/subspace_states.jl`](#srcfilteringsubspace_statesjl)
- [`src/filtering/symmetric.jl`](#srcfilteringsymmetricjl)
- [`src/filtering/tracking.jl`](#srcfilteringtrackingjl)
- [`src/filtering/update_geometry.jl`](#srcfilteringupdate_geometryjl)
- [`src/filtering/versor_states.jl`](#srcfilteringversor_statesjl)

## src/algebra/geometric_algebra.jl

The geometric algebra object: a metric plus factories for its elements.

### dimension

The number of basis vectors, or `nothing` if it is unbounded.

The dimension of a domain: 0 for points, 1 for curves, 2 for surfaces and 3 for solids.

The dimension of the surface.

    dimension(class::OperatorClass)

The number of free real parameters of an operator of the class.

    dimension(group)

The dimension D of the space on which a `SymmetryGroup` acts.

    dimension(modes::ModeDecomposition)

The dimension of the operator class, Σ m² dim 𝔻.

## src/calculus/spaces/rates.jl

The derivatives of blades and similitudes in factored form.

### move

    move(rate, t)

The blade or the similitude after the time t on the standard curve with this rate: a uniform turn of the subspace with an exponential weight,
or `exp(t(σ + W M)) S`.

## src/filtering/consistency.jl

Tests that tell whether the covariance of a filter agrees with its errors.

### chi_squared_quantile

    chi_squared_quantile(probability, degrees_of_freedom)

The number that a sample of the χ² distribution does not exceed with this probability.

### ConsistencyResult

The test of normalised squared errors against the χ² distribution.

- `mean`: the mean of the normalised squares divided by the degrees of freedom. A correct filter has a value near 1, and a filter that trusts its
  estimate too much has a larger one.
- `lower`, `upper`: the limits between which the mean of a correct filter is with the given probability.
- `p_value`: the probability that a correct filter has a mean at least as far from the centre of the distribution.

### is_consistent

True if the errors agree with the covariance.

### check_consistency

    check_consistency(normalized_squares, degrees_of_freedom; probability = 0.95)

The test of independent normalised squares.

The squares are normalised estimation errors of different runs, or normalised innovations, also of the same run. `degrees_of_freedom` is one number
or one for each square. The errors of one run at different times depend on each other, so they need `simulate`, which tests each time alone.

The test of the estimates of all runs at one time.

### SimulationResult

The normalised squared errors of many runs, with one row for each run and one column for each time.

### mean_errors

The mean normalised square at each time, divided by the degrees of freedom.

### simulate

    simulate(run, count; seed = 0)

Runs a filter many times with random data.

`run(random)` gets a random number generator. It makes the true states and the measurements, runs the filter, and returns pairs (estimate, true
state), one for each time that should be tested.

## src/filtering/covariance.jl

Covariances as square roots, and the conditioning that every filter of this module uses.

### Covariance

    Covariance(root, unknown = nothing)

A covariance, stored as a square root S with `P = S S'`, and directions D about which nothing is known (the columns of `unknown`).

The filters for symmetric systems also use complex roots. The real and the imaginary part of the complex vector then have the joint covariance
`[Re P  -Im P; Im P  Re P]`.

See also `covariance_from_matrix`, `covariance_from_deviations`, `zero_covariance`, `unknown_covariance`,
`covariance_matrix`, `deviations`, `propagate`.

### covariance_from_matrix

The covariance with a symmetric positive semidefinite matrix.

### covariance_from_deviations

Independent coordinates with these standard deviations.

### zero_covariance

The covariance of an exact quantity.

### unknown_covariance

Nothing is known about the n coordinates, or about the given directions (the columns of a matrix).

### covariance

    covariance(value, n)

A covariance of n coordinates from a `Covariance`, a matrix, a vector of variances, one variance, or `nothing` for zero.

A `NoiseEstimate` gives its present value. If it has fewer coordinates, it is repeated for each object.

### is_finite

False if nothing is known about some direction.

### covariance_matrix

The matrix `S S'`. An error if a direction is unknown.

### deviations

The standard deviation of each coordinate, infinite if an unknown direction moves it.

### whitening

A matrix W with `|W e|² = e' P⁻¹ e`. It has no rows for unknown directions, which count as zero. An error if some direction is exact.

### propagate

    propagate(P::Covariance, F)

The covariance of `F x`, for a matrix F or an `Outermorphism`.

### join_covariances

The covariance of independent quantities, one after the other.

### normalized_square

`e' P⁻¹ e`. Unknown directions count as zero. The result is infinite if the error leaves the range of P.

### log_likelihood

The logarithm of the density of the measurement. A direction about which nothing was known before has no finite density. Its infinite constant is
left out.

The logarithm of the density of the measurement.

## src/filtering/covariance_symmetry.jl

The symmetry of covariances: distances, a statistical test, estimation from samples, and filters with averaged noise.

### symmetry_shares

    symmetry_shares(covariance, groups)

The parts of `‖P‖²` that the layers of a chain of symmetries explain. Their sum is 1.

`groups` is a chain in which each group contains the one before it. The result has one number more than the chain. The first is the share that breaks
even the smallest symmetry. Number i is the share that has the symmetry i − 1 and breaks the symmetry i. The last one has all symmetries.

### circularity_coefficients

    circularity_coefficients(covariance)

How far an uncertain phasor vector is from a proper one: n numbers between 0 and 1, largest first.

The covariance belongs to `[real(z); imag(z)]` of z in ℂⁿ. If all numbers are zero, the errors of z and `e^{iφ} z` have the same distribution, and a
complex filter loses nothing. The number 1 means that some complex combination of z is real.

### SymmetryTest

    SymmetryTest

The likelihood-ratio test of the statement that the distribution of some samples has a symmetry, from `symmetry_test`.

- `statistic`: twice the logarithm of the likelihood ratio, scaled so that its mean is right for few samples too.
- `degrees_of_freedom`: the number of independent conditions that the symmetry puts on a covariance.
- `p_value`: the probability of a value at least as large if the symmetry is true. A small one speaks against the symmetry.

### estimate_symmetric_covariance

    estimate_symmetric_covariance(samples, group; mean = nothing)

The most likely covariance with a symmetry for normal samples, one in each row.

The mean of the samples is used if `mean` is not given. The symmetry reduces the error, so that fewer samples suffice.

### symmetry_test

    symmetry_test(samples, group; mean = nothing, simulations = 0, rng = MersenneTwister(0))

Tests if the covariance of normal samples, one in each row, commutes with a group. The result is a `SymmetryTest`.

It needs more samples than coordinates. The p-value uses the χ² distribution. With `simulations` it comes from this number of random data sets, which
is exact also for few samples, because the statistic has the same distribution for every covariance with the symmetry.

### AveragedFilterReport

    AveragedFilterReport

What a filter loses if it uses averaged noise covariances to get a symmetry, from `averaged_filter_report`.

- `averaged`: the `SteadyState` that the filter with the averaged noise computes.
- `optimal`: the steady state of the filter with the true noise.
- `actual`: the covariance of the prediction error that the averaged filter really has with the true noise. Its average over the group is
  `averaged.prediction`, so the total error that the filter reports is right.

`total_variance` and `loss` compare the two.

### total_variance

The sum of the variances of the prediction error. The averaged filter reports the same number.

### loss

The relative increase of the sum of the variances against the optimal filter.

### averaged_filter_report

    averaged_filter_report(group, measurement_group, matrix, noise, measurement_matrix, measurement_noise)

Compares the filter with averaged noise covariances with the best one, as an `AveragedFilterReport`.

F must commute with the group. H must turn the action of `group` on the states into the one of `measurement_group` on the measurements, with the
generators in the same order. Only the noise can break the symmetry.

## src/filtering/ellipse.jl

The ellipse of an uncertain phasor.

### UncertainEllipse

    UncertainEllipse(phasor, covariance; limit = 3.0)

The ellipse that `Re(z e^{iθ})` runs through for growing θ, with the errors of its shape and position.

`phasor` is z in ℂⁿ, and `covariance` belongs to the 2n numbers `[real(z); imag(z)]`. The ellipse is `a cos(θ + φ) u + b sin(θ + φ) v` with the
semi-axes a ≥ b and orthonormal vectors u and v, so the point turns from u to v. The deviations are of first order in the errors.

- `semi_major`, `semi_minor`, `major_axis`, `minor_axis`, `phase`: the numbers a and b, the vectors u and v, and φ.
- `axes_covariance`: the covariance of (a, b).
- `phase_deviation`, `direction_deviation`: the standard deviations of φ and of the angle of u in the plane, in radians.
- `tilt_deviations`: the largest standard deviations of the angles by which u and v leave the plane, in radians. For n = 2 they are zero.
- `has_axes`: false if the semi-axes differ by less than `limit` standard deviations. For a circle, u and φ are arbitrary.
- `has_plane`: false if b is less than `limit` standard deviations. For a line, the plane and the sense of the rotation are arbitrary.

The deviations of values that are not defined are infinite. See also `plane_normal`, `normal_covariance`, `turning_sense` and
`sense_probability`.

### plane_normal

For n = 3, the unit vector around which the point of an `UncertainEllipse` turns counterclockwise.

### normal_covariance

The covariance of `plane_normal`, if the plane is defined.

### turning_sense

For n = 2, +1 if the point of an `UncertainEllipse` turns counterclockwise and −1 if it turns clockwise.

### sense_probability

For n = 2, the probability that `turning_sense` is right.

## src/filtering/extended_poses.jl

Extended poses: a rotation and several vectors in one versor, and the filter for inertial sensors.

### ExtendedPoseStates

    ExtendedPoseStates(count = 2; side = :body)

The versors of a rotation and `count` vectors, in the space with the signature (3, 0, count).

An extended pose has a rotation R from the body to the world and vectors of the world. By convention the first vector is a velocity and the second one is
a position. The others are landmarks. The matrices `[R T; 0 1]` with the vectors as the columns of T multiply as the versors do. The error of an inertial
navigation follows a linear equation in this group.

The coordinates of a change are the rotation vector ω and then one vector for each vector of the state. For an error on the body side all of them have
components along the axes of the body. See also `encode_pose`, `decode_pose`, `inertial_step` and `InertialFilter`.

### covariance_of

Independent errors of an `ExtendedPoseStates` with one standard deviation for the angle in radians and one for each vector.

    covariance_of(states; linear = 0.0, angular = 0.0, scale = 0.0)

Independent errors with one standard deviation for each part of the change of `MotorStates`: lengths, angles in radians, relative lengths.

### encode_pose

    encode_pose(states, rotation, vectors...)

The versor of a rotation matrix and the vectors of an `ExtendedPoseStates`.

### decode_pose

The rotation matrix of a versor of `ExtendedPoseStates`, and a matrix with the vectors as columns.

### inertial_step

    inertial_step(states, x, angular_velocity, acceleration, time, gravity, slopes = nothing)

The state after a time with a constant angular velocity and a constant measured acceleration, both in the body.

An acceleration sensor at rest measures the opposite of gravity. The result is exact. Returns the state, the derivative F by a change of x, and the
derivative G by the six numbers of the sensor. F does not depend on x for an error on the body side, and neither does the law `δ' = F δ` depend on the size
of δ.

`slopes` is the pair of the changes per second of the angular velocity and of the acceleration, for values that change linearly around their given means. The
first commutator of the Magnus expansion then corrects the result, and the error is of fifth order in the time. This is the coning and sculling correction of
inertial navigation. G keeps the slopes fixed, as for a bias.

### inertial_prediction

An inertial step for `predict_with!`. `noise` is the covariance of the six measured numbers.

### ExtendedPoseMeasurements

    ExtendedPoseMeasurements(states)

The ready measurements for an extended pose, alone or as the first part of `ProductStates`.

The functions are `measured_velocity`, `measured_position`, `measured_vector`, `measured_points`,
`measured_directions`, `measured_landmarks` and `measured_pose`. `noise` is the covariance of the numbers of one object, or of all
numbers. A robust loss gives each object its own weight.

### measured_pose

    measured_pose(function, measurements, value, noise; invariant_side = nothing)

Measured numbers of an extended pose. `value` has one column for each object, or is a vector for one object.

`function(R, T)` returns the numbers and their derivative by the coordinates of a change on the body side: the rotation changes by `R [ω×]`, and a vector
by `R u`.

### measured_vector

    measured_vector(measurements, index, value, noise; offset = zeros(3))

A measured vector of an extended pose in the world: 1 is the velocity, 2 the position. `offset` is the place of the sensor in the body, such as the place
of a satellite antenna for a measured position.

### measured_velocity

The measured velocity, with the components of the `:world` or of the `:body`: `measured_velocity(measurements, value, noise; seen_from = :world)`.

### measured_position

The measured position in the world of a point of the body: `measured_position(measurements, value, noise; offset = zeros(3))`.

### measured_points

    measured_points(measurements::ExtendedPoseMeasurements, points, measured, noise)

The positions of known points of the world as the body sees them.

    measured_points(measurements, points, measured, noise; seen_from = :body)

The measured positions of known points. NaN means that a number is missing.

### measured_directions

    measured_directions(measurements::ExtendedPoseMeasurements, directions, measured, noise)

Known directions of the world as the body sees them, such as the magnetic field. All are used as unit vectors.

    measured_directions(measurements, directions, measured, noise; seen_from = :body)

The measured directions of known directions, such as the vertical or a star. All are used as unit vectors, so for small errors `noise` is the variance of
the angle in radians.

### measured_landmarks

    measured_landmarks(measurements, indices, measured, noise)

The positions of landmarks of the state as the body sees them. The first landmark has the index 1.

### InertialFilter

    InertialFilter(rotation, velocity, position, covariance; biases = zeros(6), bias_covariance = nothing, gravity = [0, 0, -9.80665], options...)
    InertialFilter(start::Gaussian; gravity, options...)

The Kalman filter for a body with sensors for its angular velocity and its acceleration.

The state is an extended pose (velocity, position, landmarks) and the six biases of the sensor. `covariance` belongs to the nine coordinates of
`ExtendedPoseStates`: the rotation, the velocity and the position, each with components along the axes of the body. The first three biases belong to
the angular velocity. A zero covariance of the biases means that they are known. The error on the body side follows a linear law exactly if the biases are
known. With unknown biases the law holds to first order. The options are those of `KalmanFilter`.

With the option `coning_correction = true`, a step takes into account that the angular velocity and the acceleration change during the step. Their slopes come
from the difference to the step before, so this needs steps that follow each other without a gap.

The functions are `predict_inertial!`, `update!`, `smooth`, `add_landmark!`, `add_known_landmark!`,
`remove_landmark!`, `pose_parts` and `state_vector`. `ExtendedPoseMeasurements``(filter)` makes the measurements.

### pose_parts

    pose_parts(filter::InertialFilter)
    pose_parts(gaussian)

The parts of the estimate as a named tuple `(rotation, velocity, position, landmarks, biases)`. The landmarks are the columns of a matrix.

### state_vector

One vector of an `InertialFilter` with its covariance in the world: 1 is the velocity, 2 the position, then come the landmarks.

### predict_inertial!

    predict_inertial!(filter, angular_velocity, acceleration, time, noise = nothing, bias_noise = nothing)

A step with the measured angular velocity and acceleration of the body.

`noise` is the covariance of the six measured numbers, the means over the step. `bias_noise` is the covariance of the change of the biases in the step.

### add_landmark!

    add_landmark!(filter::InertialFilter, seen, noise)

Adds a landmark that the body sees at a place for the first time. Returns its index.

The smoother starts again here, because the state gets another dimension. `noise` can have unknown directions, such as the distance of a landmark that only
has a direction.

### add_known_landmark!

Adds a landmark with an independent estimate of its position in the world: `add_known_landmark!(filter, position, covariance)`. Returns its index.

### remove_landmark!

Removes a landmark. The later ones get the next lower index. The smoother starts again here.

## src/filtering/filters.jl

The Kalman filter and the smoother for every kind of state.

### StateMeasurement

    StateMeasurement(function, measured::Gaussian; invariant_side = nothing, groups = nothing)
    StateMeasurement(function, value, noise; invariant_side = nothing, group_size = nothing)

A measured value of a function of the state.

`function` gets the state as a tangent and returns numbers, vectors, a versor or a blade. For the unscented update it gets plain states. `measured` is
the measured `Gaussian`. If it is a versor or a blade, the curvature of the space of the measurement is included, because the derivative of the
difference is exact. The second form is for measured numbers. The values that are NaN are missing.

`invariant_side` is the side of the versor error for which the measurement has a derivative that does not depend on the estimate, if there is one.

`groups` has a number for each measured number. Those with the same one belong together, such as the coordinates of one point, and a robust loss gives them
a common weight. In the second form, every `group_size` numbers in a row belong to one object. Without groups, all numbers belong together.

### KalmanFilter

    KalmanFilter(start::Gaussian; mode = :iterated, gate = nothing, loss = nothing, keep_history = true, quadrature_order = 5)

The Kalman filter for the states of a `StateSpace`. `start` is the uncertain first state. `gate` is the default probability of the outlier test,
such as 0.999, or nothing for no test. `loss` is the default `RobustLoss`, which lowers the influence of wrong measurements, or nothing for normal
errors. The current `Gaussian` is `estimate``(filter)`.

A noise can be a `NoiseEstimate`, which the filter then improves with each measurement.

The `mode` says how a measurement changes the estimate:

- `:iterated`: the measurement is linearised at the new estimate, so the estimate is the most probable state.
- `:single_step`: the measurement is linearised once, at the prediction.
- `:invariant`: the invariant extended Kalman filter. The measurement is linearised once, with the versor error on the side where the derivative does
  not depend on the estimate, and the coordinates of the covariance stay as they are.
- `:unscented`: the function is evaluated at sample points. It needs no derivative.
- `:quadrature`: the function is evaluated at the points of Gauss's rule with `quadrature_order` points in each direction. This is more accurate for
  functions that are far from linear, but the number of points grows exponentially with the dimension of the state.

# Example

```julia
states = MotorStates(PGaGeometricSpace(3))
start = Gaussian(states, identity_similitude(states.model.space), covariance_of(states; linear = 1.0, angular = 0.2))
filter = KalmanFilter(start)
landmark = StateMeasurement(x -> decode_point(GeometryCalculus(states.model, x), map_subspace(x, point(states.model, [1, 0, 0]))), [1.1, 0.4, 0.0], 0.01)
update!(filter, landmark)
estimate(filter).mean
```

### estimate

The current `Gaussian` of a filter.

The mean and the covariance of a filter as a `Gaussian`.

The components at the time of the last sample, as a `PolyphaseEstimate`. The first sample has the time 0.

The updated estimate.

### predict!

    predict!(filter, function, noise = nothing; unscented = false, quadrature_order = nothing)

One step in time. `function` gets the state as a tangent and returns the next state.

`noise` is the covariance of the coordinates of the next state, or a function that returns it for a state. With `unscented` or a `quadrature_order` the
function gets plain states, at sigma points or at the points of Gauss's rule.

    predict!(filter::LinearKalmanFilter, matrix, noise = nothing; offset = nothing, noise_matrix = nothing)

One step in time, `x' = F x + c + G w`. `noise` is the covariance of w, and G is 1 if it is not given.

    predict!(filter::RotatingFrameFilter; offset = nothing)

One step in time. `offset` is the vector c in the frame, for example a known input.

### predict_with!

    predict_with!(evaluate, filter)

One step in time with a derivative in closed form. `evaluate(x)` returns the next state, the matrix of the change of the next state for a change of x,
and the `Covariance` of the noise in the coordinates of the next state.

### update!

    update!(filter, measurement; mode = filter.mode, gate, loss)

Uses a `StateMeasurement` and returns an `UpdateResult`. A `gate` or a `loss` replaces the default ones of the filter.

    update!(filter::LinearKalmanFilter, measured, matrix, noise; offset = nothing, gate = nothing, loss = nothing, group_size = nothing)

The measurement `z = H x + c + v`. The result is an `UpdateResult`.

The values that are NaN are missing. `gate` is a probability such as 0.999. A measurement is rejected if a correct one would be nearer to its
prediction with this probability.

`loss` is a `RobustLoss` that lowers the influence of wrong values. Then every `group_size` numbers in a row get a common weight, or all numbers if
it is not given. Use 1 for independent sensors. The filter cannot recognise a wrong value before the state is known, and it does not change old weights.
`smooth` of a `KalmanFilter` does.

    update!(tracker::PolyphaseTracker, sample; gate = nothing)

Uses the next sample of all phases. The values that are NaN are missing. `gate` is the probability of the outlier test, such as 0.999. A rejected sample
counts as missing.

    update!(filter::RotatingFrameFilter, measured; gate = nothing, loss = nothing)

Uses a measurement in the frame that stands still. With a steady gain, no values can be missing. The innovation of the result belongs to the turning
frame. A robust `loss` gives all values a common weight. It changes the gain, so a filter with a steady gain has none.

    update!(filter::SymmetricKalmanFilter, measured, matrix, noise; offset = nothing, gate = nothing)

The measurement `z = H x + c + v`. The noise must not have exact directions, and no value can be missing.

### smooth

    smooth(filter; max_iterations = 50, tolerance = 1e-9)

The estimates at the start and after each step in time, given all measurements up to now.

A backward pass over the filter comes first. Then all steps and measurements are linearised again at the new path, until the path is the most probable
one. Robust measurements get new weights there. `max_iterations = 0` keeps the result of the backward pass.

    smooth(filter)

The estimates at the start and after each step in time, given all measurements up to now.

Robust measurements of a `LinearKalmanFilter` keep the weights that they had in the filter. A `KalmanFilter` finds new ones.

    smooth(tracker::PolyphaseTracker; max_iterations = 10)

The estimates at the times of all samples, given all samples up to now. With unknown frequencies or a robust loss, the model is linearised
again at the new path until the path is the most probable one.

    smooth(filter::RotatingFrameFilter; in_frame = false)

The estimates at the start and after each step in time, given all measurements up to now.

### fuse

    fuse(a::Gaussian, b::Gaussian)

The combination of two independent estimates of the same state.

## src/filtering/gaussian.jl

Uncertain vectors, versors and subspaces.

### Gaussian

    Gaussian(states, mean, covariance = nothing)
    Gaussian(mean, covariance = nothing)

A state together with the covariance of its small changes. The second form is an uncertain vector.

The state is `move(states, mean, δ)` with a normal distribution of the coordinates δ. The covariance is a `Covariance`, a matrix, a vector of
variances or one variance. The operations keep the terms of first order in δ. A Gaussian can be called on nothing, but it has the functions
`normalized_error_squared`, `log_density`, `map_gaussian`, `map_unscented`, `map_quadrature`,
`best_linear_part`, `with_side`, `compose`, `inv`, `fuse` and `rand`.

### normalized_error_squared

`δ' P⁻¹ δ` for the change δ from the mean to a state. For a correct covariance and the true state it is a sample of the χ² distribution with
`dimension(g)` degrees of freedom.

### log_density

The logarithm of the density of the coordinates δ of a state.

### map_gaussian

    map_gaussian(function, g; to = nothing, noise = nothing)

The image under a function, which gets the mean as a tangent and returns numbers, vectors or a state of the state space `to`. `noise` is the
covariance of an independent error of the result.

### moved

The mean after a change. The covariance goes along with the exact derivative of the move.

### sigma_points

    sigma_points(g; center_weight = 0.0)

States that have the mean and the covariance of this distribution, their weights, and their coordinates (columns).

The points are `±√(n / (1 - w₀))` standard deviations away from the mean, which has the weight w₀. All weights are positive or zero, so each
covariance that is computed from the points has a square root.

### quadrature_points

    quadrature_points(g, order = 5)

The points of Gauss's rule with `order` points in each direction, their weights, and their coordinates (columns).

Means of polynomials in the coordinates are exact up to the degree `2 order − 1`. The number of points is `order` to the power of the dimension, so
the rule is for a few dimensions. Order 2 is similar to `sigma_points`.

The root of the covariance is symmetric. If the covariance has a symmetry that changes the order and the signs of the coordinates, such as the
multiplication of complex numbers by i, then the points have it too.

### map_unscented

    map_unscented(function, g; to = nothing, noise = nothing, center_weight = 0.0)

The image under a function of plain states, from `sigma_points`. The function needs no derivative.

### map_quadrature

    map_quadrature(function, g; to = nothing, noise = nothing, order = 5)

The image under a function of plain states, from `quadrature_points`.

### LinearPart

A function of an uncertain state as `move(mean, G δ + e)`, where e is not correlated with the coordinates δ.

`gain` is the matrix G, `distortion` is the covariance of e, and `covariance` is the one of the values, `G P G'` plus the one of e. See also
`linear_share`.

### linear_share

The part of the total variance that the linear function explains, between 0 and 1.

### best_linear_part

    best_linear_part(function, g; to = nothing, order = 5)

The linear function of the coordinates that is nearest to a function in the mean square, as a `LinearPart`.

For a memoryless amplifier with a Gaussian input, the matrix is Bussgang's gain, and the rest is the distortion. If the function commutes with the
phase of complex numbers and the input has no preferred phase, the matrix does so exactly.

## src/filtering/linear.jl

The linear Kalman filter and its smoother, with square roots.

### UpdateResult

What a measurement said about the state.

- `innovation`: the measured values minus their prediction.
- `normalized_innovation`: the innovation as independent numbers with variance 1.
- `log_likelihood`: the logarithm of the density of the measurement. Directions that were unknown before add no infinite constant.
- `is_accepted`: false if the outlier test rejected the measurement.
- `is_converged`: false if the iterated update did not converge.
- `weights`: with a robust loss, the weight of each group of numbers. A small weight belongs to a wrong measurement.

### normalized_innovation_squared

For a correct filter, a sample of the χ² distribution with `degrees_of_freedom(result)`.

### LinearKalmanFilter

    LinearKalmanFilter(mean, covariance; keep_history = true)

The Kalman filter for `x' = F x + c + w` and `z = H x + c + v`.

The covariances of the start and of the noises are a `Covariance`, a matrix, a vector of variances or one variance. They can be singular. A
start with unknown directions needs no large numbers: `unknown_covariance(n)`. A noise can also be a `NoiseEstimate`, which the filter then
improves with each measurement.

```jldoctest
julia> using NuGA.Filtering

julia> filter = LinearKalmanFilter([0.0, 0.0], unknown_covariance(2));

julia> for z in (0.0, 1.0, 2.0)
           predict!(filter, [1.0 1.0; 0.0 1.0])
           update!(filter, [z], [1.0 0.0], 0.01)
       end

julia> round.(filter.mean; digits = 9)
2-element Vector{Float64}:
 2.0
 1.0
```

### update_as_blade

The update of a linear filter with a measurement as a projection, as an `UpdateGeometry`. It does not change the filter.

## src/filtering/motors.jl

The Kalman filter for the pose of a moving body, as a versor of PGA or CGA.

### MotorMeasurements

    MotorMeasurements(states::MotorStates)

The ready measurements for a versor X that takes the coordinates of a body to those of the world.

The functions are `measured_points`, `measured_directions`, `measured_planes`, `measured_lines`,
`measured_spheres`, `points_on_planes`, `measured_camera_points`, `measured_camera_lines` and `measured_motor`. The option `seen_from` says where the sensor is: a sensor on the
`:body` measures known objects of the world, and a sensor in the `:world` measures known objects of the body. The objects are the columns of matrices or
vectors of vectors. `noise` is the covariance of the numbers of one object, or of all numbers, in the order of the description.
A robust loss gives each object its own weight.

### measured_planes

    measured_planes(measurements, normals, distances, measured_normals, measured_distances, noise; seen_from = :body)

The measured planes `n·x = δ` of known planes. The numbers of an object are the unit normal and δ.

### measured_lines

    measured_lines(measurements, points, directions, measured_points, measured_directions, noise; seen_from = :body)

The measured lines of known lines.

The numbers of an object are the vector from the measured line to the point of the known line, and the difference of the unit directions. The point should
be near the part of the line that the sensor sees.

### measured_spheres

    measured_spheres(measurements, centers, radii, measured_centers, measured_radii, noise; seen_from = :body)

The measured spheres of known spheres. The numbers of an object are the centre and the radius.

### points_on_planes

    points_on_planes(measurements, points, normals, distances, noise; points_of = :body)

Measured points that belong to known planes `n·x = δ`, such as the points of a laser scanner.

`points_of` is the frame of the points, and the planes belong to the other one. The number of an object is the distance from the plane, and `noise` is its
variance.

### measured_camera_points

    measured_camera_points(measurements, camera, points, measured, noise; seen_from = :body)

The image points of known points, seen by a camera.

`camera` is a `PGaProjectiveMap`, or its matrix P, and takes the coordinates of the sensor frame to the image. `noise` is the covariance of an image
point. Leave out points behind the camera, because P cannot tell them from the ones in front of it. NaN means that a number is missing.

### measured_camera_lines

    measured_camera_lines(measurements, camera, points, directions, measured_starts, measured_ends, noise; seen_from = :body)

The images of known lines of the three-dimensional space, seen by a camera.

A measured line is given by two of its points, such as the ends of a segment that a line detector found. They need not be the images of special points of
the known line. The numbers of an object are the distances of the two points from the image of the known line, and `noise` is their covariance.

### measured_motor

A measured pose with its own uncertainty, a `Gaussian` of `MotorStates`.

### predict_velocity!

    predict_velocity!(filter, velocity, time, noise = nothing; frame = :body)

A motion of a versor with a constant velocity: `X exp(t v + w)` for a velocity in the `:body`, `exp(t v + w) X` in the `:world`.

The state belongs to `MotorStates`. `velocity` has its coordinates, or is a `RigidVelocity`. `noise` is the covariance of w, the error of
the whole step.

### predict_motion!

    predict_motion!(filter, motion::Gaussian; frame = :body)

A measured motion M with its uncertainty: `X M` for a motion in the `:body`, `M X` in the `:world`.

    predict_motion!(filter, time; acceleration = 0.0)

One step of a filter for `SubspaceMotionStates`: the subspace turns along a geodesic, and its velocity is transported along it.

`acceleration` is the variance that each angular velocity gets in a unit of time from random accelerations.

## src/filtering/noise_estimation.jl

Estimation of the noise covariances from the measurements, while a filter runs or from recorded data.

### NoiseEstimate

    NoiseEstimate(start; structure = :full, confidence = 1.0, memory = nothing)
    NoiseEstimate(dimension, variance; options...)

A noise covariance that a filter estimates. It takes the place of the covariance in the functions of the filters.

`start` is a first guess: a `Covariance`, a positive definite matrix or a vector of variances. `structure` says what can change:

- `:full`: the whole matrix,
- `:diagonal`: the variance of each coordinate, if the start is a diagonal matrix,
- `:scale`: one factor for the whole matrix,
- a group of `NuGA.Symmetry`: all matrices that commute with it, if the start commutes with it.

`confidence` is the number of samples that the guess is worth. `memory` is the number of measurements after which old ones are forgotten, for noise that
changes slowly. Without it, the noise is constant and all measurements count. Choose the start rather too large than too small, because the filter
recognises a noise that is too large faster.

The errors of n similar objects in one measurement, such as n markers, can share one estimate for a single object.

See also `noise_matrix`, `variance_deviations`, `through`, `fit_noise`.

```jldoctest
julia> using NuGA.Filtering

julia> r = NoiseEstimate(1, 1.0);

julia> filter = LinearKalmanFilter([0.0], unknown_covariance(1));

julia> for k in 1:400
           update!(filter, [isodd(k) ? 5.1 : 4.9], [1.0;;], r)
       end

julia> isapprox(noise_matrix(r)[1], 0.01; rtol = 0.05)
true
```

### noise_matrix

The present value of a `NoiseEstimate` as a matrix.

### variance_deviations

The standard deviation of the error of each variance on the diagonal of the `noise_matrix` of a `NoiseEstimate`.

### MappedNoise

    MappedNoise

The noise `G w` for a noise w with an estimated covariance, from `through`. The filters read the present value when they use it.

### through

    through(estimate::NoiseEstimate, matrix)

The covariance of `G w` for a noise w with this covariance, for example the noise of an acceleration that changes a velocity and a position. It remembers
the estimate.

### NoiseFit

The result of `fit_noise`.

- `log_likelihood`: the largest logarithm of the likelihood.
- `filter`: the filter with the final noise after all measurements, for example for `smooth`.
- `iterations`: the number of steps.
- `is_converged`: false if the steps ended before the likelihood was the largest one.

### fit_noise

    fit_noise(run, estimates; max_iterations = 50, tolerance = 1e-6)

Finds the noise with the largest likelihood for recorded data, and returns a `NoiseFit`.

`run()` makes a filter, gives it all the data, and returns it. The filter must use the `estimates`, a vector of `NoiseEstimate`, which hold the
result at the end. Their information is then the one of the data, and `variance_deviations` tells how well the data determine each variance.

For a linear filter, the derivatives are exact. For a nonlinear one, they leave out the change of the linearisation, so the result can differ from the
largest likelihood by a small part of its standard deviation. `tolerance` is the size of the last step in standard deviations.

## src/filtering/polyphase.jl

A Kalman filter for the sequences and harmonics of polyphase signals.

### PolyphaseComponent

    PolyphaseComponent(sequence, harmonic = 1.0, tone = 1)

One circle of a polyphase signal: `z e^{2πi k p / n}` in the phase p = 0 … n − 1, with a phasor z that turns at `harmonic · f`.

- `sequence`: the number k of the sequence. With the phase order abc of three phases, k = 0 is the zero sequence, k = 1 the negative and k = 2 the
  positive one, as in `NuGA.Symmetry.sequence_label`.
- `harmonic`: the frequency as a multiple of the frequency f of the tone.
- `tone`: the index of the frequency f, if the signal has several independent ones.

### PolyphaseEstimate

    PolyphaseEstimate

The components of a signal at one time, with their covariance, from a `PolyphaseTracker`.

The state `mean` has the numbers Re z and Im z of each component, after the frequencies if these are unknown. All phasors are peak values of one phase.
See `phasors`, `synchronous_phasors`, `amplitudes`, `amplitude_deviations`, `phasor_covariance`,
`tone_frequencies`, `frequency_deviations`, `phase_values` and `phase_phasors`.

### phasors

The complex phasor z of each component. The signal of the phase p is the sum of `Re(z e^{2πi k p / n})`.

### synchronous_phasors

The phasors in frames that turn at the given or first frequency of each component since the first sample. They are constant for a steady signal of
this frequency.

### amplitudes

The amplitude of each component.

### amplitude_deviations

The standard deviation of each amplitude, to first order. It is not useful for an amplitude that is not larger.

### phasor_covariance

The covariance of (Re z, Im z) for one component.

### tone_frequencies

The frequency of each tone.

### frequency_deviations

The standard deviation of each frequency, zero for known ones.

### phase_values

The values of all phases without the noise.

### phase_phasors

    phase_phasors(estimate; harmonic = 1.0, tone = 1)

The phasor of each phase at one frequency, and the covariance of (Re, Im) of these n numbers.

The phasors describe the ellipse of this frequency in the space of the phases, see `UncertainEllipse`.

### PolyphaseTracker

    PolyphaseTracker(sampling_rate, frequency, components = nothing; noise, amplitude_noise, phases = 3, frequency_deviation = nothing,
                     frequency_noise = 0.0, start = nothing, keep_history = true, loss = nothing, group_size = nothing)

Follows the phasors of chosen sequences and harmonics of a polyphase signal, sample by sample.

The phasors turn at known frequencies, and their amplitude and phase change slowly by random steps. If the frequencies are known, this is a linear
filter, and its result is the best estimate. Otherwise the frequencies belong to the state. The tracker then solves the problem again from the start
after 4, 8, 16, … samples, until the errors are so small that the model is almost linear.

- `frequency`: the frequency of the only tone, or a vector with one for each tone. Tones that are closer than the resolution of a Fourier transform can
  be separated, if the number of components is right.
- `components`: a list of `PolyphaseComponent` or tuples (sequence, harmonic, tone). The default has all sequences at the fundamental.
- `noise`: the covariance of one sample of all phases, or one variance.
- `amplitude_noise`: how fast the phasors change, as the variance that Re z and Im z get in one second. It is one number or one for each component. A
  small value gives a smooth result, and a large one follows sudden changes. If it is not known, choose the value with the largest `log_likelihood`.
- `frequency_deviation`: the standard deviation of the first frequencies, or `nothing` if they are known. `frequency_noise` is the variance that they
  get in one second.
- `start`: the first phasors as a tuple of their complex values and a covariance. Without it they are unknown.
- `loss`: a `RobustLoss`, which gives wrong samples a small weight. `group_size = 1` gives each phase its own weight, and without it a sample has
  one weight for all phases.

`noise` and `amplitude_noise` can be a `NoiseEstimate`. If the frequencies are unknown, the estimates change only in `fit_noise`.

Use `update!(tracker, sample; gate)` or `track!`, then `estimate` or `smooth`.

```jldoctest
julia> using NuGA.Filtering

julia> tracker = PolyphaseTracker(1000.0, 50.0; noise = 1e-4, amplitude_noise = 1e-3);

julia> for t in 0:19
           update!(tracker, [2cos(2pi * (0.05t - p / 3)) for p in 0:2])
       end

julia> round.(amplitudes(estimate(tracker)); digits = 6)
3-element Vector{Float64}:
 0.0
 0.0
 2.0
```

### track!

    track!(tracker, samples; gate = nothing)

Uses many samples, the rows of a matrix, and returns the estimate after each of them.

## src/filtering/pose_symmetry.jl

The symmetry that a set of markers gives to the error of a measured pose.

### marker_symmetries

    marker_symmetries(markers, kinds = nothing; tolerance = 1e-9)

The orthogonal matrices, also with reflections, that map a set of points to itself.

`markers` is a list of vectors. The matrices leave the origin where it is, so subtract the centre of the points first. `kinds` are labels, and only points
with the same label can change places. `tolerance` is relative to the largest distance from the origin.

If the points do not span the space, the matrices also act on the directions that are orthogonal to all points. There, the result contains the signed
permutations of an orthonormal basis, which have the same invariant matrices as all rotations.

### PoseSymmetry

    PoseSymmetry(states::MotorStates, markers, kinds = nothing; tolerance = 1e-9)

The symmetry of the error of a pose that is measured with a set of points.

An isometry that maps the set of points to itself acts on the velocities of the body. If the errors of the points are equal in all directions, then the
information of the measurement commutes with this action. So entries of the covariance are zero, and others are equal, for every size of the errors and
every pose.

For a pose with the error on the body side, `markers` are points of the body in its own coordinates, which a fixed sensor measures. For the world side,
they are fixed points in the coordinates of the world, which a sensor on the body measures. `kinds` are labels. Give points with different variances
different labels.

- `center`: the fixed point of the symmetries: the mean of the markers, or the origin for a group without translations.
- `rotations`: the orthogonal matrices that map the markers to themselves.
- `to_center`: the matrix of the change of coordinates to the velocity of the point `center`.
- `modes`: the `ModeDecomposition` of the coordinates at the centre.
- `pattern`: true for the entries of a covariance at the centre that can be different from zero.

See `center_covariance`, `defect` and `average`.

### center_covariance

The covariance of the coordinates at the centre of the markers.

## src/filtering/riccati.jl

Covariances as blades, for the analysis of linear filters.

### covariance_blade

    covariance_blade(covariance)

The blade of the vectors `(P y, y)` in the Euclidean space with 2n dimensions. `covariance` is a `Covariance`, also with unknown directions,
or a matrix.

### covariance_of_blade

The covariance of a blade, the inverse of `covariance_blade`.

### covariance_distance

    covariance_distance(first, second)

The invariant distance `√Σ log² λ` of two covariances, with the eigenvalues λ of `P₁⁻¹ P₂`.

It does not depend on the coordinates of the state. No step of a filter makes it larger. It is infinite if one of them is singular or has unknown
directions.

### SteadyState

The covariances of a filter after a long time.

- `prediction`: the covariance before a measurement. It solves the discrete algebraic Riccati equation.
- `estimate`: the covariance after a measurement.
- `gain`: the matrix K with `x̂ + K (z - H x̂)` as the estimate.
- `closed_loop`: the matrix `F (1 - K H)` of the prediction error. The filter forgets its start if all eigenvalues are inside the unit circle.
- `is_stable`: true if the filter forgets its start.

### FilterStep

    FilterStep(matrix, noise, measurement_matrix = nothing, measurement_noise = nothing)

A measurement and then a step in time as a linear relation between the blades of covariances.

The system is `x' = F x + w` and `z = H x + v`. `noise` and `measurement_noise` are the covariances of w and v. Singular matrices are allowed. The
functions `apply_steps` and `steady_state` are for analysis. To run a filter, use `LinearKalmanFilter`.

### apply_steps

    apply_steps(step, blade, count = 1)

The blade of the covariance after `count` steps. The number of operations grows like the logarithm of `count`.

### steady_state

    steady_state(step::FilterStep)

The covariances after a long time from an unknown start, as a `SteadyState`.

The relation of a step is doubled until the number of steps has no influence any more. No matrix is inverted, so the method also works for a singular
F and for exact measurements. Directions that no measurement shows stay unknown if they do not decay.

The covariances and the gain after a long time, in the frame.

### ObservabilityResult

The test of a linear system with principal angles.

- `angles`: the principal angles between the blade of the state and the blade of an unknown or an exact state, in growing order. A zero angle
  belongs to a missing direction.
- `missing_directions`: the blade of the directions that are missing, or `nothing`.

### is_complete

True if no direction is missing.

### observability

    observability(matrix, measurement_matrix; tolerance = 1e-10)

The directions of a state that no measurement shows, as an `ObservabilityResult`.

n measurements with errors of variance 1 and without process noise turn the blade of an unknown first state by the angles of the result. The missing
directions are the first states that make no difference to any measurement. The angles depend on the units.

### reachability

    reachability(matrix, noise_matrix; tolerance = 1e-10)

The directions of a state that the noise `G w` never moves, as an `ObservabilityResult`.

n steps with the noise turn the blade of an exact state by the angles of the result. The missing directions are orthogonal to all states that the
noise can reach from zero.

## src/filtering/robust.jl

Robust loss functions: updates that wrong measurements cannot spoil.

### RobustLoss

    RobustLoss

A distribution of the measurement errors with heavier tails than the normal one: `HuberLoss` or `StudentTLoss`.

The numbers of a measurement form groups, such as the coordinates of one point. For a group of m numbers with the residual v and the noise R,
`s = v' R⁻¹ v` is the squared distance in standard deviations. The update looks for the state with the largest probability, and it uses R/w instead of
R, with a weight w(s) that is small for a distant group. A gate keeps or drops a measurement. A loss lowers its influence gradually.

A loss of your own needs the methods `loss_weight`, `loss_cost` and `loss_log_density`, and can have
`loss_mean_share`.

### loss_weight

    loss_weight(loss, square, size)

The weight w(s) of a group with `size` numbers.

### loss_cost

    loss_cost(loss, square, size)

The loss ρ(s), which is s for normal errors. Its derivative is the weight.

### loss_log_density

    loss_log_density(loss, square, size)

The logarithm of the density of the residual in units of its standard deviations.

### loss_mean_share

    loss_mean_share(loss, size)

The mean of `w s / m` for errors that agree with R. The estimation of R divides by it.

### HuberLoss

    HuberLoss(threshold = nothing)

Normal errors up to a distance of `threshold` standard deviations. A more distant group pulls with a constant force.

There is one best state for a linear model. Without a threshold, 17.9 % of the correct groups are beyond it. For a single number, this is the common
threshold 1.345, which loses 5 % of the accuracy if all errors are normal.

### StudentTLoss

    StudentTLoss(degrees_of_freedom = 4)

Errors with Student's t distribution. A very distant group has almost no influence.

`degrees_of_freedom` is small for heavy tails, and the distribution is the normal one if it is infinite. R is the scale matrix of the distribution. The
covariance of the errors is larger by the factor ν / (ν − 2). There can be more than one best state, and the update finds the one near the prediction.

## src/filtering/rotating_frame.jl

Filters for systems that are constant in a turning frame.

### frame_rotation

    frame_rotation(angle, copies = 1)

The rotation of `[real(z); imag(z)]` by `e^{iφ}` for `copies` complex numbers, such as space vectors in a dq frame.

### complex_structure

The matrix of the multiplication by i on `[real(z); imag(z)]`.

### RotatingFrameFilter

    RotatingFrameFilter(mean, covariance, matrix, noise, measurement_matrix, measurement_noise, rotation, measurement_rotation;
                        uses_steady_gain = false, keep_history = true)

A Kalman filter for a system whose matrices are constant in a frame that turns by the same rotation in each step.

In the frame, `x' = F x + c + w` and `z = H x + v` with constant matrices. The state in the frame that stands still is `Tᵏ x` and the measurement is
`Tₘᵏ z` in the step k. `rotation` and `measurement_rotation` are the orthogonal matrices T and Tₘ, for example from `frame_rotation`. The
filter works in the frame, so it needs no matrices that depend on time, and it has a steady state even if the system seen from outside has none.

With `uses_steady_gain` the filter has the gain of the steady state from the beginning. Then only the mean changes, which is as cheap as a fixed
controller, but the start is not optimal.

Use `predict!(filter; offset)` and `update!(filter, measured; gate)`. `estimate` and `smooth` give the results in the frame that
stands still, and `frame_estimate` in the turning frame.

### frame_estimate

The estimate in the turning frame.

### frame

The rotation from the turning frame to the one that stands still, at the present step.

### mirror_parts

    mirror_parts(covariance, structure = complex_structure(n))

The complex-linear part and the mirror part of a covariance in a turning frame (Theorem 5).

`structure` is the matrix of the multiplication by i. If the frame turns by `e^{iφ}` in each step, the first part is the mean covariance in the frame
that stands still. The mirror part turns there twice as fast as the frame. It is zero if a complex filter is enough.

## src/filtering/spectral.jl

Filters as functions of the frequency: Wiener filters, and the responses of steady Kalman filters and smoothers.

### WienerFilter

    WienerFilter

The best linear filter for a periodic signal in noise, if both have known spectra, from `wiener_filter`.

- `operator`: the filter as a `ConvolutionOperator`. It has the symmetry that both spectra have.
- `error_spectrum`: the spectrum of the error, a `T × N × N` array.

See also `error_covariance`.

### error_covariance

The covariance of the error at one time.

### wiener_filter

    wiener_filter(signal_spectrum, noise_spectrum)

The filter `S (S + N)⁻¹` for each frequency, which gives the least mean squared error for the signal, as a `WienerFilter`.

The spectra are `T × N × N` arrays. The entry m + 1 is the DFT `Σ R(s) e^{−2πi m s / T}` of the covariance `R(s) = E[x(t + s) x(t)']`. For a balanced
signal, the filter multiplies each cell (sequence, harmonic) by one number between 0 and 1.

### state_space_spectrum

    state_space_spectrum(matrix, noise, T, measurement_matrix = I)

The spectrum of the signal `H x` of a stable system `x' = F x + w` at the frequencies m / T, a `T × N × N` array.

### SteadyResponse

    SteadyResponse(step::FilterStep)

The transfer matrices of a filter in its steady state: `filter_response`, `prediction_response` and `smoother_response`.

The frequencies are angles in radians for each step. The input is the measurement z, and the output is the state.

### filter_response

From z to the estimate that uses the measurements up to the same time, for one angle.

### prediction_response

From z to the estimate of the state that uses the measurements before its time, for one angle.

### smoother_response

From z to the estimate that uses all measurements before and after, for one angle. For a stable F it is the Wiener filter.

### mode_blocks

    mode_blocks(steady_response, response, modes)

The blocks of `T H`, the response of the estimate to the true state, for each mode of a symmetry of the system.

`response` is a result of `filter_response`, `prediction_response` or `smoother_response`. The block of a mode maps its
`mode_coordinates` of the oscillating state to the ones of the estimate. Positive and negative frequencies together describe a complex mode, as
positive and negative sequences do.

## src/filtering/states.jl

The kinds of states that a filter can estimate.

### StateSpace

    StateSpace

States with coordinates for their small changes. The covariance of a `Gaussian` belongs to these coordinates.

- `VectorStates`: the change is added.
- `VersorStates`: the change is the exponential of a bivector, on the body side `X exp(δ)` or the world side `exp(δ) X`.
  `MotorStates` are the versors of PGA and CGA that move points.
- `SubspaceStates`: the change is a geodesic, with a tangent bivector as direction.
- `SubspaceMotionStates`: a subspace together with its velocity.
- `ProductStates`: several states together.

A new kind of state needs methods for `dimension`, `move`, `difference`, `NuGA.Filtering.with_rates`,
`NuGA.Filtering.read_rates`, `NuGA.Filtering.move_derivative` and `NuGA.Filtering.start_derivative`.

### difference

    difference(states, x, y)

The coordinates of the change from x to y. An error if it is not unique.

### VectorStates

    VectorStates(dimension)

Vectors, whose changes are added.

### NumbersWithRates

    NumbersWithRates(value, rates)

The numbers of a function and their derivative matrix, with one row for each number and one column for each direction.

## src/filtering/subspace_states.jl

States that are subspaces, or subspaces with a velocity.

### SubspaceStates

    SubspaceStates(space, dimension)

Subspaces of one dimension in a space with a positive definite metric.

A change is a tangent bivector. Its coordinates are the angles from each vector of an orthonormal basis of the subspace to each vector of an orthonormal
basis of the complement. The bases belong to the blade object, so two covariances can be compared only for the same blade. See
`change_bivector`, `change_coordinates` and `aligned`.

### change_bivector

The tangent bivector at a blade with these coordinates.

The bivector `Σ δₖ Gₖ` of a change.

### change_coordinates

The coordinates of the tangent part of a bivector at a blade.

The numbers δ with `Σ δₖ Gₖ` equal to a bivector.

### aligned

The blade, or the blade with rates, with the orientation of a reference blade.

### SubspaceMotionStates

    SubspaceMotionStates(space, dimension)

A subspace and the velocity with which it turns, as a pair of a blade and a tangent bivector.

Both parts of a change have the coordinates of `SubspaceStates`. The velocity follows the subspace by parallel transport.

### ProductStates

    ProductStates(parts...)

Several states together, as a tuple.

## src/filtering/symmetric.jl

Linear filters for systems with a symmetry.

### average_covariance

    average_covariance(covariance, group)

The mean of `g P g'` over a group, the nearest covariance that has the symmetry.

### invariant_subspaces

Orthonormal bases of subspaces that every matrix commuting with the group maps to themselves. Together they span the space, and they are as small as
possible.

### ModeSteadyState

The steady state of the filter of one mode. The blocks are the ones of `block`.

### SymmetricSteadyState

The steady state of a filter with a symmetry, from `symmetric_steady_state`. The covariances, K H and `closed_loop = F (1 − K H)` belong to
the operator class. `modes` has a `ModeSteadyState` for each mode.

### symmetric_steady_state

    symmetric_steady_state(group, matrix, noise, measurement_matrix, measurement_noise; tolerance = 1e-9)

The result of `steady_state` for a system with a symmetry, with one small problem for each mode.

The arguments are the ones of `FilterStep`. It is an error if they do not have the symmetry.

### SymmetricKalmanFilter

    SymmetricKalmanFilter(group, mean, covariance; keep_history = true, tolerance = 1e-9)

The `LinearKalmanFilter` of a system with a symmetry, as one small filter for each mode. `predict!`, `update!`,
`estimate` and `smooth` work in the same way. The properties `mean` and `covariance` belong to the whole state.

`group` is a `SymmetryGroup` or a `ModeDecomposition` that acts on the state by orthogonal matrices. The start, F and the process
noise must commute with it, and so must `H' R⁻¹ H` for each measurement. It is an error if they do not. The result is the one of the full filter.

The matrices are checked and split once. As long as the next step has the same matrices, only the small filters have to work.

### mode_covariances

The covariance of the `mode_coordinates` of each mode, complex if the mode is not of real type.

### small_filters

Copies of the small filters of a `SymmetricKalmanFilter` in real coordinates, one `LinearKalmanFilter` for each repetition of each
mode. They have no history. `real_bases` of each mode has the coordinates.

## src/filtering/tracking.jl

Filters for moving subspaces and for circles and spheres.

### SubspaceMeasurements

    SubspaceMeasurements(states)

The ready measurements for a subspace, alone or with its velocity: `measured_subspace` and `measured_vectors`.

### measured_subspace

    measured_subspace(measurements, blade, noise)
    measured_subspace(measurements, gaussian)

A measured subspace: a `Gaussian` of `SubspaceStates`, or a blade with the covariance of its angles. The orientation of the blade does not
count.

### measured_vectors

    measured_vectors(measurements, vectors, variance)

Measured vectors that belong to the subspace.

`variance` is the variance of the error of a vector along every unit direction of the space. The part of a vector along the subspace says nothing about it,
so only the part across it is used. There is no unscented update.

### Round

    Round(center, direction, radius)

A sphere, a circle or a pair of points: the sphere around a centre in a plane of any dimension.

`direction` is the subspace of the directions of the plane, or nothing for a sphere of the whole space. The parts of a round object with rates are a
`VectorTangent`, a `SubspaceTangent` and a `ScalarJet`.

### RoundStates

    RoundStates(model, direction_dimension)

The round objects of a conformal space.

`direction_dimension` is the dimension of the plane of the object: 2 for a circle, 3 for a sphere of the space with three dimensions. The coordinates of a
change are the change of the centre, the angles of the direction as in `SubspaceStates`, and the change of the logarithm of the radius. The states
are `Round` objects. `decode_round_state` makes one from a blade.

### decode_round_state

The `Round` object of an outer-product blade of a conformal space.

### RoundMeasurements

    RoundMeasurements(states)

The ready measurements for a round object: `measured_round` and `measured_round_points`.

### measured_round

A measured round object, a `Gaussian` of `RoundStates`. The orientation of its direction does not count.

### measured_round_points

    measured_round_points(measurements, points, variance)

Measured points of a round object.

`variance` is the variance of the error of a point along every unit direction. The numbers of a point are its distance from the plane and the difference of
its distance from the centre and the radius. The place of the point along the object is not used. There is no unscented update for circles.

### predict_round_motion!

    predict_round_motion!(filter, motion::Gaussian; noise = nothing)

A round object moves with a rigid motion or a similarity with an uncertainty, a versor of PGA or CGA.

`noise` is the covariance of more changes of the object, in the coordinates of `RoundStates`.

## src/filtering/update_geometry.jl

The update of the linear filter as a projection of vectors.

### UpdateGeometry

    UpdateGeometry(mean, covariance, measured, matrix, noise)

A linear measurement as vectors and a blade of a Euclidean space.

Each random number of the problem with variance 1 is an axis of `space`: first those of the state, then those of the noise. A random variable with
mean 0 is a vector, and the covariance of two variables is their inner product. The measured variables span `measurement_blade`. The best estimate
of the state is the projection on this blade, the error of the estimate is the rejection, and the weight of the blade is the root of the determinant
of the innovation covariance.

This view is for teaching and for checks. `LinearKalmanFilter` gives the same numbers. The rows of `state_vectors` and
`measurement_vectors` are the vectors. See also `data_vector` and `error_vectors`.

### data_vector

The vector y of the measurement blade whose inner products with the measurement vectors are the innovations. It has the most probable values of all
random numbers, and `|y|²` is the normalised innovation squared.

### error_vectors

The rejections of the state vectors from the measurement blade, as rows. Their inner products are the updated covariance.

## src/filtering/versor_states.jl

States that are versors of a space.

### VersorStates

    VersorStates(space, generators = nothing; side = :body)

The versors that are products of exponentials of some bivectors.

`generators` is a list of bivectors or coefficient matrices. Their commutators must be combinations of them. Without a list, all bivectors of the space
are generators. The error of a versor X̂ acts on the `side` `:body`, `X = X̂ exp(δ)`, or `:world`, `X = exp(δ) X̂`.

See also `change_bivector`, `change_coordinates`, `change_versor`, `adjoint_matrix`,
`commutator_matrix` and `with_side`.

### with_side

    with_side(states, side)
    with_side(gaussian, side)

The same versors with the error on the side `:body` or `:world`. For a `Gaussian`, the conversion of the covariance is exact.

### change_versor

The versor `exp(Σ δₖ Gₖ)` of a change.

### versor_change

The coordinates of the logarithm of a versor, the inverse of `change_versor`. `size` is the size of the numbers in its factors.

### adjoint_matrix

The matrix of `B -> X B X⁻¹` on the coordinates.

### commutator_matrix

The matrix of `B -> [δ, B]` on the coordinates.

### MotorStates

    MotorStates(model, group = :rigid; side = :body)

The transformations of a group as versors of PGA or CGA.

`model` is a `PGaGeometricSpace` for `:translation`, `:rotation` and `:rigid`, or a conformal space, which has the group `:similarity` too. The
coordinates of a change are a velocity: first the vector a, then the entries (j, i) of Ω for the pairs i < j in the order (1,2), (1,3), …, (2,3), …,
and then λ for similarities. A point y moves with `a + Ω y + λ y`.

`decode_motion``(model, versor)` and `motion_versor` convert between versors and motions `x -> s R x + t`. See also
`change_of`, `covariance_of` and `velocity_of`.

### change_of

    change_of(states; linear = zeros(n), angular = zeros(n, n), scale = 0.0)

The coordinates of a velocity of `MotorStates`. `angular` is a skew-symmetric matrix, or the vector ω in three dimensions.

### velocity_of

The `RigidVelocity` with these coordinates of `MotorStates`.

## Other names

- `degrees_of_freedom` = `degrees_of_freedom`
