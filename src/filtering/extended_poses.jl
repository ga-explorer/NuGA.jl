# Extended poses: a rotation and several vectors in one versor, and the filter for inertial sensors.

"""
    ExtendedPoseStates(count = 2; side = :body)

The versors of a rotation and `count` vectors, in the space with the signature (3, 0, count).

An extended pose has a rotation R from the body to the world and vectors of the world. By convention the first vector is a velocity and the second one is
a position. The others are landmarks. The matrices `[R T; 0 1]` with the vectors as the columns of T multiply as the versors do. The error of an inertial
navigation follows a linear equation in this group.

The coordinates of a change are the rotation vector ω and then one vector for each vector of the state. For an error on the body side all of them have
components along the axes of the body. See also [`encode_pose`](@ref), [`decode_pose`](@ref), [`inertial_step`](@ref) and [`InertialFilter`](@ref).
"""
struct ExtendedPoseStates{V<:VersorStates} <: AbstractVersorStates
    count::Int
    side::Symbol
    versors::V
end
function ExtendedPoseStates(count::Integer = 2; side::Symbol = :body)
    count >= 1 || throw(ArgumentError("an extended pose has at least one vector"))
    n, checked = 3 + count, checked_side(side)
    generator(i, j) = (b = zeros(n, n); b[i, j] = 1; b[j, i] = -1; b)
    generators = [generator(3, 2), generator(1, 3), generator(2, 1), (generator(i, 3 + k) for k in 1:count for i in 1:3)...]
    return ExtendedPoseStates(Int(count), checked, VersorStates(from_signature(3, 0, count), generators; side))
end
versor_group(s::ExtendedPoseStates) = s.versors
with_side(s::ExtendedPoseStates, side::Symbol) = ExtendedPoseStates(s.count, checked_side(side), s.versors)
# The coordinates of the vector with this index in a change
vector_range(s::ExtendedPoseStates, i::Integer) = 1 <= i <= s.count ? (3i+1:3i+3) : throw(BoundsError(1:s.count, i))
const hat = Geometry.cross_matrix

"""Independent errors of an [`ExtendedPoseStates`](@ref) with one standard deviation for the angle in radians and one for each vector."""
function covariance_of(s::ExtendedPoseStates, angular::Real, vectors::Real...)
    length(vectors) == s.count || throw(ArgumentError("expected $(s.count) deviations of vectors"))
    return covariance_from_deviations(repeat([Float64(angular); vectors...]; inner = 3))
end
"""
    encode_pose(states, rotation, vectors...)

The versor of a rotation matrix and the vectors of an [`ExtendedPoseStates`](@ref).
"""
function encode_pose(s::ExtendedPoseStates, rotation::AbstractMatrix, vectors...)
    Base.size(rotation) == (3, 3) && length(vectors) == s.count || throw(ArgumentError("expected a rotation matrix and $(s.count) vectors"))
    # The vectors are linear functions of the points, so their matrix is the inverse transpose of [R T; 0 1].
    m = [rotation zeros(3, s.count); -reduce(hcat, vectors)'*rotation eye(s.count)]
    return similitude_from_isometry_matrix(s.versors.space, m)
end
"""The rotation matrix of a versor of [`ExtendedPoseStates`](@ref), and a matrix with the vectors as columns."""
function decode_pose(s::ExtendedPoseStates, versor)
    m = isometry(versor)
    r = m[1:3, 1:3]
    return r, -r * m[4:end, 1:3]'
end
# The coordinates of the rates on the body side
function body_rates(s::ExtendedPoseStates, x)
    versor, rates = read_rates(s, x)
    return versor, rates === nothing || is_body(s) ? rates : adjoint_matrix(s, get_inverse(versor)) * rates
end

"""
    inertial_step(states, x, angular_velocity, acceleration, time, gravity, slopes = nothing)

The state after a time with a constant angular velocity and a constant measured acceleration, both in the body.

An acceleration sensor at rest measures the opposite of gravity. The result is exact. Returns the state, the derivative F by a change of x, and the
derivative G by the six numbers of the sensor. F does not depend on x for an error on the body side, and neither does the law `δ' = F δ` depend on the size
of δ.

`slopes` is the pair of the changes per second of the angular velocity and of the acceleration, for values that change linearly around their given means. The
first commutator of the Magnus expansion then corrects the result, and the error is of fifth order in the time. This is the coning and sculling correction of
inertial navigation. G keeps the slopes fixed, as for a bias.
"""
function inertial_step(s::ExtendedPoseStates, x, w, a, time::Real, g, slopes = nothing)
    s.count >= 2 || throw(ArgumentError("an inertial step needs a velocity and a position"))
    p, by_sensor = zeros(3), eye(9)[:, 1:6]
    if slopes !== nothing
        # The correction is t²/12 times the commutator of L with its slope.
        turn, shift = (time^2 / 12 * hat(v) for v in slopes)
        by_sensor[1:3, 1:3] -= turn
        by_sensor[4:6, 4:6] -= turn
        by_sensor[4:6, 1:3] -= shift
        w, a, p = w - turn * w, a - turn * a - shift * w, -time^2 / 12 * slopes[2]
    end
    # The step is the matrix exp(L). It has the block [1 t; 0 1] below, which moves the position with the velocity.
    step = zeros(5, 5)
    step[1:3, 1:3], step[1:3, 4], step[1:3, 5], step[4, 5] = hat(w), a, p, 1.0
    step = exp(time * step)
    r, t = decode_pose(s, x)
    t2 = copy(t)
    t2[:, 1] += r * step[1:3, 4] + time * g
    t2[:, 2] += r * step[1:3, 5] + time * t[:, 1] + 0.5time^2 * g
    turn = step[1:3, 1:3]
    y = encode_pose(s, r * turn, eachcol(t2)...)
    # The commutator with L on (ω, velocity, position)
    l = kron(eye(3), hat(w))
    l[4:6, 1:3], l[7:9, 1:3], l[7:9, 4:6] = hat(a), hat(p), -eye(3)
    e = exp([-time*l eye(9); zeros(9, 18)])
    f = block_diagonal([e[1:9, 1:9], (Matrix(turn') for _ in 3:s.count)...])
    b = [time * e[1:9, 10:18] * by_sensor; zeros(dimension(s) - 9, 6)]
    is_body(s) && return y, f, b
    up = adjoint_matrix(s, y)
    return y, up * f * adjoint_matrix(s, get_inverse(x)), up * b
end
"""An inertial step for [`predict_with!`](@ref). `noise` is the covariance of the six measured numbers."""
function inertial_prediction(s::ExtendedPoseStates, w, a, time::Real, gravity, noise = nothing)
    q = covariance(noise, 6)
    return x -> ((y, f, b) = inertial_step(s, x, w, a, time, gravity); (y, f, propagate(q, b)))
end

"""
    ExtendedPoseMeasurements(states)

The ready measurements for an extended pose, alone or as the first part of [`ProductStates`](@ref).

The functions are [`measured_velocity`](@ref), [`measured_position`](@ref), [`measured_vector`](@ref), [`measured_points`](@ref),
[`measured_directions`](@ref), [`measured_landmarks`](@ref) and [`measured_pose`](@ref). `noise` is the covariance of the numbers of one object, or of all
numbers. A robust loss gives each object its own weight.
"""
struct ExtendedPoseMeasurements{S<:StateSpace,P<:ExtendedPoseStates}
    states::S
    poses::P
end
ExtendedPoseMeasurements(s::ExtendedPoseStates) = ExtendedPoseMeasurements(s, s)
ExtendedPoseMeasurements(s::ProductStates) = s.parts[1] isa ExtendedPoseStates ? ExtendedPoseMeasurements(s, s.parts[1]) :
                                             throw(ArgumentError("the state must be an extended pose"))
"""
    measured_pose(function, measurements, value, noise; invariant_side = nothing)

Measured numbers of an extended pose. `value` has one column for each object, or is a vector for one object.

`function(R, T)` returns the numbers and their derivative by the coordinates of a change on the body side: the rotation changes by `R [ω×]`, and a vector
by `R u`.
"""
function measured_pose(f, m::ExtendedPoseMeasurements, value, noise; invariant_side = nothing)
    z = value isa AbstractMatrix ? value : reshape(collect(Float64, value), :, 1)
    function evaluate(x)
        versor, rates = body_rates(m.poses, x isa Tuple ? x[1] : x)
        y, h = f(decode_pose(m.poses, versor)...)
        return rates === nothing ? vec(y) : NumbersWithRates(vec(y), h * rates)
    end
    return StateMeasurement(evaluate, vec(z), noise_of_objects(noise, Base.size(z)...); invariant_side, group_size = max(Base.size(z, 1), 1))
end
# Points or vectors of the world with the components of the body, Rᵀx, and the derivative. For each object, `parts` has pairs of a factor and the index of
# a vector: the sum of them moves with the state.
function seen_in_body(s::ExtendedPoseStates, r, x, parts)
    y = r' * x
    h = zeros(length(y), dimension(s))
    for k in axes(y, 2)
        rows = 3k-2:3k
        h[rows, 1:3] = hat(y[:, k])
        for (factor, i) in parts(k)
            h[rows, vector_range(s, i)] += factor * eye(3)
        end
    end
    return y, h
end
"""
    measured_vector(measurements, index, value, noise; offset = zeros(3))

A measured vector of an extended pose in the world: 1 is the velocity, 2 the position. `offset` is the place of the sensor in the body, such as the place
of a satellite antenna for a measured position.
"""
function measured_vector(m::ExtendedPoseMeasurements, index::Integer, value, noise; offset = zeros(3))
    block = vector_range(m.poses, index)
    return measured_pose(m, value, noise; invariant_side = :body) do r, t
        h = zeros(3, dimension(m.poses))
        h[:, 1:3], h[:, block] = -r * hat(offset), r
        t[:, index] + r * offset, h
    end
end
"""The measured velocity, with the components of the `:world` or of the `:body`: `measured_velocity(measurements, value, noise; seen_from = :world)`."""
function measured_velocity(m::ExtendedPoseMeasurements, value, noise; seen_from::Symbol = :world)
    checked_frame(seen_from) === :world && return measured_vector(m, 1, value, noise)
    return measured_pose((r, t) -> seen_in_body(m.poses, r, t[:, 1:1], _ -> ((1.0, 1),)), m, value, noise; invariant_side = :world)
end
"""The measured position in the world of a point of the body: `measured_position(measurements, value, noise; offset = zeros(3))`."""
measured_position(m::ExtendedPoseMeasurements, value, noise; offset = zeros(3)) = measured_vector(m, 2, value, noise; offset)
"""
    measured_points(measurements::ExtendedPoseMeasurements, points, measured, noise)

The positions of known points of the world as the body sees them.
"""
function measured_points(m::ExtendedPoseMeasurements, points, measured, noise)
    x = object_columns(points, 3)
    return measured_pose((r, t) -> seen_in_body(m.poses, r, x .- t[:, 2], _ -> ((-1.0, 2),)), m, object_columns(measured, 3), noise; invariant_side = :world)
end
"""
    measured_directions(measurements::ExtendedPoseMeasurements, directions, measured, noise)

Known directions of the world as the body sees them, such as the magnetic field. All are used as unit vectors.
"""
function measured_directions(m::ExtendedPoseMeasurements, directions, measured, noise)
    x = unit_columns(directions, 3)
    return measured_pose((r, t) -> seen_in_body(m.poses, r, x, _ -> ()), m, unit_columns(measured, 3), noise; invariant_side = :world)
end
"""
    measured_landmarks(measurements, indices, measured, noise)

The positions of landmarks of the state as the body sees them. The first landmark has the index 1.
"""
function measured_landmarks(m::ExtendedPoseMeasurements, indices, measured, noise)
    index = [i + 2 for i in indices]
    all(i -> 3 <= i <= m.poses.count, index) || throw(ArgumentError("there is no landmark with this index"))
    return measured_pose((r, t) -> seen_in_body(m.poses, r, t[:, index] .- t[:, 2], k -> ((1.0, index[k]), (-1.0, 2))), m, object_columns(measured, 3), noise;
        invariant_side = :world)
end

"""
    InertialFilter(rotation, velocity, position, covariance; biases = zeros(6), bias_covariance = nothing, gravity = [0, 0, -9.80665], options...)
    InertialFilter(start::Gaussian; gravity, options...)

The Kalman filter for a body with sensors for its angular velocity and its acceleration.

The state is an extended pose (velocity, position, landmarks) and the six biases of the sensor. `covariance` belongs to the nine coordinates of
[`ExtendedPoseStates`](@ref): the rotation, the velocity and the position, each with components along the axes of the body. The first three biases belong to
the angular velocity. A zero covariance of the biases means that they are known. The error on the body side follows a linear law exactly if the biases are
known. With unknown biases the law holds to first order. The options are those of [`KalmanFilter`](@ref).

With the option `coning_correction = true`, a step takes into account that the angular velocity and the acceleration change during the step. Their slopes come
from the difference to the step before, so this needs steps that follow each other without a gap.

The functions are [`predict_inertial!`](@ref), [`update!`](@ref), [`smooth`](@ref), [`add_landmark!`](@ref), [`add_known_landmark!`](@ref),
[`remove_landmark!`](@ref), [`pose_parts`](@ref) and [`state_vector`](@ref). [`ExtendedPoseMeasurements`](@ref)`(filter)` makes the measurements.
"""
struct InertialFilter
    filter::KalmanFilter
    gravity::Vector{Float64}
    coning_correction::Bool
    last_step::Vector{Tuple{Vector{Float64},Vector{Float64},Float64}}    # empty or one step
end
function InertialFilter(start::Gaussian; gravity = [0.0, 0.0, -9.80665], coning_correction = false, options...)
    s = start.states
    s isa ProductStates && length(s.parts) == 2 && s.parts[1] isa ExtendedPoseStates && s.parts[1].count >= 2 && is_body(s.parts[1]) && dimension(s.parts[2]) == 6 ||
        throw(ArgumentError("the state must be an extended pose with its error on the body side, and six biases"))
    return InertialFilter(KalmanFilter(start; options...), gravity, coning_correction, [])
end
function InertialFilter(rotation::AbstractMatrix, velocity, position, p; biases = zeros(6), bias_covariance = nothing, options...)
    s = ExtendedPoseStates(2)
    mean = (encode_pose(s, rotation, velocity, position), biases)
    return InertialFilter(Gaussian(ProductStates(s, VectorStates(6)), mean, join_covariances(covariance(p, 9), covariance(bias_covariance, 6))); options...)
end
estimate(f::InertialFilter) = estimate(f.filter)
update!(f::InertialFilter, m::StateMeasurement; options...) = update!(f.filter, m; options...)
smooth(f::InertialFilter; options...) = smooth(f.filter; options...)
learner_of(f::InertialFilter) = f.filter.noise_learner
density_of(f::InertialFilter) = f.filter.log_likelihood
poses(f::InertialFilter) = f.filter.estimate.states.parts[1]
ExtendedPoseMeasurements(f::InertialFilter) = ExtendedPoseMeasurements(f.filter.estimate.states)

"""
    pose_parts(filter::InertialFilter)
    pose_parts(gaussian)

The parts of the estimate as a named tuple `(rotation, velocity, position, landmarks, biases)`. The landmarks are the columns of a matrix.
"""
function pose_parts(g::Gaussian{<:ProductStates})
    r, t = decode_pose(g.states.parts[1], g.mean[1])
    return (rotation = r, velocity = t[:, 1], position = t[:, 2], landmarks = t[:, 3:end], biases = g.mean[2])
end
pose_parts(f::InertialFilter) = pose_parts(estimate(f))
"""One vector of an [`InertialFilter`](@ref) with its covariance in the world: 1 is the velocity, 2 the position, then come the landmarks."""
function state_vector(f::InertialFilter, index::Integer)
    g = estimate(f)
    r, t = decode_pose(poses(f), g.mean[1])
    return Gaussian(t[:, index], propagate(g.covariance[vector_range(poses(f), index)], r))
end

"""
    predict_inertial!(filter, angular_velocity, acceleration, time, noise = nothing, bias_noise = nothing)

A step with the measured angular velocity and acceleration of the body.

`noise` is the covariance of the six measured numbers, the means over the step. `bias_noise` is the covariance of the change of the biases in the step.
"""
function predict_inertial!(f::InertialFilter, w, a, time::Real, noise = nothing, bias_noise = nothing)
    q, change, s = covariance(noise, 6), covariance(bias_noise, 6), poses(f)
    slopes = nothing
    if f.coning_correction
        if !isempty(f.last_step)
            w0, a0, time0 = only(f.last_step)
            slopes = 2 / (time + time0) * (w - w0), 2 / (time + time0) * (a - a0)
            empty!(f.last_step)
        end
        push!(f.last_step, (copy(w), copy(a), time))
    end
    predict_with!(f.filter) do x
        y, m, b = inertial_step(s, x[1], w - x[2][1:3], a - x[2][4:6], time, f.gravity, slopes)
        (y, x[2]), [m -b; zeros(6, dimension(s)) eye(6)], join_covariances(propagate(q, b), change)
    end
    return f
end

"""
    add_landmark!(filter::InertialFilter, seen, noise)

Adds a landmark that the body sees at a place for the first time. Returns its index.

The smoother starts again here, because the state gets another dimension. `noise` can have unknown directions, such as the distance of a landmark that only
has a direction.
"""
function add_landmark!(f::InertialFilter, seen, noise)
    p = pose_parts(f)
    rows = zeros(3, dimension(f.filter.estimate.states))
    rows[:, 1:3], rows[:, vector_range(poses(f), 2)] = -hat(seen), eye(3)
    return add_vector!(f, p.position + p.rotation * seen, rows, covariance(noise, 3))
end
"""Adds a landmark with an independent estimate of its position in the world: `add_known_landmark!(filter, position, covariance)`. Returns its index."""
add_known_landmark!(f::InertialFilter, position, p = nothing) =
    add_vector!(f, position, zeros(3, dimension(f.filter.estimate.states)), propagate(covariance(p, 3), pose_parts(f).rotation'))
function add_vector!(f::InertialFilter, position, rows, noise::Covariance)
    g = estimate(f)
    n, m = dimension(poses(f)), dimension(g.states)
    one = eye(m)
    r, t = decode_pose(poses(f), g.mean[1])
    p = propagate(g.covariance, [one[1:n, :]; rows; one[n+1:end, :]]) + propagate(without_sources(noise), eye(m + 3)[:, n+1:n+3])
    replace_vectors!(f, r, [t position], p)
    return poses(f).count - 2
end
"""Removes a landmark. The later ones get the next lower index. The smoother starts again here."""
function remove_landmark!(f::InertialFilter, index::Integer)
    1 <= index <= poses(f).count - 2 || throw(ArgumentError("there is no landmark with this index"))
    g = estimate(f)
    r, t = decode_pose(poses(f), g.mean[1])
    gone = vector_range(poses(f), index + 2)
    replace_vectors!(f, r, t[:, setdiff(axes(t, 2), index + 2)], g.covariance[setdiff(1:dimension(g.states), gone)])
    return f
end
function replace_vectors!(f::InertialFilter, r, t, p)
    s, g = ExtendedPoseStates(Base.size(t, 2)), estimate(f)
    restart!(f.filter, Gaussian(ProductStates(s, g.states.parts[2]), (encode_pose(s, r, eachcol(t)...), g.mean[2]), p))
end
