# The Kalman filter for the pose of a moving body, as a versor of PGA or CGA.

# Points or vectors as the columns of a matrix with n rows
object_columns(x::AbstractMatrix, n) = Base.size(x, 1) == n ? Matrix{Float64}(x) : throw(ArgumentError("expected $n numbers for each object"))
object_columns(x::AbstractVector{<:Real}, n) = object_columns(reshape(x, :, 1), n)
object_columns(x::AbstractVector, n) = object_columns(reduce(hcat, x), n)
function unit_columns(x, n)
    x = object_columns(x, n)
    size = [norm(c) for c in eachcol(x)]
    any(iszero, size) && throw(ArgumentError("a direction must not be zero"))
    return x ./ size'
end
checked_frame(frame) = frame in (:body, :world) ? frame : throw(ArgumentError("the frame is :body or :world"))
# The covariance of all numbers from the one of the numbers of one object, or of all
function noise_of_objects(noise, numbers::Integer, count::Integer)
    if noise isa EstimatedNoise
        n = dimension(noise)
        return covariance(noise, numbers % n == 0 || n == numbers * count ? numbers * count : numbers)
    end
    size = noise isa Covariance ? dimension(noise) : noise isa Union{Number,Nothing} ? 0 : Base.size(noise, 1)
    size == numbers * count && count != 1 && return covariance(noise, size)
    return join_covariances(fill(covariance(noise, numbers), count)...)
end

# A motion x -> s R x + t with the velocity field of the moved points in each direction. The field is nothing for a plain motion.
struct MovingFrame
    r::Matrix{Float64}
    t::Vector{Float64}
    s::Float64
    field::Union{Nothing,Vector{RigidVelocity}}
end
function moving_frame(states::MotorStates, x, frame::Symbol)
    versor, rates = read_rates(states, x)
    m = decode_motion(states.model, versor)
    r, t, s = m.rotation, m.translation, m.scaling_factor
    fields = if rates === nothing
        nothing
    else
        is_body(states) && (rates = adjoint_matrix(states, versor) * rates)
        [velocity_of(states, d) for d in eachcol(rates)]
    end
    frame === :world && return MovingFrame(r, t, s, fields)
    # The velocity field of the inverse map
    back = fields === nothing ? nothing : [RigidVelocity(-(r' * at(f, t)) / s, -(r' * f.angular * r), -f.scale) for f in fields]
    return MovingFrame(r', -(r' * t) / s, 1 / s, back)
end
at(f::RigidVelocity, y) = f.linear .+ f.angular * y .+ f.scale * y
# Moved points or directions, one in each column, and their rates
moved_points(m::MovingFrame, x) = (y = m.s * m.r * x .+ m.t; (y, m.field === nothing ? nothing : [at(f, y) for f in m.field]))
moved_directions(m::MovingFrame, d) = (y = m.r * d; (y, m.field === nothing ? nothing : [f.angular * y for f in m.field]))
column_dots(a, b) = [dot(x, y) for (x, y) in zip(eachcol(a), eachcol(b))]
stacked(a, b) = [a; b isa AbstractVector ? b' : b]

"""
    MotorMeasurements(states::MotorStates)

The ready measurements for a versor X that takes the coordinates of a body to those of the world.

The functions are [`measured_points`](@ref), [`measured_directions`](@ref), [`measured_planes`](@ref), [`measured_lines`](@ref),
[`measured_spheres`](@ref), [`points_on_planes`](@ref), [`measured_camera_points`](@ref), [`measured_camera_lines`](@ref) and [`measured_motor`](@ref). The option `seen_from` says where the sensor is: a sensor on the
`:body` measures known objects of the world, and a sensor in the `:world` measures known objects of the body. The objects are the columns of matrices or
vectors of vectors. `noise` is the covariance of the numbers of one object, or of all numbers, in the order of the description.
A robust loss gives each object its own weight.
"""
struct MotorMeasurements{S<:MotorStates}
    states::S
end
MotorMeasurements(f::KalmanFilter) = MotorMeasurements(f.estimate.states)
object_dimension(m::MotorMeasurements) = Geometry.dimensions(m.states.model)

# build(frame) returns the numbers as a matrix with one column for each object, and their rates
function object_measurement(build, m::MotorMeasurements, value, noise, frame::Symbol, has_side::Bool = true)
    checked_frame(frame)
    function f(x)
        y, dy = build(moving_frame(m.states, x, frame))
        return dy === nothing ? vec(y) : NumbersWithRates(vec(y), reduce(hcat, vec.(dy)))
    end
    side = !has_side ? nothing : frame === :body ? :world : :body
    return StateMeasurement(f, vec(value), noise_of_objects(noise, Base.size(value)...); invariant_side = side, group_size = Base.size(value, 1))
end

"""
    measured_points(measurements, points, measured, noise; seen_from = :body)

The measured positions of known points. NaN means that a number is missing.
"""
function measured_points(m::MotorMeasurements, points, measured, noise; seen_from::Symbol = :body)
    n = object_dimension(m)
    x = object_columns(points, n)
    return object_measurement(k -> moved_points(k, x), m, object_columns(measured, n), noise, seen_from)
end
"""
    measured_directions(measurements, directions, measured, noise; seen_from = :body)

The measured directions of known directions, such as the vertical or a star. All are used as unit vectors, so for small errors `noise` is the variance of
the angle in radians.
"""
function measured_directions(m::MotorMeasurements, directions, measured, noise; seen_from::Symbol = :body)
    n = object_dimension(m)
    d = unit_columns(directions, n)
    return object_measurement(k -> moved_directions(k, d), m, unit_columns(measured, n), noise, seen_from)
end
"""
    measured_planes(measurements, normals, distances, measured_normals, measured_distances, noise; seen_from = :body)

The measured planes `n·x = δ` of known planes. The numbers of an object are the unit normal and δ.
"""
function measured_planes(m::MotorMeasurements, normals, distances, measured_normals, measured_distances, noise; seen_from::Symbol = :body)
    n = object_dimension(m)
    d, a = unit_planes(normals, distances, n)
    function build(k)
        y, dy = moved_directions(k, d)
        δ = k.s * a + y' * k.t
        dy === nothing && return stacked(y, δ), nothing
        # A plane moves along its normal with the velocity of its point δ n.
        foot = y .* δ'
        return stacked(y, δ), [stacked(g, column_dots(at(f, foot), y) + column_dots(g, foot)) for (f, g) in zip(k.field, dy)]
    end
    return object_measurement(build, m, stacked(unit_planes(measured_normals, measured_distances, n)...), noise, seen_from)
end
function unit_planes(normals, distances, n)
    x = object_columns(normals, n)
    return unit_columns(x, n), vec(collect(Float64, distances)) ./ [norm(c) for c in eachcol(x)]
end
"""
    measured_lines(measurements, points, directions, measured_points, measured_directions, noise; seen_from = :body)

The measured lines of known lines.

The numbers of an object are the vector from the measured line to the point of the known line, and the difference of the unit directions. The point should
be near the part of the line that the sensor sees.
"""
function measured_lines(m::MotorMeasurements, points, directions, found_points, found_directions, noise; seen_from::Symbol = :body)
    n = object_dimension(m)
    x, d, p, e = object_columns(points, n), unit_columns(directions, n), object_columns(found_points, n), unit_columns(found_directions, n)
    across(v) = v - e .* column_dots(v, e)'
    function build(k)
        (y, dy), (u, du) = moved_points(k, x), moved_directions(k, d)
        return stacked(across(y - p), u), dy === nothing ? nothing : [stacked(across(a), b) for (a, b) in zip(dy, du)]
    end
    return object_measurement(build, m, stacked(zero(p), e), noise, seen_from)
end
"""
    measured_spheres(measurements, centers, radii, measured_centers, measured_radii, noise; seen_from = :body)

The measured spheres of known spheres. The numbers of an object are the centre and the radius.
"""
function measured_spheres(m::MotorMeasurements, centers, radii, measured_centers, measured_radii, noise; seen_from::Symbol = :body)
    n = object_dimension(m)
    x, ρ = object_columns(centers, n), collect(Float64, radii)
    function build(k)
        y, dy = moved_points(k, x)
        q = k.s * ρ
        return stacked(y, q), dy === nothing ? nothing : [stacked(g, f.scale * q) for (f, g) in zip(k.field, dy)]
    end
    return object_measurement(build, m, stacked(object_columns(measured_centers, n), collect(Float64, measured_radii)), noise, seen_from)
end
"""
    points_on_planes(measurements, points, normals, distances, noise; points_of = :body)

Measured points that belong to known planes `n·x = δ`, such as the points of a laser scanner.

`points_of` is the frame of the points, and the planes belong to the other one. The number of an object is the distance from the plane, and `noise` is its
variance.
"""
function points_on_planes(m::MotorMeasurements, points, normals, distances, noise; points_of::Symbol = :body)
    n = object_dimension(m)
    x, (d, a) = object_columns(points, n), unit_planes(normals, distances, n)
    row(v) = Matrix(column_dots(v, d)')
    function build(k)
        y, dy = moved_points(k, x)
        return row(y) - a', dy === nothing ? nothing : row.(dy)
    end
    return object_measurement(build, m, zeros(1, Base.size(x, 2)), noise, checked_frame(points_of) === :body ? :world : :body, false)
end
camera_matrix(m::MotorMeasurements, camera::PGaProjectiveMap, image_dimensions = nothing) = camera_matrix(m, map_matrix(camera), image_dimensions)
function camera_matrix(m::MotorMeasurements, a::AbstractMatrix, image_dimensions = nothing)
    n = object_dimension(m)
    Base.size(a, 2) == n + 1 && Base.size(a, 1) >= 2 && image_dimensions in (nothing, Base.size(a, 1) - 1) ||
        throw(DimensionMismatch("expected a camera that maps the homogeneous coordinates of $n dimensions"))
    return Matrix{Float64}(a)
end
"""
    measured_camera_points(measurements, camera, points, measured, noise; seen_from = :body)

The image points of known points, seen by a camera.

`camera` is a [`PGaProjectiveMap`](@ref), or its matrix P, and takes the coordinates of the sensor frame to the image. `noise` is the covariance of an image
point. Leave out points behind the camera, because P cannot tell them from the ones in front of it. NaN means that a number is missing.
"""
function measured_camera_points(m::MotorMeasurements, camera, points, measured, noise; seen_from::Symbol = :body)
    x, p = object_columns(points, object_dimension(m)), camera_matrix(m, camera)
    function build(k)
        y, dy = moved_points(k, x)
        h = p[:, 1:end-1] * y .+ p[:, end]
        depth = h[end:end, :]
        any(iszero, depth) && throw(ArgumentError("a point has no image, because it is in the plane of the camera centre"))
        u = h[1:end-1, :] ./ depth
        dy === nothing && return u, nothing
        return u, [(d = p[:, 1:end-1] * v; (d[1:end-1, :] - u .* d[end:end, :]) ./ depth) for v in dy]
    end
    return object_measurement(build, m, object_columns(measured, Base.size(p, 1) - 1), noise, seen_from, false)
end
column_crosses(a, b) = reduce(hcat, [cross(x, y) for (x, y) in zip(eachcol(a), eachcol(b))])
"""
    measured_camera_lines(measurements, camera, points, directions, measured_starts, measured_ends, noise; seen_from = :body)

The images of known lines of the three-dimensional space, seen by a camera.

A measured line is given by two of its points, such as the ends of a segment that a line detector found. They need not be the images of special points of
the known line. The numbers of an object are the distances of the two points from the image of the known line, and `noise` is their covariance.
"""
function measured_camera_lines(m::MotorMeasurements, camera, points, directions, measured_starts, measured_ends, noise; seen_from::Symbol = :body)
    object_dimension(m) == 3 || throw(ArgumentError("measured_camera_lines needs three dimensions"))
    x, d, p = object_columns(points, 3), unit_columns(directions, 3), camera_matrix(m, camera, 2)
    ends = [(e = object_columns(e, 2); [e; ones(1, Base.size(e, 2))]) for e in (measured_starts, measured_ends)]
    linear = p[:, 1:3]
    both(line) = reduce(vcat, [column_dots(e, line)' for e in ends])
    function build(k)
        # The image of the blade x ∧ d of two homogeneous points is the outer product of their images.
        (y, dy), (v, dv) = moved_points(k, x), moved_directions(k, d)
        a, b = linear * y .+ p[:, 4], linear * v
        line = column_crosses(a, b)
        size = [hypot(l[1], l[2]) for l in eachcol(line)]'
        any(size .<= 1e-12 * [norm(s) * norm(t) for (s, t) in zip(eachcol(a), eachcol(b))]') &&
            throw(ArgumentError("a line has no image, because it goes through the camera centre or lies at infinity"))
        distances = both(line) ./ size
        dy === nothing && return distances, nothing
        return distances, map(zip(dy, dv)) do (g, h)
            rate = column_crosses(linear * g, b) + column_crosses(a, linear * h)
            both(rate) ./ size - column_dots(line[1:2, :], rate[1:2, :])' ./ size .^ 2 .* distances
        end
    end
    return object_measurement(build, m, zeros(2, Base.size(x, 2)), noise, seen_from, false)
end
"""A measured pose with its own uncertainty, a [`Gaussian`](@ref) of [`MotorStates`](@ref)."""
measured_motor(::MotorMeasurements, measured::Gaussian) = StateMeasurement(identity, measured)

"""
    predict_velocity!(filter, velocity, time, noise = nothing; frame = :body)

A motion of a versor with a constant velocity: `X exp(t v + w)` for a velocity in the `:body`, `exp(t v + w) X` in the `:world`.

The state belongs to [`MotorStates`](@ref). `velocity` has its coordinates, or is a [`RigidVelocity`](@ref). `noise` is the covariance of w, the error of
the whole step.
"""
function predict_velocity!(k::KalmanFilter, velocity, time::Real, noise = nothing; frame::Symbol = :body)
    s = motor_states(k)
    v = velocity isa RigidVelocity ? change_of(s; linear = velocity.linear, angular = velocity.angular, scale = velocity.scale) : velocity
    change = time * v
    a = commutator_matrix(s, change)
    q = propagate(covariance(noise, dimension(s)), phi(checked_frame(frame) === :body ? -a : a))
    return predict_step!(k, change_versor(s, change), q, frame, frame)
end
"""
    predict_motion!(filter, motion::Gaussian; frame = :body)

A measured motion M with its uncertainty: `X M` for a motion in the `:body`, `M X` in the `:world`.
"""
predict_motion!(k::KalmanFilter, motion::Gaussian{<:MotorStates}; frame::Symbol = :body) =
    predict_step!(k, motion.mean, motion.covariance, checked_frame(frame), motion.states.side)
motor_states(k::KalmanFilter) = k.estimate.states isa MotorStates ? k.estimate.states : throw(ArgumentError("the state must be a versor of MotorStates"))

function predict_step!(k::KalmanFilter, step, q::Covariance, frame::Symbol, side::Symbol)
    s = motor_states(k)
    one, back, ahead = eye(dimension(s)), adjoint_matrix(s, get_inverse(step)), adjoint_matrix(s, step)
    return predict_with!(k) do x
        if frame === :body
            y = compose(x, step)
            # A body-side error of the step is a body-side error of the result.
            p = side === :body ? q : propagate(q, back)
            return is_body(s) ? (y, back, p) : (y, one, propagate(p, adjoint_matrix(s, y)))
        end
        y = compose(step, x)
        p = side === :world ? q : propagate(q, ahead)
        return is_body(s) ? (y, one, propagate(p, adjoint_matrix(s, get_inverse(y)))) : (y, ahead, p)
    end
end
