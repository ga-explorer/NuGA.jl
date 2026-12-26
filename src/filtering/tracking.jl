# Filters for moving subspaces and for circles and spheres.

"""
    SubspaceMeasurements(states)

The ready measurements for a subspace, alone or with its velocity: [`measured_subspace`](@ref) and [`measured_vectors`](@ref).
"""
struct SubspaceMeasurements{S<:SubspaceStates}
    subspaces::S
end
SubspaceMeasurements(s::SubspaceMotionStates) = SubspaceMeasurements(s.subspaces)
SubspaceMeasurements(f::KalmanFilter) = SubspaceMeasurements(f.estimate.states)
subspace_part(x::Tuple) = x[1]
subspace_part(x) = x

"""
    measured_subspace(measurements, blade, noise)
    measured_subspace(measurements, gaussian)

A measured subspace: a [`Gaussian`](@ref) of [`SubspaceStates`](@ref), or a blade with the covariance of its angles. The orientation of the blade does not
count.
"""
measured_subspace(m::SubspaceMeasurements, measured::Gaussian) = StateMeasurement(x -> aligned(m.subspaces, subspace_part(x), measured.mean), measured)
measured_subspace(m::SubspaceMeasurements, blade, noise) = measured_subspace(m, Gaussian(m.subspaces, blade, noise))
"""
    measured_vectors(measurements, vectors, variance)

Measured vectors that belong to the subspace.

`variance` is the variance of the error of a vector along every unit direction of the space. The part of a vector along the subspace says nothing about it,
so only the part across it is used. There is no unscented update.
"""
function measured_vectors(m::SubspaceMeasurements, vectors, variance)
    s = m.subspaces
    v = object_columns(vectors, s.n)
    s.factor === nothing || (v = s.factor * v)
    function f(x)
        blade, rates = read_rates(s, subspace_part(x))
        q, across, _ = bases_of(s, blade)
        y = vec(across' * v)
        rates === nothing && return y
        # The complement turns against the subspace.
        inside = q' * v
        return NumbersWithRates(y, reduce(hcat, [-vec(from_coordinates(s, d) * inside) for d in eachcol(rates)]))
    end
    return StateMeasurement(f, zeros((s.n - s.k) * Base.size(v, 2)), variance; needs_rates = true, group_size = max(s.n - s.k, 1))
end
"""
    predict_motion!(filter, time; acceleration = 0.0)

One step of a filter for [`SubspaceMotionStates`](@ref): the subspace turns along a geodesic, and its velocity is transported along it.

`acceleration` is the variance that each angular velocity gets in a unit of time from random accelerations.
"""
function predict_motion!(k::KalmanFilter, time::Real; acceleration::Real = 0.0)
    s = k.estimate.states
    s isa SubspaceMotionStates || throw(ArgumentError("the state must be a subspace with its velocity"))
    time >= 0 && acceleration >= 0 || throw(ArgumentError("the time and the variance must not be negative"))
    # The covariance of the integral of white noise and of its second integral
    root = sqrt(acceleration * time) * [time/sqrt(3) 0; sqrt(3)/2 1/2]
    noise = Covariance(kron(root, eye(dimension(s.subspaces))))
    return predict!(k, ((blade, velocity),) -> (way = velocity * time; (geodesic_exponential(blade, way), parallel_transport(blade, way, velocity))), noise)
end

"""
    Round(center, direction, radius)

A sphere, a circle or a pair of points: the sphere around a centre in a plane of any dimension.

`direction` is the subspace of the directions of the plane, or nothing for a sphere of the whole space. The parts of a round object with rates are a
[`VectorTangent`](@ref), a [`SubspaceTangent`](@ref) and a [`ScalarJet`](@ref).
"""
struct Round{C,D,R}
    center::C
    direction::D
    radius::R
end

"""
    RoundStates(model, direction_dimension)

The round objects of a conformal space.

`direction_dimension` is the dimension of the plane of the object: 2 for a circle, 3 for a sphere of the space with three dimensions. The coordinates of a
change are the change of the centre, the angles of the direction as in [`SubspaceStates`](@ref), and the change of the logarithm of the radius. The states
are [`Round`](@ref) objects. [`decode_round_state`](@ref) makes one from a blade.
"""
struct RoundStates{G<:GeometricModel,P<:ProductStates} <: StateSpace
    model::G
    n::Int
    k::Int
    parts::P
end
function RoundStates(model::GeometricModel, k::Integer)
    model isa PGaGeometricSpace && throw(ArgumentError("round objects need a conformal space"))
    n = Geometry.dimensions(model)
    0 < k <= n || throw(ArgumentError("the direction must have a dimension between 1 and the dimension of the space"))
    parts = k == n ? (VectorStates(n), VectorStates(1)) : (VectorStates(n), SubspaceStates(EuclideanQuadraticSpace(n), k), VectorStates(1))
    return RoundStates(model, n, Int(k), ProductStates(parts...))
end
has_direction(s::RoundStates) = s.k < s.n
dimension(s::RoundStates) = dimension(s.parts)
# The coordinates of the direction in a change. It is empty for a sphere of the whole space.
direction_range(s::RoundStates) = s.n+1:dimension(s)-1
open_round(s::RoundStates, x::Round) = has_direction(s) ? (x.center, x.direction, [log(x.radius)]) : (x.center, [log(x.radius)])
close_round(s::RoundStates, parts) = Round(parts[1], has_direction(s) ? parts[2] : nothing, exp(parts[end][1]))
function check_state(s::RoundStates, x::Round)
    x.radius > 0 || throw(ArgumentError("the radius must be positive"))
    return close_round(s, check_state(s.parts, open_round(s, Round(collect(Float64, x.center), x.direction, Float64(x.radius)))))
end
move(s::RoundStates, x::Round, change) = close_round(s, move(s.parts, open_round(s, x), change))
difference(s::RoundStates, x::Round, y::Round) = difference(s.parts, open_round(s, x), open_round(s, y))
function with_rates(s::RoundStates, x::Round, rates)
    parts = with_rates(s.parts, open_round(s, x), rates)
    return Round(parts[1], has_direction(s) ? parts[2] : nothing, scalar_from_rates(x.radius, x.radius * rates[end, :]))
end
function read_rates(s::RoundStates, x::Round)
    logarithm = log(x.radius)
    parts, rates = read_rates(s.parts, has_direction(s) ? (x.center, x.direction, logarithm) : (x.center, logarithm))
    return close_round(s, parts), rates
end
move_derivative(s::RoundStates, x, change) = move_derivative(s.parts, open_round(s, x), change)
move_derivative_at(s::RoundStates, x, change, stop) = move_derivative_at(s.parts, open_round(s, x), change, open_round(s, stop))
start_derivative(s::RoundStates, x, change) = start_derivative(s.parts, open_round(s, x), change)
# Orthonormal bases of the direction and of its complement
frame_of(s::RoundStates, x::Round) = has_direction(s) ? bases_of(s.parts.parts[2], x.direction)[1:2] : (eye(s.n), zeros(s.n, 0))

"""The [`Round`](@ref) object of an outer-product blade of a conformal space."""
function decode_round_state(s::RoundStates, blade)
    center, square = decode_opns_round_center_and_squared_radius(s.model, blade)
    square > 0 || throw(ArgumentError("the blade is not a real round object"))
    return check_state(s, Round(center, decode_opns_round_vga_attitude(s.model, blade), sqrt(square)))
end

"""
    RoundMeasurements(states)

The ready measurements for a round object: [`measured_round`](@ref) and [`measured_round_points`](@ref).
"""
struct RoundMeasurements{S<:RoundStates}
    states::S
end
RoundMeasurements(f::KalmanFilter) = RoundMeasurements(f.estimate.states)
"""A measured round object, a [`Gaussian`](@ref) of [`RoundStates`](@ref). The orientation of its direction does not count."""
function measured_round(m::RoundMeasurements, measured::Gaussian)
    s = m.states
    has_direction(s) || return StateMeasurement(identity, measured)
    return StateMeasurement(x -> Round(x.center, aligned(s.parts.parts[2], x.direction, measured.mean.direction), x.radius), measured)
end
"""
    measured_round_points(measurements, points, variance)

Measured points of a round object.

`variance` is the variance of the error of a point along every unit direction. The numbers of a point are its distance from the plane and the difference of
its distance from the centre and the radius. The place of the point along the object is not used. There is no unscented update for circles.
"""
function measured_round_points(m::RoundMeasurements, points, variance)
    s = m.states
    p = object_columns(points, s.n)
    c, turn = s.n - s.k, direction_range(s)
    function f(x)
        x, rates = read_rates(s, x)
        q, across = frame_of(s, x)
        d = p .- x.center
        inside, outside = q' * d, across' * d
        size = [norm(v) for v in eachcol(inside)]
        any(iszero, size) && throw(ArgumentError("a point at the centre has no direction to the object"))
        y = [outside; (size .- x.radius)']
        rates === nothing && return vec(y)
        h = zeros(length(y), dimension(s))
        for i in axes(p, 2)
            first, u = (c + 1) * (i - 1), inside[:, i] / size[i]
            rows, last = first+1:first+c, first + c + 1
            h[rows, 1:s.n], h[last, 1:s.n] = -across', -q * u
            h[rows, turn], h[last, turn] = -kron(eye(c), inside[:, i]'), kron(outside[:, i], u)
            h[last, end] = -x.radius
        end
        return NumbersWithRates(vec(y), h * rates)
    end
    return StateMeasurement(f, zeros((c + 1) * Base.size(p, 2)), variance; needs_rates = c > 0, group_size = c + 1)
end
"""
    predict_round_motion!(filter, motion::Gaussian; noise = nothing)

A round object moves with a rigid motion or a similarity with an uncertainty, a versor of PGA or CGA.

`noise` is the covariance of more changes of the object, in the coordinates of [`RoundStates`](@ref).
"""
function predict_round_motion!(k::KalmanFilter, motion::Gaussian{<:MotorStates}; noise = nothing)
    s, m = k.estimate.states, motion.states
    s isa RoundStates && Geometry.dimensions(m.model) == s.n || throw(ArgumentError("the motion must belong to the space of the round object of the filter"))
    step = decode_motion(m.model, motion.mean)
    r, t, scale = step.rotation, step.translation, step.scaling_factor
    error, more, fields, turn = with_side(motion, :world).covariance, covariance(noise, dimension(s)), m.fields, direction_range(s)
    return predict_with!(k) do x
        q, across = frame_of(s, x)
        center = scale * r * x.center + t
        y = Round(center, has_direction(s) ? subspace(base_space(x.direction), r * basis_matrix(x.direction)) : nothing, scale * x.radius)
        q2, across2 = frame_of(s, y)
        f = block_diagonal([scale * r, kron(across2' * r * across, q2' * r * q), fill(1.0, 1, 1)])
        g = zeros(dimension(s), dimension(m))
        for (i, w) in enumerate(fields.angular)
            g[1:s.n, i] = fields.linear[:, i] + w * center + fields.scale[i] * center
            g[turn, i] = to_coordinates(across2' * w * q2)
            g[end, i] = fields.scale[i]
        end
        y, f, propagate(error, g) + more
    end
end
