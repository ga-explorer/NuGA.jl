# The ellipse of an uncertain phasor.

"""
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

The deviations of values that are not defined are infinite. See also [`plane_normal`](@ref), [`normal_covariance`](@ref), [`turning_sense`](@ref) and
[`sense_probability`](@ref).
"""
struct UncertainEllipse
    phasor::Vector{ComplexF64}
    covariance::Covariance{Float64}
    semi_major::Float64
    semi_minor::Float64
    major_axis::Vector{Float64}
    minor_axis::Vector{Float64}
    phase::Float64
    axes_covariance::Covariance{Float64}
    phase_deviation::Float64
    direction_deviation::Float64
    tilt_deviations::Vector{Float64}
    has_axes::Bool
    has_plane::Bool
    tilts::Tuple{Matrix{Float64},Union{Nothing,Matrix{Float64}}}
end
function UncertainEllipse(phasor::AbstractVector{<:Number}, covariance_::Union{Covariance,AbstractArray,Real}; limit::Real = 3.0)
    z = Vector{ComplexF64}(phasor)
    n = length(z)
    n >= 2 || throw(ArgumentError("an ellipse needs at least two dimensions"))
    p = covariance(covariance_, 2n)
    any(!iszero, z) || throw(ArgumentError("the phasor is zero"))
    square = sum(x -> x^2, z)
    phase = abs(square) > 1e-14 * sum(abs2, z) ? 0.5 * angle(square) : 0.0
    w = z * cis(-phase)
    if maximum(real, w) < -minimum(real, w)
        phase += phase <= 0 ? pi : -pi
        w = -w
    end
    a, b = norm(real(w)), norm(imag(w))
    u = real(w) / a
    # Any direction will do for the second axis of a line.
    b > 1e-14 * a ? (v = -imag(w) / b) : ((v, b) = (eye(n)[:, argmin(abs.(u))], 0.0))
    v = normalize(v - dot(u, v) * u)
    rest = n == 3 ? permutedims(cross(u, v)) : Matrix(full_svd([u v]).U[:, 3:end]')
    # The parts of dw = e^{-iφ} dz along u, v and the normal directions, as functions of (Re dz, Im dz).
    s, c = sincos(phase)
    along_real(x) = Matrix([c * x s * x])
    along_imaginary(x) = Matrix([-s * x c * x])
    deviation(row) = deviations(propagate(p, Matrix(row)))[1]
    sizes = [along_real(u'); -along_imaginary(v')]
    has_axes = a - b > limit * deviation(sizes[1:1, :] - sizes[2:2, :])
    has_plane = b > limit * deviation(sizes[2:2, :])
    across, along, d = along_real(v'), along_imaginary(u'), a^2 - b^2
    tilts = (along_real(rest) / a, has_plane ? -along_imaginary(rest) / b : nothing)
    largest(t) = t === nothing ? Inf : (r = propagate(p, t).root; isempty(r) ? 0.0 : opnorm(r))
    return UncertainEllipse(z, p, a, b, u, v, phase, propagate(p, sizes), has_axes ? deviation((a * along - b * across) / d) : Inf,
        has_axes ? deviation((a * across - b * along) / d) : Inf, n == 2 ? zeros(2) : [largest(t) for t in tilts], has_axes, has_plane, tilts)
end
"""For n = 3, the unit vector around which the point of an [`UncertainEllipse`](@ref) turns counterclockwise."""
plane_normal(e::UncertainEllipse) = length(e.phasor) == 3 ? cross(e.major_axis, e.minor_axis) :
    throw(ArgumentError("a plane has one normal vector only in three dimensions"))
"""The covariance of [`plane_normal`](@ref), if the plane is defined."""
function normal_covariance(e::UncertainEllipse)
    length(e.phasor) == 3 && e.has_plane || throw(ArgumentError("the normal vector is not defined"))
    return propagate(e.covariance, -e.major_axis * e.tilts[1] - e.minor_axis * e.tilts[2])
end
"""For n = 2, +1 if the point of an [`UncertainEllipse`](@ref) turns counterclockwise and −1 if it turns clockwise."""
function turning_sense(e::UncertainEllipse)
    length(e.phasor) == 2 || throw(ArgumentError("the sense of a rotation has a sign only in two dimensions. See plane_normal and minor_axis."))
    return e.major_axis[1] * e.minor_axis[2] - e.major_axis[2] * e.minor_axis[1] > 0 ? 1 : -1
end
"""For n = 2, the probability that [`turning_sense`](@ref) is right."""
function sense_probability(e::UncertainEllipse)
    d = deviations(e.axes_covariance)[2]
    d == 0 && return e.semi_minor > 0 ? 1.0 : 0.5
    return 0.5 * (1 + incomplete_gamma(0.5, 0.5 * (e.semi_minor / d)^2)[1])
end
function Base.show(io::IO, e::UncertainEllipse)
    a, b = deviations(e.axes_covariance)
    print(io, "UncertainEllipse(a = ", round(e.semi_major; sigdigits = 6), " ± ", round(a; sigdigits = 2), ", b = ", round(e.semi_minor; sigdigits = 6), " ± ",
        round(b; sigdigits = 2), ")")
end
