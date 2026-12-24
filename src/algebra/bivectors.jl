# Numerical algorithms on bivectors of Euclidean algebras.

# Parts of a unit bivector up to this size are treated as rounding noise.
const CONGRUENCE_TOLERANCE = 1e-8

"""A term `weight · u ∧ v` of a bivector, with orthonormal u and v and a positive weight."""
struct BivectorPlane
    u::Vector{Float64}
    v::Vector{Float64}
    weight::Float64
end

"""
    invariant_planes(B)

`B = Σ w_p u_p ∧ v_p` in mutually orthogonal planes, for the Euclidean metric. The planes commute, so `exp(B)` is the product of the
exponentials of the terms.
"""
invariant_planes(b::Multivector) = [BivectorPlane(u, v, w) for (u, v, w) in skew_planes(to_skew_matrix(b))]

"""
    clustering_index(B)

The smallest distance between two eigenvalues `±i w` of the skew-symmetric matrix of a bivector. A small value means that the
invariant planes are not well determined.
"""
function clustering_index(b::Multivector)
    c = to_skew_matrix(b)
    return size(c, 1) > 1 ? minimum(diff(eigvals(Hermitian(im * c)))) : Inf
end

"""
    is_near_tridiagonal(B, tolerance = 1e-12)

True if B has only terms `eᵢ ∧ eᵢ₊₁`.
"""
is_near_tridiagonal(b::Multivector, tolerance::Real = 1e-12) =
    all(((i, c),) -> abs(c) <= tolerance || (length(i) == 2 && i[2] == i[1] + 1), b)

"""
    tridiagonalize(B) -> (T, Q)

An orthogonal matrix Q and a bivector T with only terms `eᵢ ∧ eᵢ₊₁`, such that the outermorphism of Q maps T to B.
"""
function tridiagonalize(b::Multivector)
    f = hessenberg(to_skew_matrix(b))
    h, q = Matrix(f.H), Matrix(f.Q)
    d = [0.5 * (h[i, i+1] - h[i+1, i]) for i in 1:size(h, 1)-1]
    return bivector(b.algebra, diagm(1 => d, -1 => -d)), q
end

# ----------------------------------------------------------------------------------------- bivectors of 4D space

# The self-dual basis (e12 + e34, e13 − e24, e14 + e23) and the anti-self-dual basis (e12 − e34, e13 + e24, e14 − e23) commute with
# each other, and each one multiplies, up to a factor, like the units of the quaternions.
const PLANES_4D = ([1, 2], [1, 3], [1, 4], [2, 3], [2, 4], [3, 4])

function coefficients_4d(b::Multivector)
    span_dimension(b) <= 4 && is_k_vector(b, 2) || throw(ArgumentError("Expected a bivector of 4D space."))
    all(i -> square(b.algebra, i) == 1.0, 1:min(4, something(dimension(b.algebra), 4))) ||
        throw(ArgumentError("This algorithm needs a Euclidean metric."))
    return [b[i] for i in PLANES_4D]
end
split_4d(b) = [b[1] + b[6], b[2] - b[5], b[3] + b[4]], [b[1] - b[6], b[2] + b[5], b[3] - b[4]]
join_4d(p, m) = [p[1] + m[1], p[2] + m[2], p[3] + m[3], p[3] - m[3], m[2] - p[2], p[1] - m[1]]
bivector_4d(ga::GeometricAlgebra, b) = multivector(ga, collect(PLANES_4D) .=> b)

"""
    exp_bivector_4d(B)

Closed form of `exp(B)` for a bivector of 4D Euclidean space, from its self-dual and anti-self-dual parts.
"""
function exp_bivector_4d(b::Multivector)
    p, m = split_4d(coefficients_4d(b))
    np, nm = norm(p), norm(m)
    j = join_4d(0.5NuGA.unnormalized_sinc(np) * p, 0.5NuGA.unnormalized_sinc(nm) * m)
    s, d = 0.5 * (np + nm), 0.5 * (np - nm)
    return bivector_4d(b.algebra, j) + multivector(b.algebra, [Int[] => cos(s) * cos(d), [1, 2, 3, 4] => sin(s) * sin(d)])
end

"""
    align_bivectors_4d(source, target)

Two simple rotors of 4D Euclidean space that together rotate one bivector onto another one. The bivectors must be congruent up to
their lengths. The self-dual and the anti-self-dual parts are aligned as 3D vectors, which stays accurate for nearly equal and
nearly opposite bivectors.
"""
function align_bivectors_4d(source::Multivector, target::Multivector)
    function unit_parts(x)
        b = coefficients_4d(x)
        size = norm(b)
        size > 0.0 && isfinite(size) || throw(ArgumentError("The bivectors must be finite and not zero."))
        return split_4d(b / size)
    end
    (p1, m1), (p2, m2) = unit_parts(source), unit_parts(target)
    all(abs(norm(a) - norm(b)) <= CONGRUENCE_TOLERANCE for (a, b) in ((p1, p2), (m1, m2))) ||
        throw(GeometryError("No rotation takes the first bivector to the second one."))
    # The products of the self-dual basis elements have the opposite handedness of the anti-self-dual ones.
    axis_p, angle_p = axis_angle(p2, p1)
    axis_m, angle_m = axis_angle(m1, m2)
    return MapSequence(map((1.0, -1.0)) do sign
        half = 0.25 * (angle_p + sign * angle_m)
        Rotor(bivector_4d(source.algebra, join_4d(0.5axis_p, 0.5sign * axis_m)) * sin(half) + cos(half))
    end)
end

# Unit axis and angle of a 3D rotation from the direction of u to that of v
function axis_angle(u::Vector{Float64}, v::Vector{Float64})
    nu, nv = norm(u), norm(v)
    min(nu, nv) > CONGRUENCE_TOLERANCE || return [1.0, 0.0, 0.0], 0.0
    u, v = u / nu, v / nv
    c = dot(u, v)
    angle = atan(norm(cross(u, v)), c)
    # The short sum or difference keeps the axis orthogonal to nearly parallel vectors.
    axis = cross(u, c < 0.0 ? v + u : v - u)
    norm(axis) > 0.0 || (axis = cross(u, eye(3)[:, argmin(abs.(u))]))
    return axis / norm(axis), angle
end
