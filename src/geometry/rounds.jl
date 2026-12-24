# Orthonormal frames of conformal rounds and tangents, and the centre and squared radius of a frame (C# ConformalRoundUtils).
#
# Every vector of a round is w e_o + v + s e_∞ with a Euclidean part v. The span has one direction P with a weight w ≠ 0, and k − 1
# directions dᵢ + δᵢ e_∞ without a weight. The centre c satisfies c·dᵢ = δᵢ, and c − p is in the span of the dᵢ, where p = v/w for
# P. The squared radius is |c − p|² − P²/w² for a direct (OPNS) blade and the negative of that for a dual one.
#
# If all vectors of the frame had a weight, the rounding errors of their coefficients would become errors of about ε|c|² in the
# centre. The frame below has the weight in one vector only, and that vector is as short as possible. So rounds far from the
# origin keep their accuracy.

# Frame of (e_o + c + ½(|c|² + ρ²) e_∞) ∧ T_c[E] that is orthonormal in the Euclidean metric of the coordinates. `attitude` has an
# orthonormal basis of E in its columns. `oo` and `ii` are the Euclidean squared norms of the coordinates of e_o and e_∞. The
# result is the Euclidean parts, the coefficients of e_o and of e_∞, and the factor between the blade and the wedge of the frame.
function round_frame(c::Vector{Float64}, attitude::Matrix{Float64}, squared_radius::Real, oo::Float64, ii::Float64)
    a = copy(attitude)
    k = size(a, 2)
    y = a' * c
    p = c - a * y
    factor = 1.0
    # Reflect the basis so that only its first vector has a component along c, the pivot.
    pivot = k == 0 ? 0.0 : k == 1 ? y[1] : norm(y)
    if k > 1 && pivot > 0
        pivot = y[1] >= 0 ? -pivot : pivot
        h = copy(y)
        h[1] -= pivot
        a -= (a * h) * (2 / dot(h, h) * h)'
        factor = -1.0
    end
    # P = e_o + c⊥ + ½(|c|² + ρ²) e_∞ + pivot a₁, minus its projection on the translated vector a₁ + pivot e_∞
    translated_squared = 1 + ii * pivot^2
    infinity = 0.5 * (dot(p, p) - pivot^2 + squared_radius) / translated_squared
    weights, infinities = zeros(k + 1), zeros(k + 1)
    if k > 0
        translated = sqrt(translated_squared)
        p -= (infinity * ii * pivot) * a[:, 1]
        a[:, 1] ./= translated
        infinities[2] = pivot / translated
        factor *= translated
    end
    size_p = sqrt(oo + ii * infinity^2 + dot(p, p))
    weights[1] = 1 / size_p
    infinities[1] = infinity / size_p
    return [p / size_p a], weights, infinities, factor * size_p
end

# Centre and squared radius (with the sign for an OPNS blade) of the frame of a round or tangent. A tangent of grade 1 is a null
# vector, so w = |v|²/(2s) gives its weight without cancellation if the point is far from the origin.
function decode_round_frame(v::AbstractMatrix{Float64}, weights::Vector{Float64}, infinities::Vector{Float64}, is_tangent::Bool)
    k = size(v, 2)
    size_w = norm(weights)
    # The coefficients of a unit vector have rounding errors of about ε, so a smaller weight has no information.
    size_w > 64eps() && isfinite(size_w) || throw(GeometryError("Degenerate round: e_∞ ⌋ X vanishes, so the blade has no centre."))
    # The reflection H = I − 2hhᵀ/hᵀh takes the weights to (∓|w|, 0, …, 0). It acts on the columns of the frame in the same way.
    w = weights[1] >= 0 ? -size_w : size_w
    h = copy(weights)
    h[1] -= w
    scaled = (2 / dot(h, h)) * h
    u = v - (v * h) * scaled'
    s = infinities - dot(infinities, h) * scaled
    square = sum(abs2, view(u, :, 1))
    if is_tangent && k == 1 && abs(s[1]) > abs(w)
        w = square / (2 * s[1])
    end
    p = u[:, 1] / w
    point_square = square / w / w - 2 * (s[1] / w)
    k == 1 && return p, is_tangent ? 0.0 : -point_square
    # c = p + D(DᵀD)⁻¹(δ − Dᵀp), computed with D = QR as c − p = Q R⁻ᵀ (δ − Dᵀp)
    d = u[:, 2:k]
    q, r = thin_qr(d)
    offset = q * (UpperTriangular(r)' \ (s[2:k] - d' * p))
    return p + offset, is_tangent ? 0.0 : dot(offset, offset) - point_square
end
