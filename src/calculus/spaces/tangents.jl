# Vectors, bivectors, blades and similitudes of the quadratic spaces together with their first derivatives.
#
# A tangent holds an object of the library and its rates along one or more directions. The functions of the library objects are defined for
# tangents as well. The value always comes from the library, and the rates follow from exact rules. Plain objects count as constants.

# A residual above this fraction of its terms means that the rates break a condition that the operation needs.
const COMPATIBILITY = 1e-8

largest(ms) = maximum(m -> maximum(abs, m; init = 0.0), ms; init = 0.0)
flat_metric(s) = s isa GrassmannSpace || is_euclidean(s)
rates_of(x::ScalarJet) = x.coefficients[2:end]
function scalar_and_rates(x::ScalarJet, count)
    length(x.coefficients) == count + 1 || throw(DimensionMismatch("The scalar has rates for a different number of directions."))
    return value(x), rates_of(x)
end
scalar_and_rates(x::Real, count) = Float64(x), zeros(count)
const ScalarLike = Union{Real,ScalarJet}

"""
    VectorTangent(space, x, rates)
    VectorTangent(space, components)

A vector of a quadratic space and its rates: a list of vectors, one for each direction, or an n×p matrix with a column for each direction. The
components can also be given as a list of [`ScalarJet`](@ref). `x[i]` is the component i as a jet.
"""
struct VectorTangent{S<:Space}
    space::S
    value::Vector{Float64}
    rates::Matrix{Float64}   # one column for each direction
    function VectorTangent(s::S, x::AbstractVector{<:Real}, rates::AbstractMatrix{<:Real}) where {S<:Space}
        length(x) == size(rates, 1) == dimensions(s) || throw(DimensionMismatch("A vector and each of its rates need one entry per dimension."))
        return new{S}(s, x, rates)
    end
end
VectorTangent(s::Space, x, rates::AbstractVector{<:AbstractVector}) = VectorTangent(s, x, reduce(hcat, rates; init = zeros(length(x), 0)))
function VectorTangent(s::Space, components::AbstractVector)
    p = maximum(length(c.coefficients) - 1 for c in components if c isa ScalarJet; init = 1)
    pairs = [scalar_and_rates(c, p) for c in components]
    return VectorTangent(s, first.(pairs), [pairs[i][2][k] for i in eachindex(pairs), k in 1:p])
end

"""
    BivectorTangent(bivector, rates)

A bivector of a quadratic space and the rates of its coefficient matrix, a list with one matrix for each direction.
"""
struct BivectorTangent{B<:Bivector}
    value::B
    rates::Vector{Matrix{Float64}}
    function BivectorTangent(b::B, rates) where {B<:Bivector}
        all(r -> size(r) == size(coefficients_matrix(b)), rates) || throw(DimensionMismatch("Each rate needs the size of the coefficient matrix."))
        return new{B}(b, [skew(r) for r in rates])
    end
end

"""
    SubspaceTangent(blade, weight_rates, basis_rates)
    SubspaceTangent(vectors, weight = 1)

A blade `w · q_1 ∧ … ∧ q_k` and its rates: the relative rates ρ of the weight, one for each direction, and the n×k matrices N with `Qᵀ N = 0`.
[`QuadraticSubspaceRate`](@ref) describes both. The second form is `weight · x_1 ∧ … ∧ x_k`, where at least one vector is a
[`VectorTangent`](@ref).
"""
struct SubspaceTangent{B<:Subspace}
    value::B
    weight_rates::Vector{Float64}
    basis_rates::Vector{Matrix{Float64}}
    function SubspaceTangent(a::B, rho::AbstractVector{<:Real}, n::AbstractVector) where {B<:Subspace}
        length(rho) == length(n) || throw(DimensionMismatch("The weight and the basis have rates for different numbers of directions."))
        all(m -> size(m) == size(basis_matrix(a)), n) || throw(DimensionMismatch("Each basis rate needs the size of the basis matrix."))
        return new{B}(a, rho, n)
    end
end

"""
    SimilitudeTangent(similitude, scale_rates, bivector_rates)
    SimilitudeTangent(normals, scale = 1)

A similitude `S = s·R` and its rates: `S' = (σ + W M) S`, with the relative rates σ of the scale and the skew-symmetric matrices W, one for each
direction. [`QuadraticSimilitudeRate`](@ref) describes both. The second form is the product of the reflections with the given normals, at least one
of which is a [`VectorTangent`](@ref).
"""
struct SimilitudeTangent{F<:Similitude}
    value::F
    scale_rates::Vector{Float64}
    bivector_rates::Vector{Matrix{Float64}}
    function SimilitudeTangent(f::F, sigma::AbstractVector{<:Real}, w::AbstractVector) where {F<:Similitude}
        n = space_dimensions(f)
        length(sigma) == length(w) && all(m -> size(m) == (n, n), w) ||
            throw(DimensionMismatch("Each direction needs a number and a matrix of the size of the space."))
        return new{F}(f, sigma, [skew(m) for m in w])
    end
end

const Tangent = Union{VectorTangent,BivectorTangent,SubspaceTangent,SimilitudeTangent}
value(x::Tangent) = x.value
base_space(x::VectorTangent) = x.space
base_space(x::Tangent) = base_space(x.value)
"""The number of directions of a tangent."""
direction_count(x::VectorTangent) = size(x.rates, 2)
direction_count(x::BivectorTangent) = length(x.rates)
direction_count(x::SubspaceTangent) = length(x.weight_rates)
direction_count(x::SimilitudeTangent) = length(x.scale_rates)
metric(x::Tangent) = metric_matrix(base_space(x))
Base.show(io::IO, x::Tangent) = print(io, nameof(typeof(x)), "(", x.value, ", directions = ", direction_count(x), ")")

"""
    constant(x, like)

A constant object as a tangent. `like` is any tangent of the same calculation.
"""
constant(x::AbstractVector{<:Real}, like::Tangent) = VectorTangent(base_space(like), x, zeros(length(x), direction_count(like)))
constant(b::Bivector, like::Tangent) = BivectorTangent(b, [zeros(size(coefficients_matrix(b))) for _ in 1:direction_count(like)])
constant(a::Subspace, like::Tangent) = constant_blade(a, direction_count(like))
constant(f::Similitude, like::Tangent) =
    (n = space_dimensions(f); SimilitudeTangent(f, zeros(direction_count(like)), [zeros(n, n) for _ in 1:direction_count(like)]))
constant(x::Tangent, like::Tangent) = lift(like, x)
constant_blade(a::Subspace, count) = SubspaceTangent(a, zeros(count), [zeros(size(basis_matrix(a))) for _ in 1:count])
function lift(like::Tangent, x::Tangent)
    direction_count(x) == direction_count(like) || throw(DimensionMismatch("The operands have rates for different numbers of directions."))
    is_same_metric(base_space(x), base_space(like)) || throw(ArgumentError("The operands belong to spaces with different metrics."))
    return x
end
lift(like::Tangent, x) = constant(x, like)

# --------------------------------------------------------------------------------------------------------------- vectors

derivative(x::VectorTangent, k::Integer = 1) = x.rates[:, k]
Base.length(x::VectorTangent) = length(x.value)
Base.getindex(x::VectorTangent, i::Integer) = scalar_from_rates(x.value[i], x.rates[i, :])
Base.lastindex(x::VectorTangent) = length(x)
Base.iterate(x::VectorTangent, i = 1) = i > length(x) ? nothing : (x[i], i + 1)
Base.eltype(::Type{<:VectorTangent}) = ScalarJet
with(x::VectorTangent, v, rates) = VectorTangent(x.space, v, rates)
Base.:+(x::VectorTangent, y::Union{VectorTangent,AbstractVector{<:Real}}) = (z = lift(x, y); with(x, x.value + z.value, x.rates + z.rates))
Base.:+(x::AbstractVector{<:Real}, y::VectorTangent) = y + x
Base.:-(x::VectorTangent) = with(x, -x.value, -x.rates)
Base.:-(x::VectorTangent, y::Union{VectorTangent,AbstractVector{<:Real}}) = x + (-lift(x, y))
Base.:-(x::AbstractVector{<:Real}, y::VectorTangent) = -y + x
Base.:*(x::VectorTangent, s::ScalarLike) = ((v, d) = scalar_and_rates(s, direction_count(x)); with(x, x.value * v, x.rates * v + x.value * d'))
# A rectangular matrix maps to another Euclidean space
function map_using(x::VectorTangent, a::AbstractMatrix{<:Real})
    s = size(a, 1) != dimensions(x.space) && is_euclidean(x.space) ? euclidean(size(a, 1)) : x.space
    return VectorTangent(s, a * x.value, a * x.rates)
end
Base.:*(a::AbstractMatrix{<:Real}, x::VectorTangent) = map_using(x, a)
function inner_product(x::VectorTangent, y)
    z = lift(x, y)
    mx, mz = apply_metric(x.space, x.value), apply_metric(x.space, z.value)
    return scalar_from_rates(inner_product(x.space, x.value, z.value), x.rates' * mz + z.rates' * mx)
end
norm_squared(x::VectorTangent) = scalar_from_rates(norm_squared(x.space, x.value), 2.0 * (x.rates' * apply_metric(x.space, x.value)))
"""`√|x·x|` for a [`VectorTangent`](@ref)."""
LinearAlgebra.norm(x::VectorTangent) = sqrt(abs(norm_squared(x)))
LinearAlgebra.dot(x::VectorTangent, y::Union{VectorTangent,AbstractVector{<:Real}}) =
    (z = lift(x, y); scalar_from_rates(dot(x.value, z.value), x.rates' * z.value + z.rates' * x.value))
LinearAlgebra.dot(x::AbstractVector{<:Real}, y::VectorTangent) = dot(y, x)
"""The vector as a blade of grade 1."""
to_subspace(x::VectorTangent) = SubspaceTangent([x])
wedge(a, b) = a * b' - b * a'
function outer_product(x::VectorTangent, y::Union{VectorTangent,AbstractVector{<:Real}})
    z = lift(x, y)
    rates = [wedge(x.rates[:, k], z.value) + wedge(x.value, z.rates[:, k]) for k in 1:direction_count(x)]
    return BivectorTangent(bivector_from_outer_product(x.space, x.value, z.value), rates)
end

for T in (:VectorTangent, :BivectorTangent, :SubspaceTangent)
    @eval Base.:*(s::ScalarLike, x::$T) = x * s
    @eval Base.:/(x::$T, s::ScalarLike) = x * inv(s)
end

# ------------------------------------------------------------------------------------------------------------- bivectors

derivative(b::BivectorTangent, k::Integer = 1) = bivector(base_space(b), b.rates[k])
generator_rates(b::BivectorTangent) = (m = metric(b); [r * m for r in b.rates])
"""The coefficient of `e_i ∧ e_j`."""
Base.getindex(b::BivectorTangent, i::Integer, j::Integer) = scalar_from_rates(coefficients_matrix(b.value)[i, j], [r[i, j] for r in b.rates])
const AnyBivector = Union{BivectorTangent,Bivector}
Base.:+(a::BivectorTangent, b::AnyBivector) = (c = lift(a, b); BivectorTangent(a.value + c.value, a.rates + c.rates))
Base.:+(a::Bivector, b::BivectorTangent) = b + a
Base.:-(b::BivectorTangent) = b * -1.0
Base.:-(a::BivectorTangent, b::AnyBivector) = (c = lift(a, b); BivectorTangent(a.value - c.value, a.rates - c.rates))
Base.:-(a::Bivector, b::BivectorTangent) = -b + a
Base.:*(b::BivectorTangent, s::ScalarLike) = ((v, d) = scalar_and_rates(s, direction_count(b));
    BivectorTangent(b.value * v, [r * v + coefficients_matrix(b.value) * x for (r, x) in zip(b.rates, d)]))
map_using(b::BivectorTangent, a::AbstractMatrix{<:Real}) = BivectorTangent(map_using(b.value, a), [a * r * a' for r in b.rates])
function commutator(a::BivectorTangent, b::AnyBivector)
    c, m = lift(a, b), metric(a)
    x, y = coefficients_matrix(a.value), coefficients_matrix(c.value)
    return BivectorTangent(commutator(a.value, c.value), [twice_skew(dx * m * y + x * m * dy) for (dx, dy) in zip(a.rates, c.rates)])
end
function inner_product(a::BivectorTangent, b::AnyBivector)
    c = lift(a, b)
    la, lc = generator_matrix(a.value), generator_matrix(c.value)
    rates = [-0.5 * (trace_of_product(x, lc) + trace_of_product(la, y)) for (x, y) in zip(generator_rates(a), generator_rates(c))]
    return scalar_from_rates(inner_product(a.value, c.value), rates)
end
norm_squared(b::BivectorTangent) = scalar_from_rates(norm_squared(b.value), [-trace_of_product(generator_matrix(b.value), d) for d in generator_rates(b)])
magnitude(b::BivectorTangent) = sqrt(abs(norm_squared(b)))
function apply_matrix(b::BivectorTangent, x)
    y = lift(b, x)
    rates = generator_matrix(b.value) * y.rates
    for (k, d) in enumerate(generator_rates(b))
        rates[:, k] += d * y.value
    end
    return VectorTangent(y.space, apply_matrix(b.value, y.value), rates)
end
left_contraction_with_vector(b::BivectorTangent, x) = -apply_matrix(b, x)
right_contraction_with_vector(b::BivectorTangent, x) = apply_matrix(b, x)
Base.exp(b::BivectorTangent) = SimilitudeTangent(exp(b.value), zeros(direction_count(b)), exponential_rates(generator_matrix(b.value), b.rates))
"""The similitude with the matrix `(1 + L)⁻¹ (1 - L)` of `get_cayley_transform_rotor`."""
function cayley(b::BivectorTangent)
    f = similitude_from_isometry_matrix(base_space(b), get_cayley_transform_rotor(b.value))
    z = inv(I + generator_matrix(b.value))
    return SimilitudeTangent(f, zeros(direction_count(b)), [-2.0 * z * r * z' for r in b.rates])
end
"""
    get_invariant_subspaces(b::BivectorTangent)

The invariant planes of a bivector of a Euclidean space. A plane has a derivative only if its angular velocity differs from all others and from
zero. If two are equal, every pair of planes in their sum is invariant, which is an error.
"""
function get_invariant_subspaces(b::BivectorTangent)
    flat_metric(base_space(b)) || throw(ArgumentError("The derivatives of invariant planes are available in Euclidean spaces only."))
    return plane_tangents(b, get_invariant_subspaces(b.value))
end
function plane_tangents(b::BivectorTangent, planes)
    largest_rate = maximum(p -> abs(weight(p)), planes; init = 0.0)
    turn = [0.0 1.0; -1.0 0.0]
    return map(planes) do a
        qa, wa = basis_matrix(a), weight(a)
        bases = map(b.rates) do r
            d = -r * qa
            n, rest = zeros(size(d)), d
            for p in planes
                qp, wp = basis_matrix(p), weight(p)
                dp = qp' * d
                rest -= qp * dp
                p === a && continue
                gap = (abs(wa) - abs(wp)) * (abs(wa) + abs(wp))
                abs(gap) <= 1e-10 * largest_rate^2 && throw(ArgumentError("An invariant plane has no derivative where two angular velocities coincide."))
                # A Z - Z T = D with A² = -ω_p² and T² = -ω_a² gives (ω_a² - ω_p²) Z = A D + D T
                n += qp * (wp * turn * dp + dp * wa * turn) / gap
            end
            n + rest * turn / wa
        end
        SubspaceTangent(a, [dot(qa[:, 1], r, qa[:, 2]) / wa for r in b.rates], bases)
    end
end

# ---------------------------------------------------------------------------------------------------------------- blades

no_blade() = throw(ArgumentError("The result is the zero blade, where the direction of the subspace has no derivative."))
require(a::Subspace, k) = grade(a) == k && weight(a) != 0.0 || no_blade()
function relative(w, dw)
    w != 0.0 && return dw / w
    all(iszero, dw) || throw(ArgumentError("The derivative of a zero blade has no factored form."))
    return zero(dw)
end

function SubspaceTangent(vectors::Union{Tuple,AbstractVector}, w::ScalarLike = 1.0)
    i = findfirst(v -> v isa VectorTangent, vectors)
    i === nothing && throw(ArgumentError("At least one vector must be a VectorTangent."))
    lead = vectors[i]
    vs = [lift(lead, v) for v in vectors]
    p = direction_count(lead)
    x, dx = scalar_and_rates(w, p)
    a = reduce(hcat, [v.value for v in vs])
    da = [reduce(hcat, [v.rates[:, k] for v in vs]) for k in 1:p]
    return from_frame(subspace(lead.space, a, x), x, a, da, relative(x, dx))
end
"""A number with rates as a blade of grade 0."""
NuGA.scalar(s::Space, x::ScalarJet) = SubspaceTangent(scalar(s, value(x)), relative(value(x), rates_of(x)), [zeros(dimensions(s), 0) for _ in rates_of(x)])

# The rates of c · a_1 ∧ … ∧ a_k from the rates da of the columns and the relative rates rho of c.
#
# The rates N and ρ are relative to the weight w of the blade. For nearly dependent columns w has a large relative error, so the adjugate is divided by
# the stored weight instead of a new determinant. This keeps w·N and w·ρ accurate.
function from_frame(a::Subspace, c, frame, dframe, rho)
    require(a, size(frame, 2))
    q = basis_matrix(a)
    # The columns of X = dA (QᵀA)⁻¹ are the rates of the columns of Q, up to a constant change of basis. The columns are scaled to length 1, so that
    # the products of their lengths cannot overflow.
    sizes = [norm(v) for v in eachcol(frame)]
    adjugate, d = adjugate_and_determinant((q' * frame) ./ sizes')
    factor = prod(sizes; init = 1.0) * c / weight(a)
    solver = adjugate .* (factor ./ sizes)
    xs = [x * solver for x in dframe]
    return SubspaceTangent(a, [r * (d * factor) + dot(q, x) for (r, x) in zip(rho, xs)], [x - q * (q' * x) for x in xs])
end

grade(a::SubspaceTangent) = grade(a.value)
subspace_dimensions(a::SubspaceTangent) = grade(a.value)
"""The weight. Its sign depends on the orientation of the stored basis."""
weight(a::SubspaceTangent) = scalar_from_rates(weight(a.value), weight(a.value) * a.weight_rates)
derivative(a::SubspaceTangent, k::Integer = 1) = subspace_rate(a.value, a.weight_rates[k], a.basis_rates[k])
constant_result(a::SubspaceTangent, b::Subspace) = constant_blade(b, direction_count(a))
with(a::SubspaceTangent, b::Subspace, rho = a.weight_rates) = SubspaceTangent(b, rho, a.basis_rates)
# The same rates for the same blade with a different orthonormal basis
rebase(a::SubspaceTangent, b::Subspace) = (turn = basis_matrix(a.value)' * basis_matrix(b); SubspaceTangent(b, a.weight_rates, [n * turn for n in a.basis_rates]))

Base.:*(a::SubspaceTangent, s::ScalarLike) = ((v, d) = scalar_and_rates(s, direction_count(a)); with(a, a.value * v, a.weight_rates + relative(v, d)))
Base.:+(a::SubspaceTangent) = a
Base.:-(a::SubspaceTangent) = with(a, -a.value)
with_weight(a::SubspaceTangent, w::ScalarLike) = ((v, d) = scalar_and_rates(w, direction_count(a)); with(a, with_weight(a.value, v), relative(v, d)))
ga_reverse(a::SubspaceTangent, s::ScalarLike = 1.0) = with(a, ga_reverse(a.value)) * s
Base.:~(a::SubspaceTangent) = ga_reverse(a)
ga_grade_involution(a::SubspaceTangent, s::ScalarLike = 1.0) = with(a, ga_grade_involution(a.value)) * s
ga_clifford_conjugate(a::SubspaceTangent, s::ScalarLike = 1.0) = with(a, ga_clifford_conjugate(a.value)) * s
function ga_inverse(a::SubspaceTangent, s::ScalarLike = 1.0)
    b = ga_inverse(a.value)
    rho = -a.weight_rates
    if grade(a) > 0   # the relative rate of the squared magnitude is 2ρ + 2 tr(G⁻¹ QᵀMN)
        mq = metric(a) * basis_matrix(a.value)
        g = inv(basis_matrix(a.value)' * mq)
        rho -= [2.0 * trace_of_product(g, mq' * n) for n in a.basis_rates]
    end
    return with(a, b, rho) * s
end
Base.inv(a::SubspaceTangent) = ga_inverse(a)

function inner_product(a::SubspaceTangent, b::Union{SubspaceTangent,Subspace})
    c = lift(a, b)
    grade(a) == grade(c) || return scalar_from_rates(0.0, zeros(direction_count(a)))
    k, dk = cross_gram(a, c)
    adjugate, d = adjugate_and_determinant(k)
    w = weight(a.value) * weight(c.value) * (Kernels.reverse_is_negative_of_grade(grade(a)) ? -1.0 : 1.0)
    rates = w * ((a.weight_rates + c.weight_rates) * d + [trace_of_product(adjugate, x) for x in dk])
    return scalar_from_rates(inner_product(a.value, c.value), rates)
end
magnitude_squared(a::SubspaceTangent) =
    scalar_from_rates(magnitude_squared(a.value), rates_of(inner_product(a, a)) * (Kernels.reverse_is_negative_of_grade(grade(a)) ? -1.0 : 1.0))
magnitude(a::SubspaceTangent) = sqrt(abs(magnitude_squared(a)))
divide_by_magnitude(a::SubspaceTangent) = a / magnitude(a)
squared(a::SubspaceTangent) = scalar_from_rates(squared(a.value), rates_of(inner_product(a, a)))
function to_vector(a::SubspaceTangent)
    v = to_vector(a.value)
    rates = [r * v + weight(a.value) * n[:, 1] for (r, n) in zip(a.weight_rates, a.basis_rates)]
    return VectorTangent(base_space(a), v, rates)
end
"""The number of a blade of grade 0."""
to_scalar(a::SubspaceTangent) = grade(a) == 0 ? weight(a) : throw(ArgumentError("The blade is not a scalar."))
"""The bivector of a blade of grade 2."""
function to_bivector(a::SubspaceTangent)
    b = bivector_from_subspace(base_space(a), a.value)
    q, w = basis_matrix(a.value), weight(a.value)
    return BivectorTangent(b, [r * coefficients_matrix(b) + w * (wedge(n[:, 1], q[:, 2]) + wedge(q[:, 1], n[:, 2])) for (r, n) in zip(a.weight_rates, a.basis_rates)])
end

# products

outer_product(a::SubspaceTangent, x::Union{VectorTangent,AbstractVector{<:Real}}) = outer_product(a, to_subspace(lift(a, x)))
function outer_product(a::SubspaceTangent, b::Union{SubspaceTangent,Subspace})
    c = lift(a, b)
    ka, kc = grade(a), grade(c)
    r = outer_product(a.value, c.value)
    rho = a.weight_rates + c.weight_rates
    ka == 0 && return with(c, r, rho)
    kc == 0 && return with(a, r, rho)
    ka + kc > dimensions(base_space(a)) && return constant_result(a, r)
    return from_frame(r, weight(a.value) * weight(c.value), [basis_matrix(a.value) basis_matrix(c.value)], [[x y] for (x, y) in zip(a.basis_rates, c.basis_rates)], rho)
end
∧(a::SubspaceTangent, b) = outer_product(a, b)
∧(a::Subspace, b::SubspaceTangent) = outer_product(lift(b, a), b)
∧(a::VectorTangent, b::Union{VectorTangent,AbstractVector{<:Real}}) = outer_product(a, b)
# K = Q_AᵀMQ_B and its rates
function cross_gram(a::SubspaceTangent, b::SubspaceTangent)
    m, qa, qb = metric(a), basis_matrix(a.value), basis_matrix(b.value)
    mb = m * qb
    return qa' * mb, [x' * mb + qa' * (m * y) for (x, y) in zip(a.basis_rates, b.basis_rates)]
end
function left_contraction(a::SubspaceTangent, b::Union{SubspaceTangent,Subspace})
    c = lift(a, b)
    ka, kc = grade(a), grade(c)
    r = left_contraction(a.value, c.value)
    rho = a.weight_rates + c.weight_rates
    ka > kc && return constant_result(a, r)
    ka == 0 && return with(c, r, rho)
    ka == kc && return scalar(base_space(a), inner_product(a, c))
    require(r, kc - ka)
    k, dk = cross_gram(a, c)
    p, q = pinv(k), basis_matrix(c.value)
    y = q' * basis_matrix(r)
    return SubspaceTangent(r, rho + [trace_of_product(p, d) for d in dk], [n * y - q * (p * (d * y)) for (n, d) in zip(c.basis_rates, dk)])
end
function right_contraction(a::SubspaceTangent, b::Union{SubspaceTangent,Subspace})
    c = lift(a, b)
    ka, kc = grade(a), grade(c)
    r = right_contraction(a.value, c.value)
    rho = a.weight_rates + c.weight_rates
    ka < kc && return constant_result(a, r)
    kc == 0 && return with(a, r, rho)
    ka == kc && return scalar(base_space(a), inner_product(a, c))
    require(r, ka - kc)
    k, dk = cross_gram(a, c)
    p, q = pinv(k), basis_matrix(a.value)
    y = q' * basis_matrix(r)
    return SubspaceTangent(r, rho + [trace_of_product(p, d) for d in dk], [n * y - q * (p' * (d' * y)) for (n, d) in zip(a.basis_rates, dk)])
end
symmetric_inner_product(a::SubspaceTangent, b::Union{SubspaceTangent,Subspace}) = grade(a) <= grade(b) ? left_contraction(a, b) : right_contraction(a, b)
function vector_left_contraction(a::SubspaceTangent, v)
    grade(a) == 0 && return constant_result(a, scalar_zero(base_space(a)))
    x = lift(a, v)
    return rebase(left_contraction(to_subspace(x), a), vector_left_contraction(a.value, x.value))
end
function vector_right_contraction(a::SubspaceTangent, v)
    grade(a) == 0 && return constant_result(a, scalar_zero(base_space(a)))
    x = lift(a, v)
    return rebase(right_contraction(a, to_subspace(x)), vector_right_contraction(a.value, x.value))
end

# duals

# The Euclidean complement of the blade with basis q and basis rates n
hodge(b::Subspace, q, n, rho) = SubspaceTangent(b, rho, [-q * (x' * basis_matrix(b)) for x in n])
# Basis, basis rates and relative weight rates of the image under the metric matrix
function metric_image(a::SubspaceTangent)
    (flat_metric(base_space(a)) || grade(a) == 0) && return basis_matrix(a.value), a.basis_rates, a.weight_rates
    m = metric(a)
    frame = m * basis_matrix(a.value)
    w = weight(a.value)
    t = from_frame(subspace(base_space(a), frame, w), w, frame, [m * n for n in a.basis_rates], a.weight_rates)
    return basis_matrix(t.value), t.basis_rates, t.weight_rates
end
ga_undual(a::SubspaceTangent, s::ScalarLike = 1.0) = hodge(ga_undual(a.value), metric_image(a)...) * s
ga_dual(a::SubspaceTangent, s::ScalarLike = 1.0) = hodge(ga_dual(a.value), metric_image(a)...) * s
hodge_dual(a::SubspaceTangent, s::ScalarLike = 1.0) = hodge(hodge_dual(a.value), basis_matrix(a.value), a.basis_rates, a.weight_rates) * s
hodge_undual(a::SubspaceTangent, s::ScalarLike = 1.0) = hodge(hodge_undual(a.value), basis_matrix(a.value), a.basis_rates, a.weight_rates) * s
complement(a::SubspaceTangent, w::ScalarLike = 1.0) = ((q, n, _) = metric_image(a); hodge(complement(a.value), q, n, zeros(direction_count(a))) * w)

# maps and projections

map_using(a::SubspaceTangent, m::AbstractMatrix{<:Real}) =
    from_frame(map_using(a.value, m), weight(a.value), m * basis_matrix(a.value), [m * n for n in a.basis_rates], a.weight_rates)
map_using(a::SubspaceTangent, f::Union{Similitude,SimilitudeTangent}) = map_subspace(lift(a, f), a)
map_using(b::BivectorTangent, f::Union{Similitude,SimilitudeTangent}) = map_bivector(lift(b, f), b)

# The pseudo-inverse of a symmetric matrix, its rates for a constant rank, and a basis of the null space
function pinv_rates(g, dg, tolerance)
    lam, v = eigen(Symmetric(g))
    big = abs.(lam) .> tolerance
    p = (v[:, big] ./ lam[big]') * v[:, big]'
    null = v[:, .!big]
    z = null * null'
    rates = [-p * d * p + (isempty(null) ? zero(p) : p * p * d * z + z * d * p * p) for d in dg]
    return p, rates, null
end
# The metric projection of the columns of x and its rates
function project_columns(a::SubspaceTangent, x, dx)
    q = basis_matrix(a.value)
    n, k = size(q)
    k == 0 && return zero(x), zero.(dx)
    k == n && return x, dx
    if flat_metric(base_space(a))
        c = q' * x
        y = q * c
        return y, [dq * c + q * (dq' * (x - y) + q' * d) for (dq, d) in zip(a.basis_rates, dx)]
    end
    m = metric(a)
    mq = m * q
    dg = [(half = mq' * dq; half + half') for dq in a.basis_rates]
    g = q' * mq
    p, dp, null = pinv_rates(0.5 * (g + g'), dg, tolerances(base_space(a)).rank * max(maximum(abs, m), maximum(abs, g)))
    if !isempty(null)
        check_null_part(a, m, mq, dg, null)
        mx = mq' * x
        c = p * mx
        return q * c, [dq * c + q * (dpk * mx + p * (dq' * (m * x) + mq' * d)) for (dq, dpk, d) in zip(a.basis_rates, dp, dx)]
    end
    # With an orthonormal basis W of the image M·Q the projection is Q (WᵀQ)⁻¹ Wᵀ. The condition number of WᵀQ is smaller than that of the Gram
    # matrix QᵀMQ.
    w, dw, _ = metric_image(a)
    cross = inv(w' * q)
    c = cross * (w' * x)
    y = q * c
    return y, [dq * c + q * (cross * (dwk' * (x - y) + w' * (d - dq * c))) for (dq, dwk, d) in zip(a.basis_rates, dw, dx)]
end
function check_null_part(a, m, mq, dg, null)
    solver = pinv(mq; rtol = 1e-12)
    size = maximum(abs, m) * largest(a.basis_rates)
    for (n, d) in zip(a.basis_rates, dg)
        moved = m * n * null
        rest = moved - mq * (solver * moved)
        largest((rest, null' * d * null)) <= COMPATIBILITY * size ||
            throw(ArgumentError("The projection onto a null blade has no derivative in a direction that leaves the null blades."))
    end
end
function project_vector(a::SubspaceTangent, v)
    x = lift(a, v)
    _, dy = project_columns(a, reshape(x.value, :, 1), [x.rates[:, k:k] for k in 1:direction_count(a)])
    return VectorTangent(x.space, project_vector(a.value, x.value), vec.(dy))
end
reject_vector(a::SubspaceTangent, v) = lift(a, v) - project_vector(a, v)
reflect_vector(a::SubspaceTangent, v) = 2.0 * project_vector(a, v) - lift(a, v)
# The image of the blade b under inside·P + outside·1
function map_basis(a::SubspaceTangent, b, r::Subspace, inside, outside)
    q = basis_matrix(b.value)
    y, dy = project_columns(a, q, b.basis_rates)
    return from_frame(r, weight(b.value), inside * y + outside * q, [inside * d + outside * n for (d, n) in zip(dy, b.basis_rates)], b.weight_rates)
end
const AnySubspace = Union{SubspaceTangent,Subspace}
project_subspace(a::SubspaceTangent, b::AnySubspace) = (c = lift(a, b); map_basis(a, c, project_subspace(a.value, c.value), 1.0, 0.0))
reject_subspace(a::SubspaceTangent, b::AnySubspace) = (c = lift(a, b); map_basis(a, c, reject_subspace(a.value, c.value), -1.0, 1.0))
reflect_subspace(a::SubspaceTangent, b::AnySubspace) = (c = lift(a, b); map_basis(a, c, reflect_subspace(a.value, c.value), 2.0, -1.0))
reflect_in_subspace(b::SubspaceTangent, mirror::AnySubspace) = reflect_subspace(lift(b, mirror), b)
signed(a::SubspaceTangent, exponent) = isodd(exponent) ? -a : a
opns_reflect_in_opns_subspace(b::SubspaceTangent, mirror::AnySubspace) = reflect_in_subspace(b, mirror)
opns_reflect_in_ipns_subspace(b::SubspaceTangent, mirror::AnySubspace) = signed(reflect_in_subspace(b, mirror), grade(b))
ipns_reflect_in_opns_subspace(b::SubspaceTangent, mirror::AnySubspace) = signed(reflect_in_subspace(b, mirror), grade(mirror) + dimensions(base_space(b)))
ipns_reflect_in_ipns_subspace(b::SubspaceTangent, mirror::AnySubspace) = signed(reflect_in_subspace(b, mirror), grade(mirror) + grade(b))
function subtract_normal(a::SubspaceTangent, v::VectorTangent, factor, r::Subspace)
    size = norm(v.value)
    x = v.value / size
    m, q = metric(a), basis_matrix(a.value)
    mx = m * x
    square = dot(x, mx)
    c = q' * mx / square
    da = map(enumerate(a.basis_rates)) do (k, dq)
        dx = v.rates[:, k] / size
        dc = (q' * (m * dx) + dq' * mx - 2.0 * dot(dx, mx) * c) / square
        dq - factor * (dx * c' + x * dc')
    end
    return from_frame(r, weight(a.value), q - factor * x * c', da, a.weight_rates)
end
reflect_in_hyperplane(a::SubspaceTangent, normal) = (v = lift(a, normal); subtract_normal(a, v, 2.0, reflect_in_hyperplane(a.value, v.value)))
project_on_hyperplane(a::SubspaceTangent, normal) = (v = lift(a, normal); subtract_normal(a, v, 1.0, project_on_hyperplane(a.value, v.value)))

# addition, join and meet

"""
    a + b

The sum of two blades of the same grade, of which at least one is a tangent. The sum of two blades is a blade for the grades 0, 1, n-1 and n.
For the other grades both blades must have the same span, and must keep it.
"""
Base.:+(a::SubspaceTangent, b::AnySubspace) = combine(a, lift(a, b), 1.0)
Base.:+(a::Subspace, b::SubspaceTangent) = combine(lift(b, a), b, 1.0)
Base.:-(a::SubspaceTangent, b::AnySubspace) = combine(a, lift(a, b), -1.0)
Base.:-(a::Subspace, b::SubspaceTangent) = combine(lift(b, a), b, -1.0)
function combine(a::SubspaceTangent, b::SubspaceTangent, s)
    r = a.value + s * b.value
    weight(a.value) == 0.0 && return s > 0 ? b : -b
    weight(b.value) == 0.0 && return a
    k, n = grade(a), dimensions(base_space(a))
    require(r, k)
    if k == 1
        v = to_vector(a) + s * to_vector(b)
        return from_frame(r, 1.0, reshape(v.value, :, 1), [v.rates[:, i:i] for i in 1:direction_count(a)], zeros(direction_count(a)))
    elseif k == n - 1
        line = to_subspace(to_vector(hodge_dual(a)) + s * to_vector(hodge_dual(b)))
        return hodge(r, basis_matrix(line.value), line.basis_rates, line.weight_rates)
    end
    q = basis_matrix(r)
    ta, tb = basis_matrix(a.value)' * q, basis_matrix(b.value)' * q
    if 0 < k < n
        largest(x * ta - y * tb for (x, y) in zip(a.basis_rates, b.basis_rates)) <= COMPATIBILITY * max(largest(a.basis_rates), largest(b.basis_rates)) ||
            throw(ArgumentError("The sum does not stay a blade, because the two spans move apart."))
    end
    wa, wb = weight(a.value) * sign(det(ta)), s * weight(b.value) * sign(det(tb))
    return SubspaceTangent(r, (wa * a.weight_rates + wb * b.weight_rates) / weight(r), [x * ta for x in a.basis_rates])
end
# The rates of an orthonormal basis q of the span of several subspaces with given bases and rates
function span_rates(q, parts)
    f = reduce(hcat, [q' * b for (b, _) in parts])
    solver = pinv(f)
    size = maximum(largest(db) for (_, db) in parts)
    return map(eachindex(parts[1][2])) do k
        d = reduce(hcat, [db[k] for (_, db) in parts])
        d -= q * (q' * d)
        n = d * solver
        largest((n * f - d,)) <= COMPATIBILITY * size ||
            throw(ArgumentError("The dimension of the join or the meet changes in this direction, so it has no derivative."))
        n
    end
end
"""
    join(a, b), meet(a, b)

The span and the intersection of two subspaces with rates, with weight 1. Their dimensions must stay the same along the directions.
"""
function Base.join(a::SubspaceTangent, b::AnySubspace)
    c = lift(a, b)
    r = join(a.value, c.value)
    zero_rates = zeros(direction_count(a))
    grade(c) == 0 && return with(a, r, zero_rates)
    grade(a) == 0 && return with(c, r, zero_rates)
    return SubspaceTangent(r, zero_rates, span_rates(basis_matrix(r), [(basis_matrix(t.value), t.basis_rates) for t in (a, c)]))
end
Base.union(a::SubspaceTangent, b::AnySubspace) = join(a, b)
function meet(a::SubspaceTangent, b::AnySubspace)
    c = lift(a, b)
    r = meet(a.value, c.value)
    q = basis_matrix(r)
    v = complement_basis(q)
    (isempty(q) || isempty(v)) && return constant_result(a, r)
    # The complement of the meet is the join of the complements.
    parts = map((a, c)) do t
        base = basis_matrix(t.value)
        rest = complement_basis(base)
        (rest, [-base * (n' * rest) for n in t.basis_rates])
    end
    return SubspaceTangent(r, zeros(direction_count(a)), [-v * (dv' * q) for dv in span_rates(v, parts)])
end
Base.intersect(a::SubspaceTangent, b::AnySubspace) = meet(a, b)

# angles and geodesics

"""
    get_principal_angles(a::SubspaceTangent, b)

The metric principal angles, in the order of the method for blades. A single angle has a derivative only where it is different from the others, from
zero and from a right angle. Zero angles that every pair of subspaces of these dimensions has keep the rate zero.
"""
function get_principal_angles(a::SubspaceTangent, b::AnySubspace)
    c = lift(a, b)
    values = get_principal_angles(a.value, c.value)
    zero_rates = zeros(direction_count(a))
    (grade(a) == 0 || grade(c) == 0) && return [scalar_from_rates(v, zero_rates) for v in values]
    x, y = euclidean_pair(a, c)
    qx, qy = basis_matrix(x.value), basis_matrix(y.value)
    f = svd(qx' * qy)
    fixed = max(0, grade(a) + grade(c) - dimensions(base_space(a)))
    order = sortperm(values)   # from the smallest angle to the largest
    out = Vector{ScalarJet}(undef, length(values))
    for (i, position) in enumerate(order)
        v = values[position]
        if i <= fixed
            out[position] = scalar_from_rates(v, zero_rates)
            continue
        end
        p, q = qx * f.U[:, i], qy * f.V[:, i]
        e, g = q - qx * (qx' * q), p - qy * (qy' * p)
        near = any(j -> 1 <= j <= length(values) && abs(v - values[order[j]]) <= 1e-10, (i - 1, i + 1))
        (norm(e) <= 1e-10 || f.S[i] <= 1e-10 || near) &&
            throw(ArgumentError("A principal angle has no derivative at zero, at a right angle, or where two angles coincide."))
        out[position] = scalar_from_rates(v,
            [-(dot(nx * f.U[:, i], e) / norm(e) + dot(ny * f.V[:, i], g) / norm(g)) for (nx, ny) in zip(x.basis_rates, y.basis_rates)])
    end
    return out
end
# Both blades in coordinates with the metric 1 or -1
function euclidean_pair(a, b)
    s = base_space(a)
    flat_metric(s) && return a, b
    is_definite(s) || throw(ArgumentError("The derivatives of principal angles are available for definite metrics only."))
    factor = Matrix(cholesky(Symmetric(is_positive_definite(s) ? metric_matrix(s) : -metric_matrix(s))).U)
    return euclidean_image(a, factor), euclidean_image(b, factor)
end
# The blade in the coordinates factor · x, where the metric is Euclidean
function euclidean_image(a, factor)
    frame = factor * basis_matrix(a.value)
    return from_frame(subspace(base_space(a), frame), 1.0, frame, [factor * n for n in a.basis_rates], zeros(direction_count(a)))
end
"""
    get_geodesic_distance(a::SubspaceTangent, b)

The root of the mean square of the principal angles. Equal angles and zero angles cause no problem. It is an error where the distance is zero or an
angle is a right angle.
"""
function get_geodesic_distance(a::SubspaceTangent, b::AnySubspace)
    c = lift(a, b)
    d = get_geodesic_distance(a.value, c.value)
    (grade(a) == 0 || grade(c) == 0) && return scalar_from_rates(d, zeros(direction_count(a)))
    return scalar_from_rates(d, distance_rates(euclidean_pair(a, c)..., d))
end
function slerp(a::SubspaceTangent, b::AnySubspace, t::ScalarLike)
    c = lift(a, b)
    v, dt = scalar_and_rates(t, direction_count(a))
    r = slerp(a.value, c.value, v)
    if !(0.0 <= v <= 1.0)   # the method for blades returns one of the ends
        x = v < 0.0 ? a : c
        return grade(x) > 0 ? rebase(x, r) : x
    end
    return SubspaceTangent(r, slerp_rates(a, c, v, dt, r)...)
end
function get_karcher_mean(blades::AbstractVector{<:SubspaceTangent}, max_iterations::Integer = 30)
    xs = [lift(blades[1], b) for b in blades]
    r = get_karcher_mean([x.value for x in xs], max_iterations)
    return SubspaceTangent(r, karcher_mean_rates(xs, r)...)
end

# ----------------------------------------------------------------------------------------------------------- similitudes

function SimilitudeTangent(normals::Union{Tuple,AbstractVector}, scale::ScalarLike = 1.0)
    i = findfirst(v -> v isa VectorTangent, normals)
    i === nothing && throw(ArgumentError("At least one normal must be a VectorTangent."))
    lead = normals[i]
    vs = [lift(lead, v) for v in normals]
    p = direction_count(lead)
    x, dx = scalar_and_rates(scale, p)
    x == 0.0 && throw(ArgumentError("A similitude needs a scaling factor other than zero."))
    s = lead.space
    m = metric_matrix(s)
    w = [zeros(size(m)) for _ in 1:p]
    # The velocity of H·S is W_H + H W_S Hᵀ, so the last normal comes first. A skew W has mᵀWm = 0, and for H = 1 - f x mᵀ this leaves
    # H W Hᵀ = W + f (x aᵀ - a xᵀ) with a = W m. No term has f², which would lose digits for a nearly null normal.
    for v in Iterators.reverse(vs)
        # The scale is a power of two, so u has no rounding error. norm_squared keeps the square of a nearly null vector accurate.
        size = 2.0^(exponent(maximum(abs, v.value)) + 1)
        u = v.value / size
        f = 2.0 / norm_squared(s, u)
        w = [wk + twice_skew((v.rates[:, k] / size - wk * (m * u)) * (f * u)') for (k, wk) in enumerate(w)]
    end
    return SimilitudeTangent(similitude(s, reduce(hcat, [v.value for v in vs]), x), dx / x, w)
end
derivative(f::SimilitudeTangent, k::Integer = 1) = similitude_rate(f.value, f.scale_rates[k], f.bivector_rates[k])
scaling_factor(f::SimilitudeTangent) = scalar_from_rates(scaling_factor(f.value), scaling_factor(f.value) * f.scale_rates)
velocities(f::SimilitudeTangent) = [s * I + w * metric(f) for (s, w) in zip(f.scale_rates, f.bivector_rates)]
const AnySimilitude = Union{SimilitudeTangent,Similitude}
function compose(f::SimilitudeTangent, g::AnySimilitude)
    h = lift(f, g)
    r = get_isometry_matrix(f.value)
    return SimilitudeTangent(compose(f.value, h.value), f.scale_rates + h.scale_rates, [a + r * b * r' for (a, b) in zip(f.bivector_rates, h.bivector_rates)])
end
Base.:*(f::SimilitudeTangent, g::AnySimilitude) = compose(f, g)
Base.:*(f::Similitude, g::SimilitudeTangent) = compose(lift(g, f), g)
Base.:/(f::SimilitudeTangent, g::AnySimilitude) = compose(f, get_inverse(lift(f, g)))
Base.:/(f::Similitude, g::SimilitudeTangent) = compose(lift(g, f), get_inverse(g))
Base.inv(f::SimilitudeTangent) = get_inverse(f)
function get_inverse(f::SimilitudeTangent)
    g = get_inverse(f.value)
    r = get_isometry_matrix(g)
    return SimilitudeTangent(g, -f.scale_rates, [-r * w * r' for w in f.bivector_rates])
end
function with_scaling_factor(f::SimilitudeTangent, s::ScalarLike)
    v, d = scalar_and_rates(s, direction_count(f))
    v == 0.0 && throw(ArgumentError("A similitude needs a scaling factor other than zero."))
    return SimilitudeTangent(with_scaling_factor(f.value, v), d / v, f.bivector_rates)
end
function map_similitude(f::SimilitudeTangent, g::AnySimilitude)
    h = lift(f, g)
    v = map_similitude(f.value, h.value)
    r, r2 = get_isometry_matrix(f.value), get_isometry_matrix(v)
    return SimilitudeTangent(v, h.scale_rates, [a + r * b * r' - r2 * a * r2' for (a, b) in zip(f.bivector_rates, h.bivector_rates)])
end
"""
    get_logarithm_bivector(f::SimilitudeTangent)

The bivector B with `exp(B) = R`, for a similitude in the image of the exponential. It is an error at a half turn, where the logarithm jumps.
"""
function get_logarithm_bivector(f::SimilitudeTangent)
    b = get_logarithm_bivector(f.value)
    generator = generator_matrix(b)
    r = get_isometry_matrix(f.value)
    # In a dense metric the stored logarithm can have an error of some tens of eps. One Newton step removes it from the rates. For a boost with a large R
    # the residual has no accurate digits, so the step is left out.
    if !is_euclidean(base_space(f)) && opnorm(r, Inf) < 10.0
        generator += logarithm_derivative(generator, r - exp(generator))
    end
    return BivectorTangent(b, logarithm_rates(generator, f.bivector_rates))
end
function map_vector(f::SimilitudeTangent, x)
    v = lift(f, x)
    y = map_vector(f.value, v.value)
    rates = get_similarity_matrix(f.value) * v.rates
    for (k, u) in enumerate(velocities(f))
        rates[:, k] += u * y
    end
    return VectorTangent(v.space, y, rates)
end
function map_subspace(f::SimilitudeTangent, a::AnySubspace)
    x = lift(f, a)
    frame = map_column_vectors(f.value, basis_matrix(x.value))
    s = get_similarity_matrix(f.value)
    return from_frame(map_subspace(f.value, x.value), weight(x.value), frame, [u * frame + s * n for (u, n) in zip(velocities(f), x.basis_rates)], x.weight_rates)
end
function map_bivector(f::SimilitudeTangent, b::AnyBivector)
    x = lift(f, b)
    v = map_bivector(f.value, x.value)
    s = get_similarity_matrix(f.value)
    return BivectorTangent(v, [s * r * s' + twice_skew(u * coefficients_matrix(v)) for (u, r) in zip(velocities(f), x.rates)])
end
(f::SimilitudeTangent)(x::Union{VectorTangent,AbstractVector{<:Real}}) = map_vector(f, x)
(f::SimilitudeTangent)(a::AnySubspace) = map_subspace(f, a)
(f::SimilitudeTangent)(b::AnyBivector) = map_bivector(f, b)
(f::SimilitudeTangent)(g::AnySimilitude) = map_similitude(f, g)
map_vector(f::Similitude, x::VectorTangent) = map_vector(lift(x, f), x)

# A constant as the first argument
for f in (:inner_product, :left_contraction, :right_contraction, :symmetric_inner_product, :outer_product, :project_subspace, :reject_subspace, :reflect_subspace,
    :reflect_in_subspace, :meet, :get_principal_angles, :get_geodesic_distance)
    @eval $f(a::Subspace, b::SubspaceTangent) = $f(lift(b, a), b)
end
Base.join(a::Subspace, b::SubspaceTangent) = join(lift(b, a), b)
for f in (:project_vector, :reject_vector, :reflect_vector, :vector_left_contraction, :vector_right_contraction)
    @eval $f(a::Subspace, x::VectorTangent) = $f(lift(x, a), x)
end
for f in (:inner_product, :commutator)
    @eval $f(a::Bivector, b::BivectorTangent) = $f(lift(b, a), b)
end
apply_matrix(b::Bivector, x::VectorTangent) = apply_matrix(lift(x, b), x)
map_subspace(f::Similitude, a::SubspaceTangent) = map_subspace(lift(a, f), a)
map_bivector(f::Similitude, b::BivectorTangent) = map_bivector(lift(b, f), b)
map_similitude(f::Similitude, g::SimilitudeTangent) = map_similitude(lift(g, f), g)
compose(f::Similitude, g::SimilitudeTangent) = compose(lift(g, f), g)
