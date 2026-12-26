# Symmetry groups: compact groups that act on ℝᴰ by orthogonal matrices.

# ------------------------------------------------------------------------------------------- small matrix functions

# exp(±2πi e / n) for integer exponents, which are reduced modulo n first so that large ones keep their accuracy
unit_root(n::Integer, e::Integer, sign::Integer = 1) = cispi(sign * 2 * mod(e, n) / n)

"""
    realify(m)

The real matrix `[Re M  −Im M; Im M  Re M]` that acts on `[real(u); imag(u)]` as M acts on u.
"""
realify(m::AbstractMatrix) = [real(m) -imag(m); imag(m) real(m)]

"""The vector `[real(z); imag(z)]` of a phasor vector."""
to_realified(z::AbstractVector) = [real(z); imag(z)]

"""The inverse of [`to_realified`](@ref)."""
function from_realified(u::AbstractVector{<:Real})
    iseven(length(u)) || throw(DimensionMismatch("A phasor vector in real form has an even length."))
    n = length(u) ÷ 2
    return complex.(u[1:n], u[n+1:end])
end

"""J on ℝ²ⁿ: multiplication of a phasor vector by i. `J² = −I`."""
quarter_turn_matrix(n::Integer) = [zeros(n, n) -eye(n); eye(n) zeros(n, n)]

"""K on ℝ²ⁿ: complex conjugation of a phasor vector. It anticommutes with J."""
conjugation_matrix(n::Integer) = Matrix(Diagonal([ones(n); -ones(n)]))

"""The matrix P with `(P u)ᵢ = uᵢ₋₁`: phase a goes to b, b to c, and so on."""
cyclic_shift_matrix(n::Integer) = circshift(eye(n), (1, 0))

"""The matrix R with `(R u)ᵢ = u₋ᵢ`, for indices from 0 modulo n: phase a stays and the order of the phases is reversed."""
reversal_matrix(n::Integer) = eye(n)[[mod(-i, n) + 1 for i in 0:n-1], :]

commutator_of(a, x) = a * x - x * a

# ------------------------------------------------------------------------------------------- groups

"""
    SymmetryGroup

A compact group that acts on ℝᴰ by orthogonal matrices. Every group has

- [`dimension`](@ref)`(group)`: D,
- [`generators`](@ref)`(group)`: matrices X so that A commutes with the group exactly if `A X = X A` for all of them,
- [`average`](@ref)`(group, A)`: the mean of `g A g⁻¹` over the group (Haar average).
"""
abstract type SymmetryGroup end

"""
    dimension(group)

The dimension D of the space on which a [`SymmetryGroup`](@ref) acts.
"""
dimension(g::SymmetryGroup) = size(first(generators(g)), 1)

"""
    generators(group)

The matrices that an operator must commute with: generators of a finite group, or of the Lie algebra of a connected group.
"""
generators(g::SymmetryGroup) = g.generators

"""
    average(group, A)

The mean of `g A g⁻¹` over the group. It is the orthogonal projection of A, in the Frobenius inner product, onto the operators that
commute with the group (Theorem 2).
"""
function average end

Base.show(io::IO, g::SymmetryGroup) = print(io, nameof(typeof(g)), "(\"", g.name, "\")")

check_operator(g::SymmetryGroup, a::AbstractMatrix{<:Real}) = size(a) == (dimension(g), dimension(g)) ? Matrix{Float64}(a) :
    throw(DimensionMismatch("The operator must be a $(dimension(g)) × $(dimension(g)) matrix."))

"""
    FiniteMatrixGroup(name, generators; max_order = 20000)

The finite group of all products of some orthogonal matrices. `elements` is the list of its matrices, and `length(group)` its order.
"""
struct FiniteMatrixGroup <: SymmetryGroup
    name::String
    generators::Vector{Matrix{Float64}}
    elements::Vector{Matrix{Float64}}
    function FiniteMatrixGroup(name, generators; max_order::Integer = 20000)
        isempty(generators) && throw(ArgumentError("At least one generator is needed."))
        gens = [Matrix{Float64}(g) for g in generators]
        # Products are the same element if they agree to 9 digits; adding 0.0 turns −0 into 0.
        key(m) = round.(m; digits = 9) .+ 0.0
        elements = [eye(size(gens[1], 1))]
        known = Set([key(elements[1])])
        next = 1
        while next <= length(elements)
            for x in gens
                product = x * elements[next]
                key(product) in known && continue
                push!(known, key(product))
                push!(elements, product)
                length(elements) > max_order && throw(ArgumentError("The group '$name' has more than $max_order elements."))
            end
            next += 1
        end
        return new(name, gens, elements)
    end
end
Base.length(g::FiniteMatrixGroup) = length(g.elements)
average(g::FiniteMatrixGroup, a::AbstractMatrix{<:Real}) = (m = check_operator(g, a); sum(x * m * x' for x in g.elements) / length(g))

"""
    character_prediction(group::FiniteMatrixGroup)

The mean of `tr(g)²`, which is the dimension of the space of operators that commute with the group.
"""
character_prediction(g::FiniteMatrixGroup) = sum(x -> tr(x)^2, g.elements) / length(g)

"""
    CircleGroup(name, J)

The group `{exp(φJ)}` of a matrix with `J² = −I`. The average is the part of an operator that commutes with J.
"""
struct CircleGroup <: SymmetryGroup
    name::String
    generators::Vector{Matrix{Float64}}
    function CircleGroup(name, j::AbstractMatrix{<:Real})
        norm(j * j + I) <= 1e-9 || throw(ArgumentError("J must satisfy J² = −I."))
        return new(name, [Matrix{Float64}(j)])
    end
end
average(g::CircleGroup, a::AbstractMatrix{<:Real}) = complex_linear_part(check_operator(g, a), g.generators[1])

"""
    RotationGroup(n)

The group SO(n) on ℝⁿ. For n ≥ 3 only multiples of the identity commute with it (Corollary 1.1). Alias: `special_orthogonal(n)`.
"""
struct RotationGroup <: SymmetryGroup
    name::String
    generators::Vector{Matrix{Float64}}
    function RotationGroup(n::Integer)
        n >= 2 || throw(ArgumentError("SO(n) needs n ≥ 2."))
        return new("SO($n) on ℝ^$n", [plane_generator(n, i, j) for i in 1:n for j in i+1:n])
    end
end
# The infinitesimal rotation from e_i to e_j
plane_generator(n, i, j) = (x = zeros(n, n); x[i, j] = -1.0; x[j, i] = 1.0; x)

function average(g::RotationGroup, a::AbstractMatrix{<:Real})
    m, n = check_operator(g, a), dimension(g)
    return n >= 3 ? tr(m) / n * eye(n) : complex_linear_part(m, g.generators[1])
end

"""
    TorusGroup(m)

The rotations of ℝ²ᵐ in the m coordinate planes `(e₂ₚ₋₁, e₂ₚ)`, each by its own angle (Corollary 1.2). Alias: `tops_torus(m)`.
"""
struct TorusGroup <: SymmetryGroup
    name::String
    generators::Vector{Matrix{Float64}}
    function TorusGroup(planes::Integer)
        planes >= 1 || throw(ArgumentError("At least one plane is needed."))
        return new("SO(2)^$planes on ℝ^$(2planes)", [plane_generator(2planes, 2p - 1, 2p) for p in 1:planes])
    end
end
function average(g::TorusGroup, a::AbstractMatrix{<:Real})
    m, out = check_operator(g, a), zeros(size(a))
    for p in 1:length(g.generators)
        s = 2p-1:2p
        out[s, s] = complex_linear_part(m[s, s], [0.0 -1.0; 1.0 0.0])
    end
    return out
end

"""
    ProductGroup(first, second, name = …)

The group of all products of two symmetries of the same space that commute with each other. The average is the average of the averages.
"""
struct ProductGroup{A<:SymmetryGroup,B<:SymmetryGroup} <: SymmetryGroup
    name::String
    first::A
    second::B
    function ProductGroup(a::A, b::B, name = "$(a.name) × $(b.name)") where {A<:SymmetryGroup,B<:SymmetryGroup}
        dimension(a) == dimension(b) || throw(DimensionMismatch("Both groups must act on the same space."))
        return new{A,B}(name, a, b)
    end
end
generators(g::ProductGroup) = [generators(g.first); generators(g.second)]
average(g::ProductGroup, a::AbstractMatrix{<:Real}) = average(g.first, average(g.second, a))

"""
    PermutationGroup(n)

All permutations of the coordinates of ℝⁿ. For n ≥ 2, only the matrices `a I + b 1 1ᵀ` commute with them. Alias: `phase_permutations(n)`.
"""
struct PermutationGroup <: SymmetryGroup
    name::String
    generators::Vector{Matrix{Float64}}
    function PermutationGroup(n::Integer)
        n >= 2 || throw(ArgumentError("At least two coordinates are needed."))
        return new("S$n on ℝ^$n", [cyclic_shift_matrix(n), eye(n)[[2; 1; 3:n], :]])
    end
end
function average(g::PermutationGroup, a::AbstractMatrix{<:Real})
    m, n = check_operator(g, a), dimension(g)
    diagonal, others = tr(m) / n, (sum(m) - tr(m)) / (n * (n - 1))
    return fill(others, n, n) + (diagonal - others) * eye(n)
end

"""
    LiftedChannelGroup(channel_group, T)

A group that acts on the channels of a signal, in the same way on each of the T samples. Alias: `lift_to_signals`.
"""
struct LiftedChannelGroup{G<:SymmetryGroup} <: SymmetryGroup
    name::String
    channel_group::G
    period::Int
    LiftedChannelGroup(g::G, period::Integer) where {G<:SymmetryGroup} = new{G}("$(g.name) lifted to signals (T = $period)", g, period)
end
dimension(g::LiftedChannelGroup) = g.period * dimension(g.channel_group)
generators(g::LiftedChannelGroup) = [kron(eye(g.period), x) for x in generators(g.channel_group)]
function average(g::LiftedChannelGroup, a::AbstractMatrix{<:Real})
    m, n = check_operator(g, a), dimension(g.channel_group)
    out = zeros(size(m))
    for s in 1:n:size(m, 2), t in 1:n:size(m, 1)
        out[t:t+n-1, s:s+n-1] = average(g.channel_group, m[t:t+n-1, s:s+n-1])
    end
    return out
end

# ------------------------------------------------------------------------------------------- symmetries of the channels

"""The cyclic shifts of n channels on ℝⁿ. The circulant matrices commute with it (dimension n)."""
cyclic_channel_shift(n::Integer) = FiniteMatrixGroup("ℤ$n on ℝ^$n", [cyclic_shift_matrix(n)])

"""The cyclic shifts of n phases on phasors ℝ²ⁿ, without J. The class has the dimension 4n."""
cyclic_phase_shift(n::Integer) = FiniteMatrixGroup("ℤ$n on ℝ^$(2n)", [kron(eye(2), cyclic_shift_matrix(n))])

"""The multiplication of phasors by `exp(iφ)`. The complex linear maps commute with it (dimension 2n²)."""
quarter_turn(n::Integer) = CircleGroup("U(1)_J on ℝ^$(2n)", quarter_turn_matrix(n))

"""The group of complex conjugation on phasors ℝ²ⁿ."""
phasor_conjugation(n::Integer) = FiniteMatrixGroup("⟨K⟩ on ℝ^$(2n)", [conjugation_matrix(n)])

"""Cyclic shifts and quarter turns: balanced circuits, with one complex gain for each sequence (dimension 2n)."""
cyclic_phase_shift_with_quarter_turn(n::Integer) = ProductGroup(cyclic_phase_shift(n), quarter_turn(n), "ℤ$n × U(1)_J on ℝ^$(2n)")

"""
    cyclic_phase_shift_with_quarter_turn_and_conjugation(n)

Cyclic shifts, quarter turns and conjugation: the real circulant matrices, with conjugate gains for the sequences k and n − k (dimension n). It is
built from the powers of J instead of
all `exp(φJ)`, which have the same average.
"""
cyclic_phase_shift_with_quarter_turn_and_conjugation(n::Integer) = FiniteMatrixGroup("ℤ$n × U(1)_J × ⟨K⟩ on ℝ^$(2n)",
    [kron(eye(2), cyclic_shift_matrix(n)), quarter_turn_matrix(n), conjugation_matrix(n)])

"""Alias of [`RotationGroup`](@ref)."""
special_orthogonal(n::Integer) = RotationGroup(n)
"""Alias of [`TorusGroup`](@ref)."""
tops_torus(planes::Integer) = TorusGroup(planes)

"""All permutations of n phases: devices that treat every pair of phases in the same way."""
phase_permutations(n::Integer) = PermutationGroup(n)

"""
    dual_three_phase(reciprocal = false)

Two three-phase windings a₁b₁c₁ and a₂b₂c₂ whose axes are 30° apart, on the six phase quantities.

A turn by 30° maps a₁ to a₂, and a₂ to −c₁, because the axis at 60° is opposite to the one at 240°. The group has 12 elements and three planes: one
for the fundamental and the harmonics 12k ± 1, one for the harmonics 12k ± 5, and one for the zero sequences and the harmonics 12k ± 3. With
`reciprocal` the group also has the reflection that keeps the axis of a₁.
"""
function dual_three_phase(reciprocal::Bool = false)
    angles = [0, 120, 240, 30, 150, 270]
    turn(images) = [(d = mod(a - b, 360); d == 0 ? 1.0 : d == 180 ? -1.0 : 0.0) for a in angles, b in images]
    generators = reciprocal ? [turn(angles .+ 30), turn(-angles)] : [turn(angles .+ 30)]
    return FiniteMatrixGroup("dual three-phase windings" * (reciprocal ? " with reflection" : ""), generators)
end

# ------------------------------------------------------------------------------------------- symmetries of time

"""The time shifts of a signal with period T and N channels. The periodic convolutions commute with it (Theorem 3)."""
time_shift(period::Integer, channels::Integer) =
    FiniteMatrixGroup("ℤ$period time shifts (N = $channels)", [kron(cyclic_shift_matrix(period), eye(channels))])

"""
    twisted_shift_matrix(T, base_bin, s)

The complex matrix of `(T_s z)(t) = exp(iω₀s) z(t − s)` with `ω₀ = 2π base_bin / T`.
"""
twisted_shift_matrix(period::Integer, base_bin::Integer, s::Integer) = circshift(eye(period), (s, 0)) * unit_root(period, base_bin * s)

"""The twisted shifts on a complex signal in real form ℝ²ᵀ: the time shifts as seen in a rotating frame."""
twisted_time_shift(period::Integer, base_bin::Integer) =
    FiniteMatrixGroup("twisted shifts (ω₀ at bin $base_bin) on ℂ^$period", [realify(twisted_shift_matrix(period, base_bin, 1))])

"""The time shift by s samples of a complex signal in real form ℝ²ᵀ."""
plain_shift_on_complex_signal(period::Integer, s::Integer) = realify(twisted_shift_matrix(period, 0, s))

"""Alias of [`LiftedChannelGroup`](@ref)."""
lift_to_signals(g::SymmetryGroup, period::Integer) = LiftedChannelGroup(g, period)

"""A channel symmetry together with all time shifts, the symmetry of Theorem 3."""
channel_and_time(g::SymmetryGroup, period::Integer) =
    ProductGroup(lift_to_signals(g, period), time_shift(period, dimension(g)), "$(g.name) × ℤ$period")
