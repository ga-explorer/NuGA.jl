# The decomposition of a space into the modes of any symmetry group, computed numerically (Theorem 1).
#
# A mode is one kind of irreducible piece of the space with all its copies. The bases of the copies are chosen so that the group acts by the same
# matrix on each of them. An operator that commutes with the group is then one small matrix for each mode, with real, complex or quaternion entries.

"""
    Mode

All copies of one irreducible piece, from a [`ModeDecomposition`](@ref).

- `type`: the numbers that commute with the group on one piece, an [`IrreducibleType`](@ref).
- `basis`: `basis[:, a, i]` is the vector i of the copy a. The vectors are orthonormal, and the group acts on i in the same way for every a. For
  complex and quaternion modes the vectors i come in groups `v, Iv` or `v, Iv, Jv, Kv`.

See [`multiplicity`](@ref), [`irrep_dimension`](@ref), [`block_size`](@ref), [`repetitions`](@ref), [`block`](@ref), [`mode_operator`](@ref),
[`mode_coordinates`](@ref) and [`projector`](@ref).
"""
struct Mode
    type::IrreducibleType
    basis::Array{Float64,3}
end

"""The number m of copies of the irreducible piece."""
multiplicity(m::Mode) = size(m.basis, 2)
"""The real dimension of the irreducible piece."""
irrep_dimension(m::Mode) = size(m.basis, 3)
"""The number of rows of [`block`](@ref): m, or 2m for a quaternion mode."""
block_size(m::Mode) = multiplicity(m) * (m.type == QUATERNIONIC ? 2 : 1)
"""How often an operator of the class repeats its block."""
repetitions(m::Mode) = irrep_dimension(m) ÷ Int(m.type)
"""The mode as a term of Theorem 1, an [`IsotypicComponent`](@ref)."""
component(m::Mode) = IsotypicComponent(lowercase(string(m.type)) * " mode", m.type, irrep_dimension(m), multiplicity(m))
Base.show(io::IO, m::Mode) = print(io, "Mode(", m.type, ", irrep_dimension = ", irrep_dimension(m), ", multiplicity = ", multiplicity(m), ")")

"""
    analysis(mode)

The matrices Uᵢ of the coordinates `zᵢ = Uᵢ x`, one for each repetition.

An operator of the class maps every zᵢ to `B zᵢ` with the same block B. The coordinates are real for a real mode and complex otherwise.
"""
function analysis(m::Mode)
    e(i) = permutedims(m.basis[:, :, i])
    d = irrep_dimension(m)
    m.type == REAL && return [e(i) for i in 1:d]
    m.type == COMPLEX && return [e(i) + im * e(i + 1) for i in 1:2:d]
    # A quaternion x₀ + x₁i + x₂j + x₃k is z₁ + j z₂ with z₁ = x₀ + x₁i and z₂ = x₂ − x₃i.
    return [[e(i) + im * e(i + 1); e(i + 2) - im * e(i + 3)] for i in 1:4:d]
end

"""The coordinates of a vector in a mode, one column for each repetition."""
mode_coordinates(m::Mode, x::AbstractVector) = reduce(hcat, [u * x for u in analysis(m)])
"""The part of a vector in a mode, from its [`mode_coordinates`](@ref)."""
mode_vector(m::Mode, z::AbstractMatrix) = sum(real(u' * z[:, i]) for (i, u) in enumerate(analysis(m)))

"""
    block(mode, matrix)

The transfer block of the nearest operator of the class. It is real, complex, or complex with 2 × 2 quaternion parts.
"""
function block(m::Mode, a::AbstractMatrix{<:Real})
    u = analysis(m)
    b = sum(v * a * v' for v in u) / (length(u) * (m.type == REAL ? 1 : 2))
    m.type == QUATERNIONIC || return b
    k = multiplicity(m)
    first, second = 1:k, k+1:2k
    return quaternion_block(0.5 * (b[first, first] + conj(b[second, second])), 0.5 * (b[second, first] - conj(b[first, second])))
end
quaternion_block(p, q) = [p -conj(q); q conj(p)]

"""The matrix over ℝ, ℂ or ℍ of the nearest operator of the class. The last index counts the parts 1, i, j and k."""
function coefficients(m::Mode, a::AbstractMatrix{<:Real})
    b, k = block(m, a), multiplicity(m)
    m.type == REAL && return reshape(b, k, k, 1)
    p = b[1:k, 1:k]
    m.type == COMPLEX && return cat(real(p), imag(p); dims = 3)
    q = b[k+1:2k, 1:k]
    return cat(real(p), imag(p), real(q), -imag(q); dims = 3)
end
"""The transfer block with the given matrix over ℝ, ℂ or ℍ, the inverse of [`coefficients`](@ref)."""
function block_of(m::Mode, c::AbstractArray{<:Real,3})
    m.type == REAL && return c[:, :, 1]
    p = complex.(c[:, :, 1], c[:, :, 2])
    return m.type == COMPLEX ? p : quaternion_block(p, complex.(c[:, :, 3], -c[:, :, 4]))
end

"""
    mode_operator(mode, block)
    mode_operator(modes::ModeDecomposition, blocks)

The operator on the whole space with this block, and zero on the other modes. The second form takes one block for each mode.
"""
mode_operator(m::Mode, b::AbstractMatrix) = sum(real(u' * b * u) for u in analysis(m))
"""The orthogonal projection onto the mode."""
projector(m::Mode) = (e = reshape(m.basis, size(m.basis, 1), :); e * e')
"""The real basis of each repetition. Operators of the class map its span to itself, and no smaller subspace exists."""
real_bases(m::Mode) = [m.type == REAL ? permutedims(u) : [transpose(real(u)) transpose(imag(u))] for u in analysis(m)]

"""
    ModeDecomposition(group)

The modes of a symmetry group, as a list of [`Mode`](@ref).

It works for every [`SymmetryGroup`](@ref), also for your own [`FiniteMatrixGroup`](@ref). The order of the modes depends only on the group: small
pieces first, and pieces on which the generators have large traces first. The bases inside a mode are not unique.

```jldoctest
julia> using NuGA.Symmetry

julia> [(Int(m.type), irrep_dimension(m), multiplicity(m)) for m in ModeDecomposition(cyclic_channel_shift(3))]
2-element Vector{Tuple{Int64, Int64, Int64}}:
 (1, 1, 1)
 (2, 2, 1)
```
"""
struct ModeDecomposition{G<:SymmetryGroup}
    group::G
    modes::Vector{Mode}
end
function ModeDecomposition(group::SymmetryGroup)
    rng, n = MersenneTwister(1), dimension(group)
    uniform() = 2 .* rand(rng, n, n) .- 1
    # The eigenspaces of a random symmetric operator of the class are irreducible, because equal eigenvalues are unlikely.
    best_cuts, best_gap, vectors = Int[], -1.0, eye(n)
    for _ in 1:4
        a = uniform()
        f = eigen(symmetric_of(average(group, a + a')))
        steps = diff(f.values)
        cuts = findall(>(1e-9 * max(1.0, maximum(abs, f.values))), steps)
        gap = minimum(steps[cuts]; init = Inf)
        (length(cuts), gap) > (length(best_cuts), best_gap) && ((best_cuts, best_gap, vectors) = (cuts, gap, f.vectors))
    end
    # The same operator with the eigenvalues 0, 1, 2, … has larger gaps, and so more accurate eigenspaces.
    labels = [count(<(i), best_cuts) for i in 1:n]
    vectors = eigen(symmetric_of(average(group, (vectors .* labels') * vectors'))).vectors
    left = [vectors[:, labels.==k] for k in 0:length(best_cuts)]
    tests = [average(group, uniform()) for _ in 1:3]
    modes = Mode[]
    while !isempty(left)
        first_piece, rest = left[1], Matrix{Float64}[]
        copies = [first_piece]
        for w in left[2:end]
            links = size(w) == size(first_piece) ? [w' * t * first_piece for t in tests] : [zeros(1, 1)]
            link = argmax(norm, links)
            if opnorm(link) > 1e-6
                # A map between irreducible pieces that commutes with the group is a multiple of an orthogonal matrix.
                f = svd(link)
                push!(copies, w * f.U * f.Vt)
            else
                push!(rest, w)
            end
        end
        left = rest
        push!(modes, create_mode(group, copies, tests))
    end
    result = ModeDecomposition(group, sort!(modes; by = m -> mode_order(group, m)))
    link = maximum(maximum(abs, commutator_of(tests[1], g)) for g in generators(group))
    (defect(result, tests[1]) > 1e-9 || link > 1e-9) &&
        throw(ArgumentError("the modes could not be separated. The average of the group does not fit its generators."))
    return result
end
symmetric_of(a) = Symmetric(0.5 * (a + a'))

function create_mode(group, copies, tests)
    first_piece = copies[1]
    d = size(first_piece, 2)
    units = Matrix{Float64}[]
    for t in tests
        x = first_piece' * (t - t') * first_piece
        for u in units
            x -= u * (dot(u, x) / d)
        end
        s = norm(x) / sqrt(d)
        s > 1e-6 && push!(units, x / s)
    end
    type = isempty(units) ? REAL : length(units) == 1 ? COMPLEX : QUATERNIONIC
    turn = eye(d)
    if type != REAL
        i = units[1]
        if type == COMPLEX
            # The sign of i: the first generator that turns the piece turns it from v to Iv.
            angles = [dot(i, first_piece' * g * first_piece) for g in generators(group)]
            k = findfirst(a -> abs(a) > 1e-9 * d, angles)
            k !== nothing && angles[k] < 0 && (i = -i)
            family = [eye(d), i]
        else
            family = [eye(d), i, units[2], i * units[2]]
        end
        turn = zeros(d, 0)
        while size(turn, 2) < d
            free = eye(d) - turn * turn'
            v = normalize(free[:, argmax(diag(free))])
            turn = [turn stack(f * v for f in family)]
        end
    end
    return Mode(type, permutedims(stack(w * turn for w in copies), (1, 3, 2)))
end

function mode_order(group, m::Mode)
    first_piece = m.basis[:, 1, :]
    traces = [round(-tr(first_piece' * g * first_piece); digits = 6) + 0.0 for g in generators(group)]
    turns = m.type == COMPLEX ? [round(-sum(first_piece[:, 2:2:end] .* (g * first_piece[:, 1:2:end])); digits = 6) + 0.0 for g in generators(group)] :
            Float64[]
    return (irrep_dimension(m), traces, turns)
end

"""The terms of Theorem 1, for [`schur_prediction`](@ref)."""
components(d::ModeDecomposition) = component.(d.modes)
"""
    dimension(modes::ModeDecomposition)

The dimension of the operator class, Σ m² dim 𝔻.
"""
dimension(d::ModeDecomposition) = schur_prediction(components(d))
"""The transfer [`block`](@ref) of each mode, for the nearest operator of the class."""
blocks(d::ModeDecomposition, a::AbstractMatrix{<:Real}) = [block(m, a) for m in d.modes]
mode_operator(d::ModeDecomposition, parts) = sum(mode_operator(m, b) for (m, b) in zip(d.modes, parts))
"""The largest entry of a matrix minus its nearest operator of the class, relative to the largest entry of the matrix."""
function defect(d::ModeDecomposition, a::AbstractMatrix{<:Real})
    s = maximum(abs, a; init = 0.0)
    return s > 0 ? maximum(abs, a - mode_operator(d, blocks(d, a))) / s : 0.0
end
Base.iterate(d::ModeDecomposition, state...) = iterate(d.modes, state...)
Base.length(d::ModeDecomposition) = length(d.modes)
Base.eltype(::Type{<:ModeDecomposition}) = Mode
Base.getindex(d::ModeDecomposition, i) = d.modes[i]
Base.firstindex(d::ModeDecomposition) = 1
Base.lastindex(d::ModeDecomposition) = length(d)
Base.show(io::IO, d::ModeDecomposition) = print(io, "ModeDecomposition(\"", d.group.name, "\", ", d.modes, ")")
"""The modes of a group, or the argument itself if it is a decomposition."""
modes_of(d::ModeDecomposition) = d
modes_of(g::SymmetryGroup) = ModeDecomposition(g)
