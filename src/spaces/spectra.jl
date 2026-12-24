# Eigenspaces of linear maps from the real Schur form.
#
# Eigenvalues that belong together (a repeated or defective eigenvalue) are first collected into clusters. The invariant
# subspace of a cluster comes from a reordered Schur form, which is orthogonal and therefore stable.

struct SpectralEntry
    start::Int          # first Schur column, or 0 for an eigenvalue of a 2×2 block with two real eigenvalues
    size::Int
    re::Float64
    im::Float64
    block::Int
end

struct SpectralCluster
    multiplicity::Int
    re::Float64
    im::Float64
    can_reorder::Bool
    entries::Vector{Int}
end

struct SpectralAnalysis
    a::Matrix{Float64}
    t::Matrix{Float64}
    q::Matrix{Float64}
    entries::Vector{SpectralEntry}
    clusters::Vector{SpectralCluster}
    is_block_diagonal::Bool
end

function analyze_spectrum(a::Mat, tol::Tolerances)
    n = size(a, 1)
    a_norm = norm(a)
    isfinite(a_norm) || throw(ArgumentError("Matrix contains NaN or infinity."))
    t, q = real_schur(a)
    sizes = elementary_block_sizes(t)
    starts = cumsum([1; sizes[1:end-1]])
    ranges = [k:k+m-1 for (k, m) in zip(starts, sizes)]
    row_coupling = [norm(view(t, r, last(r)+1:n)) for r in ranges]
    column_coupling = [norm(view(t, 1:first(r)-1, r)) for r in ranges]
    # A defective eigenvalue splits by about the cube root of the rounding error times the coupling.
    defect(coupling) = 4.0 * cbrt(eps() * a_norm * coupling^2)
    inner_coupling(r) = length(r) == 1 ? 0.0 : abs(t[r[1], r[2]]) + abs(t[r[2], r[1]])

    entries = SpectralEntry[]
    is_normal_form = true
    departure = sum(abs2, row_coupling; init = 0.0)
    for (b, r) in enumerate(ranges)
        if length(r) == 1
            push!(entries, SpectralEntry(first(r), 1, t[r[1], r[1]], 0.0, b))
            continue
        end
        ta, tb, tc, td = t[r[1], r[1]], t[r[1], r[2]], t[r[2], r[1]], t[r[2], r[2]]
        mid, half = 0.5 * (ta + td), 0.5 * (ta - td)
        disc = half^2 + tb * tc
        if disc < 0.0
            departure += (tb + tc)^2 + (ta - td)^2
            im = sqrt(-disc)
            push!(entries, SpectralEntry(first(r), 2, mid, 2.0 * im <= defect(inner_coupling(r)) ? 0.0 : im, b))
        else
            root = sqrt(disc)
            push!(entries, SpectralEntry(0, 1, mid + root, 0.0, b), SpectralEntry(0, 1, mid - root, 0.0, b))
            is_normal_form = false
        end
    end

    rho = maximum(e -> hypot(e.re, e.im), entries; init = 0.0)
    base_tolerance = tol.equivalence * max(1.0, rho)
    function linked(x::SpectralEntry, y::SpectralEntry)
        d = max(abs(x.re - y.re), abs(x.im - y.im))
        d <= base_tolerance && return true
        lo, hi = minmax(x.block, y.block)
        return d <= defect(lo == hi ? inner_coupling(ranges[lo]) : max(row_coupling[lo], column_coupling[hi]))
    end

    clusters = SpectralCluster[]
    seen = falses(length(entries))
    for first_entry in eachindex(entries)
        seen[first_entry] && continue
        seen[first_entry] = true
        members, stack = Int[], [first_entry]
        while !isempty(stack)
            current = pop!(stack)
            push!(members, current)
            for c in eachindex(entries)
                if !seen[c] && linked(entries[current], entries[c])
                    seen[c] = true
                    push!(stack, c)
                end
            end
        end
        push!(clusters, summarize_cluster(entries, sort!(members), base_tolerance))
    end
    is_diagonal_form = is_normal_form && sqrt(departure) <= max(1e3 * eps() * n, tol.equivalence) * max(a_norm, 1.0)
    return SpectralAnalysis(a, t, q, entries, clusters, is_diagonal_form)
end

function summarize_cluster(entries, members, base_tolerance)
    es = entries[members]
    m = sum(e.size for e in es)
    re = sum(e.re * e.size for e in es) / m
    im = any(e -> e.im == 0.0, es) ? 0.0 : sum(e.im * e.size for e in es) / m
    return SpectralCluster(m, re, im <= base_tolerance ? 0.0 : im, all(e -> e.start > 0, es), members)
end

cluster_spread(sp::SpectralAnalysis, c::SpectralCluster) =
    maximum(i -> max(abs(sp.entries[i].re - c.re), abs(sp.entries[i].im - c.im)), c.entries)

schur_columns(sp::SpectralAnalysis, c::SpectralCluster) =
    sp.q[:, reduce(vcat, [collect(e.start:e.start+e.size-1) for e in sp.entries[c.entries]])]

# Basis of the invariant subspace of a cluster and the map restricted to it, or nothing
function leading_invariant_subspace(sp::SpectralAnalysis, c::SpectralCluster)
    c.can_reorder || return nothing
    select = falses(size(sp.t, 1))
    for i in c.entries
        select[sp.entries[i].start] = true
    end
    r = order_real_schur(sp.t, sp.q, select)
    r === nothing && return nothing
    m = c.multiplicity
    return r[1][:, 1:m], r[2][1:m, 1:m]
end

# (A − λ)(A − λ̄) as a real matrix, or A − λ for a real eigenvalue
function eigenvalue_polynomial(a::Mat, re::Real, im::Real)
    shifted = a - re * I
    return im == 0.0 ? shifted : shifted * shifted + im^2 * I
end

# Null space of a power of the polynomial, for clusters that the Schur form cannot separate
function generalized_eigenspace_basis(a::Mat, c::SpectralCluster)
    n, m = size(a, 1), c.multiplicity
    m >= n && return eye(n)
    p = eigenvalue_polynomial(a, c.re, c.im)
    max_power = c.im == 0.0 ? m : max(1, m ÷ 2)
    power = p
    for exponent in 1:max_power
        f = svd(power)
        (exponent == max_power || f.S[n-m+1] <= 1e-8 * max(f.S[1], TINY)) && return f.V[:, n-m+1:end]
        power = power * p
        size = opnorm(power, Inf)
        size > 0.0 && isfinite(size) && (power /= size)
    end
end

const Eigenspaces{S} = Vector{Pair{ComplexF64,Subspace{S}}}

function add_or_merge!(result, s::Space, key::ComplexF64, basis::Mat)
    i = findfirst(p -> first(p) == key, result)
    if i === nothing
        push!(result, key => subspace(s, basis, 1.0; assume_orthonormal = true))
    else
        result[i] = key => subspace(s, [basis_matrix(last(result[i])) basis])
    end
end

"""
    get_generalized_eigenspaces(space, A) -> Vector{Pair{ComplexF64, Subspace}}

The invariant subspaces of the generalized eigenvalues of A, whose dimensions add up to n. A pair of complex eigenvalues is
listed once, with a positive imaginary part. Also called `get_invariant_eigenspaces`.
"""
function get_generalized_eigenspaces(s::S, linear_map) where {S<:Space}
    a = check_square(s, linear_map)
    sp = analyze_spectrum(a, tolerances(s))
    result = Eigenspaces{S}()
    for c in sp.clusters
        if sp.is_block_diagonal
            basis = schur_columns(sp, c)
        else
            leading = leading_invariant_subspace(sp, c)
            basis = leading === nothing ? generalized_eigenspace_basis(a, c) : leading[1]
        end
        add_or_merge!(result, s, complex(c.re, c.im), basis)
    end
    return result
end
const get_invariant_eigenspaces = get_generalized_eigenspaces

function standard_eigenspace_basis(sp::SpectralAnalysis, c::SpectralCluster, rank_tolerance::Real, scale::Real)
    sp.is_block_diagonal && return schur_columns(sp, c)
    leading = leading_invariant_subspace(sp, c)
    leading === nothing && return null_space_basis(eigenvalue_polynomial(sp.a, c.re, c.im), rank_tolerance)
    basis, t11 = leading
    f = svd(eigenvalue_polynomial(t11, c.re, c.im))
    rank = count(>(10.0 * rank_tolerance * (c.im == 0.0 ? scale : scale^2)), f.S)
    return basis * f.V[:, rank+1:end]
end

"""
    get_standard_eigenspaces(space, A) -> Vector{Pair{ComplexF64, Subspace}}

The eigenspaces of A. Unlike [`get_generalized_eigenspaces`](@ref), they contain only true eigenvectors, so for a defective
map the dimensions add up to less than n.
"""
function get_standard_eigenspaces(s::S, linear_map) where {S<:Space}
    a = check_square(s, linear_map)
    t = tolerances(s)
    sp = analyze_spectrum(a, t)
    result = Eigenspaces{S}()
    scale = max(1.0, max_abs(sp.t))
    for c in sp.clusters
        basis = standard_eigenspace_basis(sp, c, t.rank, scale)
        ab = a * basis
        if size(basis, 2) > 0 && cluster_spread(sp, c) <= 1e-3 * scale &&
           norm(ab - basis * (basis' * ab)) <= t.geometric * max(1.0, norm(a))
            add_or_merge!(result, s, complex(c.re, c.im), basis)
            continue
        end
        # The cluster is not one eigenvalue, so treat each member separately.
        for i in c.entries
            e = sp.entries[i]
            b = standard_eigenspace_basis(sp, SpectralCluster(e.size, e.re, e.im, false, [i]), t.rank, scale)
            size(b, 2) > 0 && add_or_merge!(result, s, complex(e.re, e.im), b)
        end
    end
    return result
end
