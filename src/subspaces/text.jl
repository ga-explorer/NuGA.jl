# Coordinates of blades in the exterior algebra, and text output.

"""
    combinations(n, k)

All increasing index tuples of length k from 1:n, in lexicographic order.
"""
function combinations(n::Integer, k::Integer)
    result = Vector{Int}[]
    0 <= k <= n || return result
    c = collect(1:k)
    while true
        push!(result, copy(c))
        i = findlast(j -> c[j] < n - k + j, 1:k)
        i === nothing && return result
        c[i] += 1
        for j in i+1:k
            c[j] = c[j-1] + 1
        end
    end
end

const BladeTerms = Dict{Vector{Int},Float64}

"""
    get_ga_basis_scalar_dictionary(x, factor = 1) -> Dict{Vector{Int}, Float64}

Coordinates of a blade or bivector in the exterior algebra: `[1, 3] => 2.5` is the term `2.5 e₁ ∧ e₃`. Terms that are negligible
against the weight are left out. The inverse is [`subspace_from_blade_terms`](@ref).
"""
function get_ga_basis_scalar_dictionary(a::Subspace, factor::Real = 1.0)
    w = a.weight * factor
    terms = BladeTerms()
    w == 0.0 && return terms
    for c in combinations(space_dimensions(a), grade(a))
        d = value(from_square_matrix(a.basis[c, :]))
        abs(d) > tolerances(a).zero && (terms[c] = w * d)
    end
    return terms
end

sorted_terms(terms) = sort!(collect(terms); by = p -> (length(first(p)), first(p)))

# A number for output: integers and simple fractions (in LaTeX) are recognised
function format_number(x::Real, latex::Bool, tolerance::Real)
    isfinite(x) || return latex ? (isnan(x) ? "\\text{NaN}" : "\\infty") : string(x)
    abs(x - round(x)) <= tolerance && abs(x) < 1e15 && return string(round(Int, x))
    if latex
        for d in 2:20
            m = round(Int, clamp(x * d, -1e15, 1e15))
            m != 0 && abs(x - m / d) <= tolerance && return "\\frac{$m}{$d}"
        end
    end
    return @sprintf("%.6g", x)
end

# "2 <1,2> - <1,3>" from pairs (indices, coefficient)
function format_terms(terms, labels, latex::Bool, tolerance::Real)
    isempty(terms) && return "0"
    io = IOBuffer()
    for (i, (indices, c)) in enumerate(terms)
        print(io, i == 1 ? (c < 0 ? "-" : "") : (c < 0 ? " - " : " + "))
        size = abs(c)
        name = join((labels[j] for j in indices), ",")
        if isempty(indices)
            print(io, format_number(size, latex, tolerance))
        else
            abs(size - 1.0) <= tolerance || print(io, format_number(size, latex, tolerance), " ")
            print(io, latex ? "\\boldsymbol{e}_{$name}" : "<$name>")
        end
    end
    return String(take!(io))
end

function format_blade(a::Subspace, labels, latex::Bool)
    length(labels) == space_dimensions(a) || throw(DimensionMismatch("One label for each dimension is required."))
    t = tolerances(a)
    terms = filter(p -> abs(last(p)) > t.zero, sorted_terms(get_ga_basis_scalar_dictionary(a)))
    return format_terms(terms, labels, latex, t.equivalence)
end

default_labels(n::Integer) = string.(1:n)

"""
    to_ga_text(blade, labels = 1:n)
    to_ga_text(space, v, labels = 1:n)

Text such as `2 <1,2> - <1,3>` for `2 e₁∧e₂ − e₁∧e₃`.
"""
to_ga_text(a::Subspace, labels = default_labels(space_dimensions(a))) = format_blade(a, labels, false)
to_ga_text(s::Space, v, labels...) = to_ga_text(vector(s, v), labels...)

"""
    to_ga_latex(blade, labels = 1:n)
    to_ga_latex(space, v, labels = 1:n)

As [`to_ga_text`](@ref), in LaTeX.
"""
to_ga_latex(a::Subspace, labels = default_labels(space_dimensions(a))) = format_blade(a, labels, true)
to_ga_latex(s::Space, v, labels...) = to_ga_latex(vector(s, v), labels...)

function Base.show(io::IO, a::Subspace)
    print(io, nameof(typeof(a.space)), " blade of grade ", grade(a), ": ")
    # The number of terms grows quickly with the dimension.
    binomial(space_dimensions(a), grade(a)) <= 70 ? print(io, to_ga_text(a)) :
        @printf(io, "weight %.6g in %d dimensions", a.weight, space_dimensions(a))
end

# ------------------------------------------------------------------------------------ conformal coordinates

"""
    get_cga_vector_eo_scalar(blade)

Coefficient of `e_o` of a vector of conformal space, with `e_o = ½ (e₋ − e₊)` and `e_∞ = e₋ + e₊`.
"""
get_cga_vector_eo_scalar(a::Subspace) = ((p, m) = cga_plane_coordinates(a); m - p)

"""Coefficient of `e_∞` of a vector of conformal space. See [`get_cga_vector_eo_scalar`](@ref)."""
get_cga_vector_ei_scalar(a::Subspace) = ((p, m) = cga_plane_coordinates(a); 0.5 * (p + m))

need_minkowski(s::Space) = is_minkowski(s) && dimensions(s) >= 2 ||
    throw(ArgumentError("The space must be a Minkowski (conformal) space."))

function cga_plane_coordinates(a::Subspace)
    v = to_vector(a)
    need_minkowski(a.space)
    return v[end-1], v[end]
end

epn_labels(a::Subspace) = [default_labels(space_dimensions(a) - 2); "p"; "n"]
"""Text of a conformal blade in the basis `(1, …, p, n)` with `e_p² = 1` and `e_n² = −1`."""
to_cga_epn_text(a::Subspace) = to_ga_text(a, epn_labels(a))
"""LaTeX form of [`to_cga_epn_text`](@ref)."""
to_cga_epn_latex(a::Subspace) = to_ga_latex(a, epn_labels(a))

# Terms in the basis (e₁, …, e_o, e_∞): e₊ = −e_o + ½ e_∞, e₋ = e_o + ½ e_∞ and e₊ ∧ e₋ = −e_o ∧ e_∞
function eoi_terms(a::Subspace)
    need_minkowski(a.space)
    n = space_dimensions(a)
    p, m = n - 1, n
    result = BladeTerms()
    add!(indices, c) = (result[indices] = get(result, indices, 0.0) + c)
    for (indices, c) in get_ga_basis_scalar_dictionary(a)
        euclidean_part = filter(<(p), indices)
        if p in indices && m in indices
            add!([euclidean_part; p; m], -c)
        elseif p in indices || m in indices
            add!([euclidean_part; p], p in indices ? -c : c)
            add!([euclidean_part; m], 0.5 * c)
        else
            add!(euclidean_part, c)
        end
    end
    return sorted_terms(filter(t -> abs(last(t)) > tolerances(a).zero, result))
end

"""Text of a conformal blade in the null basis `(1, …, o, ∞)`."""
to_cga_eoi_text(a::Subspace) =
    format_terms(eoi_terms(a), [default_labels(space_dimensions(a) - 2); "o"; "∞"], false, tolerances(a).equivalence)
"""LaTeX form of [`to_cga_eoi_text`](@ref)."""
to_cga_eoi_latex(a::Subspace) =
    format_terms(eoi_terms(a), [default_labels(space_dimensions(a) - 2); "o"; "\\infty"], true, tolerances(a).equivalence)
