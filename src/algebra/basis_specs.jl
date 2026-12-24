# Named bases: labels for LaTeX and text output, and the change between the basis of the metric and the display basis.

"""
    cga_basis_matrices(n) -> (forward, inverse)

The coordinate maps between the bases `(e₁, …, e_n, e₊, e₋)` and `(e_o, e₁, …, e_n, e_∞)`, with `e_o = ½(e₋ − e₊)` and
`e_∞ = e₋ + e₊`.
"""
function cga_basis_matrices(n::Integer)
    forward, inverse = zeros(n + 2, n + 2), zeros(n + 2, n + 2)
    for k in 1:n
        forward[k+1, k] = inverse[k, k+1] = 1.0
    end
    forward[[1, n + 2], n+1] = [-1.0, 0.5]
    forward[[1, n + 2], n+2] = [1.0, 0.5]
    inverse[[n + 1, n + 2], 1] = [-0.5, 0.5]
    inverse[[n + 1, n + 2], n+2] = [1.0, 1.0]
    return forward, inverse
end

"""
    QuadraticSpaceBasisSpecs

A canonical space with the names of its display basis; create one with [`vga_specs`](@ref) or [`cga_specs`](@ref). The functions
[`display_terms`](@ref), [`to_text`](@ref) and [`to_latex`](@ref) show numbers, blades and multivectors in the display basis.
"""
struct QuadraticSpaceBasisSpecs
    space::CanonicalQuadraticSpace
    euclidean_space::EuclideanQuadraticSpace
    latex_labels::Vector{String}
    text_labels::Vector{String}
    basis_map::Matrix{Float64}
    basis_map_inverse::Matrix{Float64}
end
dimensions(b::QuadraticSpaceBasisSpecs) = dimensions(b.space)
Base.show(io::IO, b::QuadraticSpaceBasisSpecs) = print(io, "QuadraticSpaceBasisSpecs(", join(b.text_labels, ", "), ")")

"""Euclidean space of n ≥ 2 dimensions with the labels 1, …, n."""
function vga_specs(n::Integer)
    n >= 2 || throw(ArgumentError("At least two dimensions are required."))
    labels = string.(1:n)
    return QuadraticSpaceBasisSpecs(euclidean(CanonicalQuadraticSpace, n), EuclideanQuadraticSpace(n), labels, labels, eye(n), eye(n))
end

"""
    cga_specs(n, orthogonal = false)

Conformal space of n ≥ 4 dimensions (n − 2 Euclidean ones), shown in the null basis `(e_o, …, e_∞)`, or in the basis `(…, e₊, e₋)` if
`orthogonal` is true.
"""
function cga_specs(n::Integer, orthogonal::Bool = false)
    n >= 4 || throw(ArgumentError("At least four dimensions are required."))
    labels = string.(1:n-2)
    space, e = minkowski(n), EuclideanQuadraticSpace(n - 2)
    orthogonal && return QuadraticSpaceBasisSpecs(space, e, [labels; "+"; "-"], [labels; "+"; "-"], eye(n), eye(n))
    return QuadraticSpaceBasisSpecs(space, e, ["o"; labels; "\\infty"], ["o"; labels; "∞"], cga_basis_matrices(n - 2)...)
end

display_multivector(::QuadraticSpaceBasisSpecs, x::Real) = scalar(euclidean(GeometricAlgebra), x)
display_multivector(::QuadraticSpaceBasisSpecs, x::Subspace) = from_subspace(x)
display_multivector(::QuadraticSpaceBasisSpecs, x::Multivector) = x

"""
    display_terms(specs, X, tolerance = 0)

The pairs `indices => coefficient` in the display basis, ordered by grade. X is a number, a blade of the space or a multivector of an
algebra with the same metric. Coefficients up to `tolerance` times the largest one are left out.
"""
function display_terms(s::QuadraticSpaceBasisSpecs, x, tolerance::Real = 0.0)
    y = in_algebra(display_multivector(s, x), euclidean(GeometricAlgebra))
    s.basis_map == I || (y = Outermorphism(y.algebra, s.basis_map)(y))
    limit = tolerance * maximum(abs, y.coefficients; init = 0.0)
    return sort!([i => c for (i, c) in y if abs(c) > limit]; by = p -> (length(p[1]), p[1]))
end

"""
    to_latex(specs, X, tolerance = 0)

LaTeX text of X in the display basis; see [`display_terms`](@ref).
"""
to_latex(s::QuadraticSpaceBasisSpecs, x, tolerance::Real = 0.0) =
    format_terms(display_terms(s, x, tolerance), i -> "\\boldsymbol{e}_{" * join(s.latex_labels[i], ",") * "}",
                 (m, e) -> "$m\\times10^{$e}", "")

"""
    to_text(specs, X, tolerance = 0)

Plain text of X in the display basis, such as `2 <1, 2>`; see [`display_terms`](@ref).
"""
to_text(s::QuadraticSpaceBasisSpecs, x, tolerance::Real = 0.0) =
    format_terms(display_terms(s, x, tolerance), i -> "<" * join(s.text_labels[i], ", ") * ">", (m, e) -> "$m * 10^$e", "<>")

function format_terms(list, blade, power, scalar_suffix)
    isempty(list) && return "0"
    io = IOBuffer()
    for (k, (indices, c)) in enumerate(list)
        print(io, k == 1 ? (c < 0 ? "-" : "") : c < 0 ? " - " : " + ")
        number = @sprintf("%.8G", abs(c))
        if occursin('E', number)
            mantissa, exponent = split(number, 'E')
            number = power(mantissa, parse(Int, exponent))
        end
        print(io, isempty(indices) ? number * scalar_suffix : abs(c) == 1.0 ? blade(indices) : number * " " * blade(indices))
    end
    return String(take!(io))
end
