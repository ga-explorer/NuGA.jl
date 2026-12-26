# Derivatives of functions of multivectors.
#
# The definitions are those of Hestenes and Sobczyk, "Clifford Algebra to Geometric Calculus", chapter 2, and of Hitzer, "Multivector
# Differential Calculus" (2002). A ∗ B is the scalar part of A B.

const MAX_COMPONENTS = 1 << 14

# Derivative k of the result of a function; zero if the function returned a constant
derivative_of(r::AnyJet, k::Integer) = derivative(r, k)
derivative_of(r::Multivector, ::Integer) = zero(r)
derivative_of(::Real, ::Integer) = 0.0
derivative_of(r::Union{Tuple,AbstractVector}, k::Integer) = map(x -> derivative_of(x, k), r)
derivative_of(r, ::Integer) = throw(ArgumentError("The function returned a $(typeof(r)), which has no derivative."))
value_of(r::Union{AnyJet,Multivector,Real}) = value(r)
value_of(r::Union{Tuple,AbstractVector}) = map(value_of, r)

# ----------------------------------------------------------------------------------------------------- differentials

"""
    differential(F, X, A)

`A ∗ ∂F(X)`, the derivative of F at X in the direction A. The function must work on [`MultivectorJet`](@ref)s, which any function written
with the functions and operators of multivectors does. For a function of several multivectors, X and A are tuples or vectors of the same
length.

    differential(f, x, tangent)

The derivative of f at the vector, bivector, blade or similitude x along a tangent.
"""
differential(f, x, a) = value_and_differential(f, x, a)[2]
"""
    value_and_differential(F, X, A)

`(F(X), A ∗ ∂F(X))` from one evaluation of F.
"""
value_and_differential(f, x::Multivector, a::Multivector) = (r = f(multivector_variable(x, a)); (value_of(r), derivative_of(r, 1)))
const Multivectors = Union{Tuple{Vararg{Multivector}},AbstractVector{Multivector}}
function value_and_differential(f, xs::Multivectors, directions::Multivectors)
    r = f(variables(xs, directions, 1)...)
    return value_of(r), derivative_of(r, 1)
end
function variables(xs, directions, order)
    length(xs) == length(directions) || throw(DimensionMismatch("Each argument needs a direction."))
    return [multivector_variable(x, a; order) for (x, a) in zip(xs, directions)]
end
"""
    higher_differential(F, X, A, order)

`(A ∗ ∂)^order F(X)`, the derivative of the given order along one direction.
"""
higher_differential(f, x::Multivector, a::Multivector, order::Integer) = higher_differential(f, (x,), (a,), order)
function higher_differential(f, xs::Multivectors, directions::Multivectors, order::Integer)
    r = f(variables(xs, directions, order)...)
    return order == 0 ? value_of(r) : derivative_of(r, order)
end
"""
    mixed_differential(F, X, directions)

`A_1∗∂ A_2∗∂ … F(X)` for different directions.
"""
function mixed_differential(f, x::Multivector, directions)
    t = multilinear_truncation(length(directions))
    c = fill(zero(x), length(t))
    c[1] = x
    for (i, d) in enumerate(directions)
        c[(1<<(i-1))+1] = d
    end
    return derivative_of(f(MultivectorJet(t, c)), length(t) - 1)
end
"""
    second_differential(F, X, A, B)

`F_AB(X) = B∗∂ A∗∂ F(X)`. It is symmetric in A and B.
"""
second_differential(f, x::Multivector, a::Multivector, b::Multivector) = mixed_differential(f, x, (a, b))

# ---------------------------------------------------------------------------------------- the multivector derivative

function variable_dimension(x::Multivector, n::Union{Nothing,Integer})
    d = dimension(algebra(x))
    m = n === nothing ? d : Int(n)
    m === nothing && throw(ArgumentError("The algebra has no fixed dimension; pass n."))
    (d === nothing || m <= d) && span_dimension(x) <= m ||
        throw(DimensionMismatch("The dimension $m does not fit the multivector and its algebra."))
    return m
end
function frame_gram(ga, frame, pairing::Symbol)
    pairing === :euclidean && return frame' * frame
    pairing === :metric && return frame' * metric_matrix(ga, size(frame, 1)) * frame
    throw(ArgumentError("pairing must be :metric or :euclidean."))
end
# Vectors a_i and their reciprocal vectors a^i, as columns
function derivative_frames(ga, n, within, pairing)
    frame = within === nothing ? eye(n) : Matrix(blade_factors(within)[2])
    size(frame, 1) < n && (frame = [frame; zeros(n - size(frame, 1), size(frame, 2))])
    gram = frame_gram(ga, frame, pairing)
    size(frame, 2) == 0 && return frame, frame
    s = svdvals(gram)
    s[end] > 1e-12 * s[1] || throw(ArgumentError("The derivative needs reciprocal vectors, which a degenerate metric does not have. " *
                                                 "Use differential or jacobian, or pass pairing = :euclidean."))
    return frame, Matrix((gram \ frame')')
end
grade_list(d, ::Nothing) = collect(0:d)
grade_list(d, k::Integer) = [Int(k)]
grade_list(d, ks) = sort!(unique(Int.(ks)))

function blade_pairs(ga, n, ks, frame, reciprocal)
    lower, upper = vectors(ga, frame), vectors(ga, reciprocal)
    out = Tuple{Multivector,Multivector}[]
    for k in ks
        0 <= k <= n || throw(ArgumentError("There is no grade $k in dimension $n."))
        for index in NuGA.combinations(size(frame, 2), k)
            push!(out, (foldl(op, lower[index]; init = scalar(ga)), foldl((u, i) -> op(upper[i], u), index; init = scalar(ga))))
            length(out) <= MAX_COMPONENTS || throw(ArgumentError("The variable has more than $MAX_COMPONENTS components; restrict its grades."))
        end
    end
    return out
end
"""
    basis_and_reciprocals(ga, n; grades = nothing, within = nothing, pairing = :metric)

The basis blades `a_J` of the space of a multivector variable, each with its reciprocal blade `a^J`, so that `a^J ∗ a_K` is 1 for J = K and 0
otherwise. `grades` restricts the variable to some grades, and `within` to the subspace of a blade.
"""
function basis_and_reciprocals(ga, n::Integer; grades = nothing, within = nothing, pairing::Symbol = :metric)
    ga = as_algebra(ga)
    frame, reciprocal = derivative_frames(ga, n, within, pairing)
    return blade_pairs(ga, n, grade_list(size(frame, 2), grades), frame, reciprocal)
end
# Basis blades and reciprocal blades for a sum over a basis, which does not depend on the choice of the basis. If the metric is not diagonal
# and nearly degenerate, the reciprocal vectors are nearly parallel, and their outer products lose digits. An orthogonal frame avoids this.
# `products` is the number of reciprocal blades that the sum multiplies.
function summation_basis(ga, n, grades, within, pairing, products = 1)
    frame, reciprocal = derivative_frames(ga, n, within, pairing)
    ks = grade_list(size(frame, 2), grades)
    if maximum(ks; init = 0) * products > 1
        gram = frame_gram(ga, frame, pairing)
        if !isdiag(gram)
            sizes, axes = eigen(Symmetric((gram + gram') / 2))
            frame *= axes
            reciprocal = frame ./ sizes'
        end
    end
    return blade_pairs(ga, n, ks, frame, reciprocal)
end
# The derivatives of F along several directions, from one evaluation
function directional(f, x::Multivector, directions)
    isempty(directions) && return []
    r = f(multivector_from_directions(x, directions))
    return [derivative_of(r, k) for k in eachindex(directions)]
end
function sum_over_basis(term, f, x, grades, within, n, pairing)
    basis = summation_basis(algebra(x), variable_dimension(x, n), grades, within, pairing)
    slopes = directional(f, x, first.(basis))
    return foldl(+, (term(up, d) for ((_, up), d) in zip(basis, slopes)); init = zero(x))
end

"""
    derivative(F, X; grades = nothing, within = nothing, side = :left, n = nothing, pairing = :metric)

The multivector derivative `∂F(X) = Σ a^J (a_J ∗ ∂F)`.

The result depends on the space that X can vary in. By default this is the whole algebra. `grades = k` is the derivative by a k-vector, and
`within = I` keeps the variable in the subspace of the blade I. `side = :right` puts the reciprocal blades to the right of F, which is `Ḟ ∂̇`.

A degenerate metric has no reciprocal vectors, which is an error. `pairing = :euclidean` uses the reciprocal vectors of the Euclidean metric
instead. All products still use the metric of the algebra.
"""
function derivative(f, x::Multivector; grades = nothing, within = nothing, side::Symbol = :left, n = nothing, pairing::Symbol = :metric)
    side in (:left, :right) || throw(ArgumentError("side must be :left or :right."))
    return sum_over_basis((up, d) -> side === :left ? up * d : d * up, f, x, grades, within, n, pairing)
end
check_vector(x::Multivector) = is_k_vector(x, 1) || throw(ArgumentError("x must be a vector."))
as_factor(::Multivector, d::Multivector) = d
as_factor(up::Multivector, d::Real) = scalar(algebra(up), d)
function part_product(part::Symbol)
    part === :full && return gp
    part === :inner && return lcp
    part === :outer && return op
    throw(ArgumentError("part must be :full, :inner or :outer."))
end
"""
    vector_derivative(F, x; part = :full, within = nothing, n = nothing, pairing = :metric)

`∂F(x)` for a vector variable. `part` is `:full`, `:inner` for `∂·F` or `:outer` for `∂∧F`.

    vector_derivative(point, field; part = :full, covariant = false, of_coordinates = false)

`∂F = Σ x^i ∂_i F` for the tangent vectors x_i of a surface and their reciprocal vectors, at a [`ManifoldPoint`](@ref). `covariant = true`
projects the result onto the tangent space, which gives the derivative ∇F of a field in the surface.
"""
function vector_derivative(f, x::Multivector; part::Symbol = :full, within = nothing, n = nothing, pairing::Symbol = :metric)
    product = part_product(part)
    check_vector(x)
    return sum_over_basis((up, d) -> product(up, as_factor(up, d)), f, x, 1, within, n, pairing)
end
"""
    gradient(φ, x; …)

`∂φ(x)` of a function with real values and a vector variable. The options are those of [`vector_derivative`](@ref).

For a vector, bivector, blade or similitude x of a quadratic space the result is a tangent, see [`tangent`](@ref). `gradient(point, field)` is
the gradient on a surface.
"""
gradient(f, x::Multivector; options...) = vector_derivative(f, x; options...)
"""
    divergence(F, x; …)

`∂·F(x)`, by the left contraction. It lowers every grade by one. `divergence(point, field)` is the covariant divergence on a surface.
"""
divergence(f, x::Multivector; options...) = vector_derivative(f, x; part = :inner, options...)
"""
    curl(F, x; …)

`∂∧F(x)`. It raises every grade by one. `curl(point, field)` is the covariant curl on a surface.
"""
curl(f, x::Multivector; options...) = vector_derivative(f, x; part = :outer, options...)
"""
    laplacian(F, x; within = nothing, n = nothing, pairing = :metric)

`∂²F(x)` for a vector variable. It keeps the grades of F.

    laplacian(point, field; of_coordinates = false)

`∇·∇F`, the Laplacian of the covariant derivative on a surface. For a function with real values this is the Laplace-Beltrami operator. The
multivectors of the field must belong to the surface.
"""
function laplacian(f, x::Multivector; within = nothing, n = nothing, pairing::Symbol = :metric)
    check_vector(x)
    ga = algebra(x)
    frame, reciprocal = derivative_frames(ga, variable_dimension(x, n), within, pairing)
    # ∂² = Σ g^{ij} a_i·∂ a_j·∂. In the eigenvectors of g^{ij} only second derivatives along one direction are left.
    gram = frame_gram(ga, reciprocal, pairing)
    weights, axes = eigen(Symmetric((gram + gram') / 2))
    isempty(weights) && return zero(x)
    return sum(higher_differential(f, x, vector(ga, u), 2) * w for (w, u) in zip(weights, eachcol(frame * axes)))
end
"""
    adjoint_derivative(F, X, B; grades = nothing, within = nothing, n = nothing, pairing = :metric)

The adjoint `F̄(B) = ∂F ∗ B` of the differential, for which `B ∗ F(A) = F̄(B) ∗ A`.
"""
adjoint_derivative(f, x::Multivector, b::Multivector; grades = nothing, within = nothing, n = nothing, pairing::Symbol = :metric) =
    sum_over_basis((up, d) -> up * (d isa Multivector ? sp(d, b) : d * scalar_part(b)), f, x, grades, within, n, pairing)

"""
    simplicial_derivative(F, vectors; n = nothing, pairing = :metric)

`(1/r!) ∂_r ∧ … ∧ ∂_1 F(a_1, …, a_r)` of a function of r vectors.

For `F = L(a_1 ∧ … ∧ a_r)` with a linear L, this is the derivative of L by an r-vector. The cost grows as n^r.
"""
function simplicial_derivative(f, arguments::Multivectors; n = nothing, pairing::Symbol = :metric)
    r = length(arguments)
    r > 0 || throw(ArgumentError("The function needs at least one vector."))
    ga = algebra(arguments[1])
    m = variable_dimension(arguments[1], n)
    basis = summation_basis(ga, m, 1, nothing, pairing, r)
    t = multilinear_truncation(r)
    total = zero_multivector(ga)
    for index in Iterators.product(ntuple(_ -> 1:m, r)...)
        allunique(index) || continue  # the outer product of equal reciprocal vectors is zero
        jets = map(1:r) do i
            c = fill(zero_multivector(ga), length(t))
            c[1], c[(1<<(i-1))+1] = arguments[i], basis[index[i]][1]
            MultivectorJet(t, c)
        end
        up = foldl((u, j) -> op(basis[j][2], u), index; init = scalar(ga))
        total += up * derivative_of(f(jets...), length(t) - 1)
    end
    return total / factorial(float(r))
end

"""
    Jacobian

The matrix of a differential. `matrix[i, j]` is the coefficient of `output_blades[i]` in the derivative along `input_blades[j]`. Blades are
lists of basis indices.
"""
struct Jacobian
    matrix::Matrix{Float64}
    output_blades::Vector{Vector{Int}}
    input_blades::Vector{Vector{Int}}
end
"""
    jacobian(F, X; grades = nothing, output_grades = nothing, n = nothing)

The matrix of the differential in the basis blades, a [`Jacobian`](@ref). It exists for every metric.

    jacobian(f, x)

The matrix of the derivative of a function of a vector, bivector, blade or similitude, in the coordinates of [`rate_coordinates`](@ref).
"""
function jacobian(f, x::Multivector; grades = nothing, output_grades = nothing, n = nothing)
    m = variable_dimension(x, n)
    blades(g) = reduce(vcat, (collect(NuGA.combinations(m, k)) for k in grade_list(m, g)); init = Vector{Int}[])
    inputs, outputs = blades(grades), blades(output_grades)
    length(inputs) <= MAX_COMPONENTS || throw(ArgumentError("The variable has more than $MAX_COMPONENTS components; restrict its grades."))
    columns = directional(f, x, Multivector[blade_term(algebra(x), c) for c in inputs])
    position = Dict(blade_of(c)[2] => i for (i, c) in enumerate(outputs))
    matrix = zeros(length(outputs), length(inputs))
    for (j, d) in enumerate(columns), (b, v) in terms(as_factor(x, d))
        if haskey(position, b)
            matrix[position[b], j] = v
        elseif output_grades === nothing
            throw(DimensionMismatch("The result has the blade $(indices_of(b)) outside dimension $m."))
        end
    end
    return Jacobian(matrix, outputs, inputs)
end
