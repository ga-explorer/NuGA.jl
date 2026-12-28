# Quadrature rules for intervals, boxes, periodic coordinates and simplices.

"""
    QuadratureRule(nodes, weights)

Points and weights of an integral over a box `[0, 1]^m` or over the simplex `uᵢ ≥ 0, Σ uᵢ ≤ 1`. Each column of `nodes` is one point. All weights are
positive.

Create one with [`gauss_legendre_rule`](@ref), [`periodic_rule`](@ref), [`simplex_rule`](@ref) or [`product_rule`](@ref).
"""
struct QuadratureRule
    nodes::Matrix{Float64}
    weights::Vector{Float64}
    function QuadratureRule(nodes::AbstractMatrix{<:Real}, weights::AbstractVector{<:Real})
        size(nodes, 2) == length(weights) || throw(DimensionMismatch("Expected one weight for each node."))
        return new(nodes, weights)
    end
end
Base.length(r::QuadratureRule) = length(r.weights)
Base.show(io::IO, r::QuadratureRule) = print(io, "QuadratureRule(", size(r.nodes, 1), " coordinates, ", length(r), " nodes)")

# The Legendre polynomial of degree n and its derivative
function legendre(n::Int, x::Float64)
    a, b = 1.0, x
    for k in 2:n
        a, b = b, ((2k - 1) * x * b - (k - 1) * a) / k
    end
    return b, n * (x * b - a) / (x * x - 1.0)
end

"""
    gauss_legendre_rule(count)

The rule of Gauss and Legendre on [0, 1]. It is exact for polynomials up to the degree `2count - 1`.
"""
function gauss_legendre_rule(count::Integer)
    1 <= count <= 1000 || throw(ArgumentError("The number of nodes must be between 1 and 1000."))
    n = Int(count)
    nodes, weights = zeros(1, n), zeros(n)
    for i in 1:(n+1)÷2
        x = cospi((i - 0.25) / (n + 0.5))
        for _ in 1:100
            p, d = legendre(n, x)
            step = p / d
            x -= step
            abs(step) <= 1e-15 && break
        end
        2i - 1 == n && (x = 0.0)
        d = legendre(n, x)[2]
        nodes[i], nodes[n+1-i] = (1.0 - x) / 2, (1.0 + x) / 2
        weights[i] = weights[n+1-i] = 1.0 / ((1.0 - x * x) * d * d)
    end
    return QuadratureRule(nodes, weights)
end
"""
    periodic_rule(count)

Equal weights at equal distances, for a function whose period is the interval. It is exact for trigonometric polynomials up to the degree
`count - 1`, and it converges faster than any power for a smooth function.
"""
function periodic_rule(count::Integer)
    count >= 1 || throw(ArgumentError("The rule needs at least one node."))
    return QuadratureRule(((0:count-1)' .+ 0.5) ./ count, fill(1.0 / count, count))
end
"""
    product_rule(rules)

The rule on the product of the domains. The first coordinate changes slowest.
"""
function product_rule(rules)
    nodes, weights = zeros(0, 1), ones(1)
    for r in rules
        nodes = [repeat(nodes; inner = (1, length(r))); repeat(r.nodes, 1, length(weights))]
        weights = kron(weights, r.weights)
    end
    return QuadratureRule(nodes, weights)
end
"""
    simplex_rule(dimension, count)

A rule on the simplex with `count^dimension` nodes, exact for polynomials up to the total degree `2count - dimension`. It is the Gauss rule of a box
that is mapped to the simplex, so the nodes are not symmetric in the corners.
"""
function simplex_rule(dimension::Integer, count::Integer)
    dimension >= 1 || throw(ArgumentError("A simplex needs at least one dimension."))
    box = product_rule(fill(gauss_legendre_rule(count), dimension))
    nodes, weights, rest = copy(box.nodes), copy(box.weights), ones(length(box))
    for i in 1:dimension
        nodes[i, :] .*= rest
        weights .*= rest
        rest .*= 1.0 .- @view box.nodes[i, :]
    end
    return QuadratureRule(nodes, weights)
end
