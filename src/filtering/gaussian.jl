# Uncertain vectors, versors and subspaces.

"""
    Gaussian(states, mean, covariance = nothing)
    Gaussian(mean, covariance = nothing)

A state together with the covariance of its small changes. The second form is an uncertain vector.

The state is `move(states, mean, δ)` with a normal distribution of the coordinates δ. The covariance is a [`Covariance`](@ref), a matrix, a vector of
variances or one variance. The operations keep the terms of first order in δ. A Gaussian can be called on nothing, but it has the functions
[`normalized_error_squared`](@ref), [`log_density`](@ref), [`map_gaussian`](@ref), [`map_unscented`](@ref), [`map_quadrature`](@ref),
[`best_linear_part`](@ref), [`with_side`](@ref), [`compose`](@ref), `inv`, [`fuse`](@ref) and `rand`.
"""
struct Gaussian{S<:StateSpace,X}
    states::S
    mean::X
    covariance::Covariance{Float64}
end
function Gaussian(states::StateSpace, mean, p = nothing)
    x = check_state(states, mean)
    return Gaussian{typeof(states),typeof(x)}(states, x, covariance(p, dimension(states)))
end
Gaussian(mean::AbstractVector{<:Real}, p = nothing) = Gaussian(VectorStates(length(mean)), mean, p)
dimension(g::Gaussian) = dimension(g.states)
Base.show(io::IO, g::Gaussian) = print(io, "Gaussian(", g.mean, ", deviations = ", deviations(g.covariance), ")")

# ------------------------------------------------------------------------------------------------------------- distances

change_to(g::Gaussian, state) = difference(g.states, g.mean, check_state(g.states, state))
"""
`δ' P⁻¹ δ` for the change δ from the mean to a state. For a correct covariance and the true state it is a sample of the χ² distribution with
`dimension(g)` degrees of freedom.
"""
normalized_error_squared(g::Gaussian, state) = normalized_square(g.covariance, change_to(g, state))
"""The distance of a state from the mean in standard deviations."""
distance(g::Gaussian, state) = sqrt(normalized_error_squared(g, state))
"""The logarithm of the density of the coordinates δ of a state."""
function log_density(g::Gaussian, state)
    n, d = dimension(g), change_to(g, state)
    c = Conditioning(g.covariance, eye(n), zero_covariance(n))
    return log_likelihood(c, whiten(c, d, abs.(d)))
end

# ------------------------------------------------------------------------------------------------------------------ maps

"""
    map_gaussian(function, g; to = nothing, noise = nothing)

The image under a function, which gets the mean as a tangent and returns numbers, vectors or a state of the state space `to`. `noise` is the
covariance of an independent error of the result.
"""
function map_gaussian(f, g::Gaussian; to = nothing, noise = nothing)
    y = f(with_rates(g.states, g.mean, eye(dimension(g))))
    value, rates = to === nothing ? read_numbers(y) : read_rates(to, y)
    to = to === nothing ? VectorStates(length(value)) : to
    rates = rates === nothing ? zeros(dimension(to), dimension(g)) : rates
    return Gaussian(to, value, propagate(g.covariance, rates) + covariance(noise, dimension(to)))
end
"""The mean after a change. The covariance goes along with the exact derivative of the move."""
function moved(g::Gaussian, change)
    x = check_state(g.states, move(g.states, g.mean, change))
    return Gaussian(g.states, x, propagate(g.covariance, move_derivative_at(g.states, g.mean, change, x)))
end

# --------------------------------------------------------------------------------------------------------------- samples

"""`rand([rng], g)` is a random state, and `rand([rng], g, count)` is a vector of them."""
function Base.rand(rng::AbstractRNG, g::Gaussian)
    check_known(g, "samples")
    s = g.covariance.root
    return move(g.states, g.mean, s * randn(rng, size(s, 2)))
end
Base.rand(rng::AbstractRNG, g::Gaussian, count::Integer) = [rand(rng, g) for _ in 1:count]
Base.rand(g::Gaussian, count::Integer...) = rand(default_rng(), g, count...)
check_known(g, name) = is_finite(g.covariance) || throw(ArgumentError("a state with unknown directions has no $name"))

"""
    sigma_points(g; center_weight = 0.0)

States that have the mean and the covariance of this distribution, their weights, and their coordinates (columns).

The points are `±√(n / (1 - w₀))` standard deviations away from the mean, which has the weight w₀. All weights are positive or zero, so each
covariance that is computed from the points has a square root.
"""
function sigma_points(g::Gaussian; center_weight::Real = 0.0)
    check_known(g, "sigma points")
    0 <= center_weight < 1 || throw(ArgumentError("the weight of the centre must be at least 0 and less than 1"))
    s = compress(g.covariance.root)
    n, k = size(s)
    k == 0 && return [g.mean], [1.0], zeros(n, 1)
    steps = s * sqrt(k / (1 - center_weight))
    changes, weights = [steps -steps], fill(0.5 * (1 - center_weight) / k, 2k)
    center_weight > 0 && ((changes, weights) = ([zeros(n) changes], [center_weight; weights]))
    return [move(g.states, g.mean, d) for d in eachcol(changes)], weights, changes
end

"""The points and the weights of Gauss's rule for the normal distribution."""
function gauss_hermite(order::Integer)
    order == 1 && return [0.0], [1.0]
    x = eigvals(SymTridiagonal(zeros(order), sqrt.(1.0:order-1)))
    # The orthonormal polynomials at x: the last one is zero at the points, and the squares of the others give the weight.
    function polynomials(x)
        p = [1.0, x]
        for i in 2:order
            push!(p, (x * p[i] - sqrt(i - 1) * p[i-1]) / sqrt(i))
        end
        return p
    end
    x = [(p = polynomials(t); t - p[end] / (sqrt(order) * p[end-1])) for t in x]
    w = [1 / sum(abs2, polynomials(t)[1:order]) for t in x]
    return x, w ./ sum(w)
end

"""
    quadrature_points(g, order = 5)

The points of Gauss's rule with `order` points in each direction, their weights, and their coordinates (columns).

Means of polynomials in the coordinates are exact up to the degree `2 order − 1`. The number of points is `order` to the power of the dimension, so
the rule is for a few dimensions. Order 2 is similar to [`sigma_points`](@ref).

The root of the covariance is symmetric. If the covariance has a symmetry that changes the order and the signs of the coordinates, such as the
multiplication of complex numbers by i, then the points have it too.
"""
function quadrature_points(g::Gaussian, order::Integer = 5)
    check_known(g, "quadrature points")
    n, f = dimension(g), full_svd(g.covariance.root)
    k = rank_of(f.S, 1e-14 * maximum(f.S; init = 0.0))
    order >= 1 && Float64(order)^k <= 1e6 || throw(ArgumentError("the order must be positive, and the rule can have a million points at most"))
    root = f.U[:, 1:k] .* f.S[1:k]'
    k == n && (root = root * f.U')
    x, w = gauss_hermite(order)
    indices = vec(collect(Iterators.product(ntuple(_ -> 1:order, k)...)))
    grid = [x[index[j]] for j in 1:k, index in indices]
    changes = root * grid
    return [move(g.states, g.mean, d) for d in eachcol(changes)], [prod(i -> w[i], index; init = 1.0) for index in indices], changes
end

"""The images of sample points, and the states of the images."""
function images_of(f, points, to)
    to === nothing || return [read_rates(to, f(x))[1] for x in points], to
    images = [read_numbers(f(x))[1] for x in points]
    return images, VectorStates(length(images[1]))
end
"""
    map_unscented(function, g; to = nothing, noise = nothing, center_weight = 0.0)

The image under a function of plain states, from [`sigma_points`](@ref). The function needs no derivative.
"""
function map_unscented(f, g::Gaussian; to = nothing, noise = nothing, center_weight::Real = 0.0)
    points, weights, _ = sigma_points(g; center_weight)
    images, to = images_of(f, points, to)
    mean, roots = weighted_mean(to, images, weights)
    return Gaussian(to, mean, Covariance(compress(roots)) + covariance(noise, dimension(to)))
end
"""
    map_quadrature(function, g; to = nothing, noise = nothing, order = 5)

The image under a function of plain states, from [`quadrature_points`](@ref).
"""
function map_quadrature(f, g::Gaussian; to = nothing, noise = nothing, order::Integer = 5)
    part = best_linear_part(f, g; to, order)
    return Gaussian(part.states, part.mean, part.covariance + covariance(noise, dimension(part.states)))
end

"""
A function of an uncertain state as `move(mean, G δ + e)`, where e is not correlated with the coordinates δ.

`gain` is the matrix G, `distortion` is the covariance of e, and `covariance` is the one of the values, `G P G'` plus the one of e. See also
[`linear_share`](@ref).
"""
struct LinearPart{S<:StateSpace,X}
    states::S
    mean::X
    gain::Matrix{Float64}
    distortion::Covariance{Float64}
    covariance::Covariance{Float64}
end
"""The part of the total variance that the linear function explains, between 0 and 1."""
function linear_share(p::LinearPart)
    total = sum(abs2, p.covariance.root; init = 0.0)
    return total > 0 ? 1 - sum(abs2, p.distortion.root; init = 0.0) / total : 1.0
end
"""
    best_linear_part(function, g; to = nothing, order = 5)

The linear function of the coordinates that is nearest to a function in the mean square, as a [`LinearPart`](@ref).

For a memoryless amplifier with a Gaussian input, the matrix is Bussgang's gain, and the rest is the distortion. If the function commutes with the
phase of complex numbers and the input has no preferred phase, the matrix does so exactly.
"""
function best_linear_part(f, g::Gaussian; to = nothing, order::Integer = 5)
    points, weights, changes = quadrature_points(g, order)
    images, to = images_of(f, points, to)
    mean, roots = weighted_mean(to, images, weights)
    d = svd(changes .* sqrt.(weights)')
    k = rank_of(d.S, 1e-13 * maximum(d.S; init = 0.0))
    v = d.V[:, 1:k]
    along = roots * v
    # The rest is the part of the values that is orthogonal to all linear functions.
    return LinearPart(to, mean, (along ./ d.S[1:k]') * d.U[:, 1:k]', Covariance(compress(roots - along * v')), Covariance(compress(roots)))
end

"""The mean of states, and a root of their covariance with one column for each state."""
function weighted_mean(states::StateSpace, points, weights)
    mean = points[argmax(weights)]
    changes = zeros(dimension(states), length(points))
    for _ in 1:50
        changes = reduce(hcat, [difference(states, mean, y) for y in points])
        step = changes * weights
        maximum(abs, step; init = 0.0) <= 1e-13 * maximum(abs, changes; init = 0.0) && break
        mean = move(states, mean, step)
        states isa VectorStates && (changes = changes .- step; break)
    end
    return mean, changes .* sqrt.(weights)'
end
