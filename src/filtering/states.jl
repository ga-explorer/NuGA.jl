# The kinds of states that a filter can estimate.

"""
    StateSpace

States with coordinates for their small changes. The covariance of a [`Gaussian`](@ref) belongs to these coordinates.

- [`VectorStates`](@ref): the change is added.
- [`VersorStates`](@ref): the change is the exponential of a bivector, on the body side `X exp(δ)` or the world side `exp(δ) X`.
  [`MotorStates`](@ref) are the versors of PGA and CGA that move points.
- [`SubspaceStates`](@ref): the change is a geodesic, with a tangent bivector as direction.
- [`SubspaceMotionStates`](@ref): a subspace together with its velocity.
- [`ProductStates`](@ref): several states together.

A new kind of state needs methods for `dimension`, [`move`](@ref), [`difference`](@ref), `NuGA.Filtering.with_rates`,
`NuGA.Filtering.read_rates`, `NuGA.Filtering.move_derivative` and `NuGA.Filtering.start_derivative`.
"""
abstract type StateSpace end

"""
    difference(states, x, y)

The coordinates of the change from x to y. An error if it is not unique.
"""
function difference end
"""The state with its rates. Each column of `rates` has the coordinates of one direction."""
function with_rates end
"""The state and the coordinates of its rates, the inverse of `with_rates`. The rates are `nothing` for a plain state."""
function read_rates end
"""The matrix J with `move(x, change + ε) = move(move(x, change), J ε)` to first order."""
function move_derivative end
"""
`move_derivative` with the coordinates of the result at `stop`, another object for `move(x, change)`. The coordinates of a subspace belong to the
blade object.
"""
move_derivative_at(s::StateSpace, x, change, stop) = move_derivative(s, x, change)
"""The derivative of `difference(x, y)` when x moves and y stays, at `y = move(x, change)`."""
function start_derivative end
"""The state in the form that the other functions expect."""
check_state(::StateSpace, x) = x

# --------------------------------------------------------------------------------------------------------------- vectors

"""
    VectorStates(dimension)

Vectors, whose changes are added.
"""
struct VectorStates <: StateSpace
    dimension::Int
end
dimension(s::VectorStates) = s.dimension
check_state(s::VectorStates, x) = length(x) == s.dimension ? Vector{Float64}(vec(x)) : throw(ArgumentError("expected $(s.dimension) numbers"))
move(::VectorStates, x::AbstractVector, change) = x + change
difference(::VectorStates, x, y) = y - x
with_rates(s::VectorStates, x, rates) = VectorTangent(euclidean(s.dimension), x, rates)
read_rates(::VectorStates, x) = read_numbers(x)
move_derivative(s::VectorStates, x, change) = eye(s.dimension)
start_derivative(s::VectorStates, x, change) = -eye(s.dimension)

"""
    NumbersWithRates(value, rates)

The numbers of a function and their derivative matrix, with one row for each number and one column for each direction.
"""
struct NumbersWithRates
    value::Vector{Float64}
    rates::Matrix{Float64}
end

"""The values and the derivative matrix of the numbers and vectors that a function returned. The matrix is `nothing` for plain numbers."""
read_numbers(x::NumbersWithRates) = x.value, x.rates
read_numbers(x::ScalarJet) = [value(x)], Matrix(x.coefficients[2:end]')
read_numbers(x::VectorTangent) = x.value, x.rates
read_numbers(x::Real) = [Float64(x)], nothing
read_numbers(x::AbstractVector{<:Real}) = Vector{Float64}(x), nothing
function read_numbers(x::Union{Tuple,AbstractVector})
    parts = [read_numbers(y) for y in x]
    values = reduce(vcat, first.(parts))
    known = findfirst(p -> p[2] !== nothing, parts)
    known === nothing && return values, nothing
    p = size(parts[known][2], 2)
    return values, reduce(vcat, [r === nothing ? zeros(length(v), p) : r for (v, r) in parts])
end
