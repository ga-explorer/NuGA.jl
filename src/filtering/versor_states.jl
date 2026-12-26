# States that are versors of a space.

"""States that are versors. `versor_group(states)` holds the generators."""
abstract type AbstractVersorStates <: StateSpace end

"""
    VersorStates(space, generators = nothing; side = :body)

The versors that are products of exponentials of some bivectors.

`generators` is a list of bivectors or coefficient matrices. Their commutators must be combinations of them. Without a list, all bivectors of the space
are generators. The error of a versor X̂ acts on the `side` `:body`, `X = X̂ exp(δ)`, or `:world`, `X = exp(δ) X̂`.

See also [`change_bivector`](@ref), [`change_coordinates`](@ref), [`change_versor`](@ref), [`adjoint_matrix`](@ref),
[`commutator_matrix`](@ref) and [`with_side`](@ref).
"""
struct VersorStates{S<:Space} <: AbstractVersorStates
    space::S
    generators::Vector{Matrix{Float64}}
    side::Symbol
    maps::Matrix{Float64}           # the maps of the generators as columns
    inverse::Matrix{Float64}
    structure::Vector{Matrix{Float64}}  # the matrix of B -> [Gᵢ, B] for each generator
end
function VersorStates(space::Space, generators = nothing; side::Symbol = :body)
    n, m = dimensions(space), metric_matrix(space)
    c = if generators === nothing
        [(b = zeros(n, n); b[i, j] = 1; b[j, i] = -1; b) for i in 1:n for j in i+1:n]
    else
        [g isa AbstractMatrix ? Matrix{Float64}(g) : Matrix{Float64}(coefficients_matrix(g)) for g in generators]
    end
    # The product of two null vectors moves no vector. It can appear in a commutator, so the maps are compared.
    maps = reduce(hcat, [vec(b * m) for b in c]; init = zeros(n * n, 0))
    rank(maps) == length(c) || throw(ArgumentError("the generators must be independent"))
    s = VersorStates{typeof(space)}(space, c, checked_side(side), maps, pinv(maps), Matrix{Float64}[])
    structure = [read_bivectors(s, [a * m * b - b * m * a for b in c]) for a in c]
    return VersorStates{typeof(space)}(space, c, side, maps, s.inverse, structure)
end
checked_side(side) = side in (:body, :world) ? side : throw(ArgumentError("the side of an error is :body or :world"))
versor_group(s::VersorStates) = s
dimension(s::AbstractVersorStates) = length(versor_group(s).generators)
is_body(s::AbstractVersorStates) = s.side === :body
isometry(x) = Matrix{Float64}(get_isometry_matrix(x))

"""
    with_side(states, side)
    with_side(gaussian, side)

The same versors with the error on the side `:body` or `:world`. For a [`Gaussian`](@ref), the conversion of the covariance is exact.
"""
with_side(s::VersorStates, side::Symbol) = VersorStates(s.space, s.generators, checked_side(side), s.maps, s.inverse, s.structure)

# A product of many versors becomes a product of a few reflections again, so that a filter does not become slower with each step.
function check_state(s::AbstractVersorStates, x)
    space = versor_group(s).space
    return length(x) <= 6 * dimensions(space) ? x : similitude_from_isometry_matrix(space, isometry(x))
end

# The coordinates of bivectors, as columns
function read_bivectors(s::VersorStates, ws, rounding = 0.0)
    m = metric_matrix(s.space)
    flat = reduce(hcat, [vec(w * m) for w in ws]; init = zeros(Base.size(s.maps, 1), 0))
    x = s.inverse * flat
    maximum(abs, s.maps * x - flat; init = 0.0) > 1e-8 * maximum(abs, flat; init = 0.0) + rounding &&
        throw(ArgumentError("the bivector is not a combination of the generators"))
    return x
end
combined_bivector(s::VersorStates, d) = sum(d[k] * s.generators[k] for k in eachindex(d); init = zeros(dimensions(s.space), dimensions(s.space)))

"""The bivector `Σ δₖ Gₖ` of a change."""
change_bivector(s::AbstractVersorStates, d) = (g = versor_group(s); bivector(g.space, combined_bivector(g, d)))
"""The numbers δ with `Σ δₖ Gₖ` equal to a bivector."""
change_coordinates(s::AbstractVersorStates, b) = vec(read_bivectors(versor_group(s), [coefficients_matrix(b)]))
"""The versor `exp(Σ δₖ Gₖ)` of a change."""
change_versor(s::AbstractVersorStates, d) = exp(change_bivector(s, d))
"""The coordinates of the logarithm of a versor, the inverse of [`change_versor`](@ref). `size` is the size of the numbers in its factors."""
versor_change(s::AbstractVersorStates, x; size::Real = 1.0) =
    vec(read_bivectors(versor_group(s), [coefficients_matrix(get_logarithm_bivector(x))], 1e-12 * size))

"""The matrix of `B -> X B X⁻¹` on the coordinates."""
adjoint_matrix(s::AbstractVersorStates, x) = (r = isometry(x); g = versor_group(s); read_bivectors(g, [r * c * r' for c in g.generators]))
"""The matrix of `B -> [δ, B]` on the coordinates."""
commutator_matrix(s::AbstractVersorStates, d) = (p = dimension(s); sum(d[k] * versor_group(s).structure[k] for k in eachindex(d); init = zeros(p, p)))
# (exp(A) − 1) / A
function phi(a)
    n = Base.size(a, 1)
    return exp([a eye(n); zeros(n, 2n)])[1:n, n+1:2n]
end

move(s::AbstractVersorStates, x::Similitude, change) = (step = change_versor(s, change); is_body(s) ? compose(x, step) : compose(step, x))
function difference(s::AbstractVersorStates, x, y)
    back = get_inverse(x)
    # The rounding error of the product belongs to the size of its factors.
    size = maximum(abs, isometry(x)) * maximum(abs, isometry(y))
    return versor_change(s, is_body(s) ? compose(back, y) : compose(y, back); size)
end
function with_rates(s::AbstractVersorStates, x, rates)
    r = is_body(s) ? adjoint_matrix(s, x) * rates : rates
    return SimilitudeTangent(x, zeros(Base.size(r, 2)), [combined_bivector(versor_group(s), d) for d in eachcol(r)])
end
read_rates(::AbstractVersorStates, x) = x, nothing
function read_rates(s::AbstractVersorStates, x::SimilitudeTangent)
    all(iszero, x.scale_rates) || throw(ArgumentError("the scaling factor of the versor changes"))
    rates = read_bivectors(versor_group(s), x.bivector_rates)
    return x.value, is_body(s) ? adjoint_matrix(s, get_inverse(x.value)) * rates : rates
end
move_derivative(s::AbstractVersorStates, x, change) = (a = commutator_matrix(s, change); phi(is_body(s) ? -a : a))
start_derivative(s::AbstractVersorStates, x, change) = (a = commutator_matrix(s, change); -inv(phi(is_body(s) ? a : -a)))

"""
    MotorStates(model, group = :rigid; side = :body)

The transformations of a group as versors of PGA or CGA.

`model` is a [`PGaGeometricSpace`](@ref) for `:translation`, `:rotation` and `:rigid`, or a conformal space, which has the group `:similarity` too. The
coordinates of a change are a velocity: first the vector a, then the entries (j, i) of Ω for the pairs i < j in the order (1,2), (1,3), …, (2,3), …,
and then λ for similarities. A point y moves with `a + Ω y + λ y`.

[`decode_motion`](@ref)`(model, versor)` and [`motion_versor`](@ref) convert between versors and motions `x -> s R x + t`. See also
[`change_of`](@ref), [`covariance_of`](@ref) and [`velocity_of`](@ref).
"""
struct MotorStates{G<:GeometricModel,V<:VersorStates} <: AbstractVersorStates
    model::G
    group::Symbol
    side::Symbol
    versors::V
    fields::VelocityField
end
function MotorStates(model::GeometricModel, group::Symbol = :rigid; side::Symbol = :body)
    group === :conformal && throw(ArgumentError("a filter needs translations, rotations, rigid motions or similarities"))
    model isa PGaGeometricSpace && group === :similarity &&
        throw(ArgumentError("PGA versors are Euclidean motions. Use a conformal space for this group."))
    n = Geometry.dimensions(model)
    fields = group_fields(group, n)
    generators = with_velocity_field(model, translation(model, zeros(n)), fields).bivector_rates
    return MotorStates(model, group, side, VersorStates(model.space, generators; side), fields)
end
versor_group(s::MotorStates) = s.versors
with_side(s::MotorStates, side::Symbol) = MotorStates(s.model, s.group, checked_side(side), s.versors, s.fields)

"""
    change_of(states; linear = zeros(n), angular = zeros(n, n), scale = 0.0)

The coordinates of a velocity of [`MotorStates`](@ref). `angular` is a skew-symmetric matrix, or the vector ω in three dimensions.
"""
function change_of(s::MotorStates; linear = nothing, angular = nothing, scale::Real = 0.0)
    n, f = Geometry.dimensions(s.model), s.fields
    a = linear === nothing ? zeros(n) : Vector{Float64}(linear)
    w = angular === nothing ? zeros(n, n) : angular isa AbstractMatrix ? Matrix{Float64}(angular) : Geometry.cross_matrix(angular)
    d = f.linear' * a + [dot(x, w) / 2 for x in f.angular] + f.scale * scale
    c = combined(f, d)
    near(x, y) = all(abs.(x .- y) .<= 1e-8 .+ 1e-5 .* abs.(y))
    near(c.linear[:, 1], a) && near(c.angular[1], w) && near(c.scale[1], scale) || throw(ArgumentError("the group does not have this velocity"))
    return d
end
"""
    covariance_of(states; linear = 0.0, angular = 0.0, scale = 0.0)

Independent errors with one standard deviation for each part of the change of [`MotorStates`](@ref): lengths, angles in radians, relative lengths.
"""
function covariance_of(s::MotorStates; linear::Real = 0.0, angular::Real = 0.0, scale::Real = 0.0)
    f = s.fields
    return covariance_from_deviations([any(!iszero, f.linear[:, k]) * linear + any(!iszero, f.angular[k]) * angular + (f.scale[k] != 0) * scale for k in 1:dimension(s)])
end
"""The [`RigidVelocity`](@ref) with these coordinates of [`MotorStates`](@ref)."""
velocity_of(s::MotorStates, d) = (c = combined(s.fields, d); RigidVelocity(c.linear[:, 1], c.angular[1], c.scale[1]))
