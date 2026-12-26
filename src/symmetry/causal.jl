# Causal passivity of state-space models, and the exact stability margin of loops that are not normal.
#
# Theorem 19 tests the passivity of a transfer function on the frequency axis. A causal device also needs all poles inside the stability region.
# Theorem 21 has a margin for normal matrices, which this file extends to all matrices. Both tests look for the minimum of a function over all
# frequencies. The frequencies where such a function has a given value are eigenvalues of a matrix, so no frequency grid is needed.

# Poles that are closer to the unit circle than this belong to it.
const POLE_BOUNDARY = 1e-9

"""
The minimum of a function on the unit circle, and its angle.

`crossings(level, start)` returns numbers z. The points of the circle where the function has the value `level` are among them, if it is larger at
`start`. `angles` are the first points. If the function has the same value at all of them, it must be constant.
"""
function minimum_on_circle(value, crossings, angles)
    angles = collect(Float64, angles)
    values = [value(cis(a)) for a in angles]
    scale = maximum(abs, values)
    for _ in 1:50
        best, top = argmin(values), argmax(values)
        values[top] - values[best] <= 1e-13 * scale && break
        # The function is below the level between two crossings. Other eigenvalues do no harm.
        a = sort!([angle(z) for z in crossings(values[best], cis(angles[top])) if isfinite(z) && z != 0])
        isempty(a) && break
        more = [a; 0.5 * (a + [a[2:end]; a[1] + 2pi])]
        found = [value(cis(x)) for x in more]
        k = argmin(found)
        improvement = values[best] - found[k]
        improvement > 0 || break
        push!(angles, more[k])
        push!(values, found[k])
        improvement <= 1e-14 * scale && break
    end
    best = argmin(values)
    return values[best], rem2pi(angles[best], RoundNearest)
end

"""The finite numbers z for which `z E − F` is singular. It must be regular at `start`."""
pencil_roots(e, f, start) = [start - 1 / mu for mu in eigvals((start * e - f) \ e) if abs(mu) > 1e-300]

# ------------------------------------------------------------------------------------------- passivity

"""
    ModePassivity

The passivity of one mode.

- `mode`: the [`Mode`](@ref) of the ports, or `nothing` for a test without a symmetry.
- `margin`: the smallest eigenvalue of the Hermitian part of the transfer block over all frequencies, or `-Inf` if a pole forbids passivity.
- `frequency`: where the smallest value is, in radians for each unit of time, or for each step of a discrete model.
- `is_passive`.
"""
struct ModePassivity
    mode::Union{Nothing,Mode}
    margin::Float64
    frequency::Float64
    is_passive::Bool
end

"""The result of [`passivity`](@ref), with one [`ModePassivity`](@ref) in `modes` for each mode."""
struct CausalPassivity
    modes::Vector{ModePassivity}
end
"""True if the device never gives back more energy than it got."""
is_passive(p::CausalPassivity) = all(m.is_passive for m in p.modes)
"""The mode with the smallest margin."""
worst(p::CausalPassivity) = argmin(m -> m.margin, p.modes)
"""The resistance that can be taken away from every port without losing passivity, or the margin of a [`StabilityMargin`](@ref)."""
margin(p::CausalPassivity) = worst(p).margin

"""
    StateSpaceModel(A, B, C, D; is_discrete = false)

The system `x' = A x + B u`, `y = C x + D u`. For a discrete model, x' is the next state.

See [`response`](@ref), [`passivity`](@ref), [`storage`](@ref) and [`discretized`](@ref).
"""
struct StateSpaceModel{T<:Union{Float64,ComplexF64}}
    a::Matrix{T}
    b::Matrix{T}
    c::Matrix{T}
    d::Matrix{T}
    is_discrete::Bool
end
function StateSpaceModel(a::AbstractMatrix, b::AbstractMatrix, c::AbstractMatrix, d::AbstractMatrix; is_discrete::Bool = false)
    n = size(a, 1)
    size(a, 2) == n == size(b, 1) == size(c, 2) && size(d) == (size(c, 1), size(b, 2)) ||
        throw(DimensionMismatch("the matrices do not fit together"))
    T = any(eltype(x) <: Complex for x in (a, b, c, d)) ? ComplexF64 : Float64
    return StateSpaceModel{T}(a, b, c, d, is_discrete)
end

transfer(m::StateSpaceModel, z) = m.d + m.c * ((z * I - m.a) \ m.b)
"""
    response(model, frequency)

The transfer matrix at a frequency, in radians for each unit of time or for each step.
"""
response(m::StateSpaceModel, w::Real) = isinf(w) ? complex(m.d) : transfer(m, m.is_discrete ? cis(w) : complex(0.0, w))

function bilinear(m::StateSpaceModel, rate = nothing)
    m.is_discrete && return m, 0.0
    n = size(m.a, 1)
    n == 0 && return StateSpaceModel(m.a, m.b, m.c, m.d; is_discrete = true), something(rate, 1.0)
    if rate === nothing
        speeds = abs.(eigvals(m.a))
        speeds = filter(>(1e-9 * maximum(speeds)), speeds)
        rate = isempty(speeds) ? 1.0 : exp(sum(log, speeds) / length(speeds))
        # An unstable pole can be equal to the rate.
        while cond(rate * I - m.a) > 1e8 * max(1.0, opnorm(m.a) / rate)
            rate *= 1.1
        end
    end
    inverse, root = inv(rate * I - m.a), sqrt(2rate)
    return StateSpaceModel(inverse * (rate * I + m.a), root * inverse * m.b, root * m.c * inverse, m.d + m.c * inverse * m.b; is_discrete = true), rate
end
"""
    discretized(model, rate)

The discrete model with `s = rate · (z − 1) / (z + 1)`.

This bilinear transform keeps passivity, the margin and the storage function. For steps of the time T, the rate is 2/T.
"""
discretized(m::StateSpaceModel, rate::Real) = m.is_discrete ? throw(ArgumentError("the model is discrete already")) : bilinear(m, Float64(rate))[1]

"""
    passivity(model, group = nothing; tolerance = 1e-9)

Tests if a [`StateSpaceModel`](@ref) is passive, with one small test for each mode of a symmetry of the ports. The result is a
[`CausalPassivity`](@ref).

The model is passive if and only if its transfer matrix is positive real. That includes lossless parts, whose poles are on the boundary of the
stability region: these poles must be simple, and their residues must be positive semidefinite. They have no influence on the margin.

`group` acts on the ports, and the transfer matrix must commute with it. `tolerance` is relative to the size of the transfer matrix.
"""
function passivity(m::StateSpaceModel, group = nothing; tolerance::Real = 1e-9)
    size(m.d, 1) == size(m.d, 2) || throw(ArgumentError("a passive model needs as many outputs as inputs"))
    model, rate = bilinear(m)
    frequency(a) = m.is_discrete ? a : abs(a) > pi - 1e-12 ? Inf : rate * tan(0.5a)
    if group === nothing
        parts = Tuple{Union{Nothing,Mode},Matrix}[(nothing, eye(size(m.d, 1)))]
    else
        modes = modes_of(group)
        for z in (1.3 + 0.4im, -0.7 + 1.1im, 0.2 - 1.6im)
            h = transfer(model, z)
            maximum(maximum(abs, x - mode_operator(modes, blocks(modes, x))) for x in (real(h), imag(h))) > 1e-8 * maximum(abs, h) &&
                throw(ArgumentError("the transfer matrix does not commute with the group"))
        end
        parts = [(mode, (u = analysis(mode)[1]; u / norm(u[1, :]))) for mode in modes]
    end
    return CausalPassivity(map(parts) do (mode, u)
        small = StateSpaceModel(model.a, model.b * u', u * model.c, u * model.d * u'; is_discrete = true)
        value, a, scale = passivity_margin(without_hidden_states(small))
        ModePassivity(mode, value, frequency(a), value >= -tolerance * scale)
    end)
end

"""The model without the states that the input does not reach or the output does not show."""
function without_hidden_states(m::StateSpaceModel)
    v = reachable(m.a, m.b)
    a, b, c = v' * m.a * v, v' * m.b, m.c * v
    w = reachable(Matrix(a'), Matrix(c'))
    return StateSpaceModel(w' * a * w, w' * b, c * w, m.d; is_discrete = true)
end
"""An orthonormal basis of the smallest subspace that contains the columns of B and that A maps to itself."""
function reachable(a, b)
    n = size(a, 1)
    T = promote_type(eltype(a), eltype(b))
    basis = zeros(T, n, 0)
    n == 0 && return basis
    scale, new = max(opnorm(a), 1e-300), Matrix{T}(b / max(opnorm(b), 1e-300))
    while size(new, 2) > 0 && size(basis, 2) < n
        for _ in 1:2
            new = new - basis * (basis' * new)
        end
        f = svd(new)
        new = f.U[:, f.S.>1e-11]
        basis = [basis new]
        new = a * new / scale
    end
    return basis
end

"""The margin, its angle and the size of the transfer matrix, for a discrete model without hidden states."""
function passivity_margin(model::StateSpaceModel)
    a, b, c, d = (complex(x) for x in (model.a, model.b, model.c, model.d))
    n, m = size(b)
    poles = n > 0 ? eigvals(a) : ComplexF64[]
    scale = max(opnorm(d) + (n > 0 ? opnorm(b) * opnorm(c) : 0.0), 1e-300)
    if n > 0
        outer = argmax(abs, poles)
        abs(outer) > 1 + POLE_BOUNDARY && return -Inf, angle(outer), scale
    end
    # A lossless part K (z + λ)/(z − λ) with K = Kᴴ ≥ 0 has no influence on the Hermitian part.
    edge = filter(p -> abs(p) >= 1 - POLE_BOUNDARY, poles)
    while !isempty(edge)
        near = filter(p -> abs(p - edge[1]) < 1e-6, edge)
        edge = filter(p -> abs(p - near[1]) >= 1e-6, edge)
        k = length(near)
        pole = sum(near) / k
        pole /= abs(pole)
        f = svd(a - pole * I)
        right, left = f.V[:, n-k+1:n], f.U[:, n-k+1:n]
        link = left' * right
        # A pole that is not simple has fewer eigenvectors.
        (f.S[n-k+1] > 1e-6 || svdvals(link)[end] < 1e-7) && return -Inf, angle(pole), scale
        projection = right * (link \ left')
        residue = 0.5 * conj(pole) * (c * projection * b)
        (maximum(abs, residue - residue') > 1e-7 * scale || eigmin(Hermitian(0.5 * (residue + residue'))) < -1e-7 * scale) &&
            return -Inf, angle(pole), scale
        b, d, a = b - projection * b, d - residue, a - pole * projection
    end
    value(z) = (h = d + c * ((z * I - a) \ b); 0.5 * eigmin(Hermitian(h + h')))
    e = [eye(n) zeros(n, n + m); zeros(n, n) a' c'; zeros(m, 2n + m)]
    crossings(level, start) =
        pencil_roots(e, [a zeros(n, n) b; zeros(n, n) eye(n) zeros(n, m); -c -b' 2level*eye(m)-(d + d')], start)
    points = 2n * m + 3
    inside = n > 0 ? [angle(p) for p in eigvals(a) if p != 0] : Float64[]
    smallest, a0 = minimum_on_circle(value, crossings, [[2pi * i / points for i in 0:points-1]; inside])
    return smallest, a0, scale
end

"""
    storage(model)

The smallest matrix X for which `½ xᵀ X x` is a storage function: it never grows by more than the supplied `uᵀ y`.

The Riccati equation is the one of a Kalman filter for the transposed system. The model must be real, strictly passive and stable.
"""
function storage(m::StateSpaceModel)
    m isa StateSpaceModel{Float64} || throw(ArgumentError("the storage function needs a real model"))
    report = passivity(m; tolerance = 0.0)
    model = bilinear(m)[1]
    f, b, c, r = model.a, model.b, model.c, model.d + model.d'
    margin(report) > 0 && maximum(abs, eigvals(f); init = 0.0) < 1 - POLE_BOUNDARY ||
        throw(ArgumentError("the model is not strictly passive and stable"))
    # X = Fᵀ X (1 + G X)⁻¹ F + X₀, where each round doubles the number of steps.
    f, g, x = f - b * (r \ c), -b * (r \ b'), c' * (r \ c)
    for _ in 1:60
        left = (I + g * x) \ f
        more = f' * x * left
        g = g + f * ((I + g * x) \ (g * f'))
        f, x = f * left, x + 0.5 * (more + more')
        g = 0.5 * (g + g')
        maximum(abs, more; init = 0.0) <= 1e-17 * maximum(abs, x; init = 0.0) && break
    end
    return x
end

# ------------------------------------------------------------------------------------------- stability

"""
    ModeMargin

The stability of one mode.

- `mode`: the [`Mode`](@ref), or `nothing` for a test without a symmetry.
- `margin`: the size of the smallest complex perturbation of the block that moves an eigenvalue to the boundary of the stability region. Zero if the
  block is not stable.
- `frequency`: the frequency at which it does.
- `eigenvalue_margin`: the distance of the eigenvalues from the boundary, which is the margin of a normal block (Theorem 21). It is negative if the
  block is not stable.
"""
struct ModeMargin
    mode::Union{Nothing,Mode}
    margin::Float64
    frequency::Float64
    eigenvalue_margin::Float64
end

"""
    StabilityMargin(matrix, group = nothing; is_discrete = false, tolerance = 1e-9)

The unbalance margin of any state matrix, computed for each mode of its symmetry.

`x' = (A + Δ) x` is stable for every perturbation with `‖Δ‖₂ < margin(result)`, balanced or not. A complex Δ of this size exists that makes it
unstable, see [`smallest_perturbation`](@ref). For real perturbations the true margin can be larger. If A is normal, the result is the one of
[`BalancedStability`](@ref). If not, the distance of the eigenvalues from the boundary is too large.

`group` must commute with A. Without it, the matrix is one block. For `is_discrete`, x' is the next state.
"""
struct StabilityMargin{T<:Union{Float64,ComplexF64}}
    matrix::Matrix{T}
    is_discrete::Bool
    modes::Vector{ModeMargin}
end
function StabilityMargin(matrix::AbstractMatrix, group = nothing; is_discrete::Bool = false, tolerance::Real = 1e-9)
    a = eltype(matrix) <: Complex && any(!iszero, imag(matrix)) ? Matrix{ComplexF64}(matrix) : Matrix{Float64}(real(matrix))
    group === nothing && return StabilityMargin(a, is_discrete, [block_margin(nothing, a, is_discrete)])
    a isa Matrix{Float64} || throw(ArgumentError("a matrix with a symmetry group must be real"))
    modes = modes_of(group)
    parts = blocks(modes, a)
    maximum(abs, a - mode_operator(modes, parts)) > tolerance * maximum(abs, a) &&
        throw(ArgumentError("the matrix does not commute with the group"))
    return StabilityMargin(a, is_discrete, [block_margin(m, b, is_discrete) for (m, b) in zip(modes, parts)])
end

function block_margin(mode, a, is_discrete)
    n = size(a, 1)
    poles = complex(eigvals(a))
    distances = is_discrete ? 1 .- abs.(poles) : -real(poles)
    k = argmin(distances)
    distance = distances[k]
    distance <= 0 && return ModeMargin(mode, 0.0, is_discrete ? angle(poles[k]) : imag(poles[k]), distance)
    smallest(z) = svdvals(z * I - a)[end]
    if is_discrete
        zero = zeros(n, n)
        crossings(level, start) = pencil_roots([eye(n) zero; level*eye(n) a'], [a level*eye(n); zero eye(n)], start)
        points = 2n + 3
        value, frequency = minimum_on_circle(smallest, crossings, [[2pi * i / points for i in 0:points-1]; angle.(poles)])
        return ModeMargin(mode, value, frequency, distance)
    end
    # On the imaginary axis, the crossings are the imaginary eigenvalues of a Hamiltonian matrix.
    best, frequency = findmin(w -> smallest(complex(0.0, w)), [imag(poles); 0.0])
    frequency = [imag(poles); 0.0][frequency]
    for _ in 1:50
        w = sort(imag(complex(eigvals([a best*eye(n); -best*eye(n) -a']))))
        w = [w; 0.5 * (w[2:end] + w[1:end-1])]
        value, i = findmin(x -> smallest(complex(0.0, x)), w)
        improvement = best - value
        improvement > 0 && ((best, frequency) = (value, w[i]))
        improvement <= 1e-14 * best && break
    end
    return ModeMargin(mode, best, frequency, distance)
end

is_stable(s::StabilityMargin) = all(m.margin > 0 for m in s.modes)
worst(s::StabilityMargin) = argmin(m -> m.margin, s.modes)
margin(s::StabilityMargin) = worst(s).margin
"""The distance of the eigenvalues from the boundary of the stability region."""
eigenvalue_margin(s::StabilityMargin) = minimum(m.eigenvalue_margin for m in s.modes)
certifies(s::StabilityMargin, perturbation::AbstractMatrix{<:Number}) = opnorm(perturbation) < margin(s)
"""
    smallest_perturbation(result::StabilityMargin)

A complex matrix Δ with `‖Δ‖₂ = margin(result)` for which A + Δ has an eigenvalue on the boundary.
"""
function smallest_perturbation(s::StabilityMargin)
    w = worst(s).frequency
    f = svd((s.is_discrete ? cis(w) : complex(0.0, w)) * I - s.matrix)
    return f.S[end] * f.U[:, end] * f.V[:, end]'
end
