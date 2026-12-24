# Steered (rotor) convolutions (T_h x)(t) = Σ |x(τ)| Φ(x̂(τ)) h(t − τ) (Theorems 16 to 18).
#
# A steering field Φ takes a unit vector u to a rotation with Φ(u) e₁ = u. The convolution is time-invariant, but it is linear in x only if Φ(u) v
# is a bilinear product, which exists for N = 1, 2, 4 and 8.

"""
    minimal_rotor(u)

The rotation in the plane of e₁ and the unit vector u that takes e₁ to u. For `u = −e₁`, where the plane is not unique, it is the half-turn in the
plane of e₁ and e₂.
"""
function minimal_rotor(u::AbstractVector{<:Real})
    n = length(u)
    w = [0.0; u[2:n]]
    s = norm(w)
    out = eye(n)
    if s < 1e-15
        u[1] <= 0 && (out[1, 1] = out[2, 2] = -1.0)
        return out
    end
    v = w / s
    out += (u[1] - 1) * v * v'
    out[1, 1] = u[1]
    out[:, 1] += s * v
    out[1, :] -= s * v
    return out
end

"""
    cayley_dickson_product(a, b)

The product in ℝ, ℂ, ℍ, 𝕆, … for vectors of length 2ᵏ, where e₁ is the number 1.
"""
function cayley_dickson_product(a::AbstractVector{<:Real}, b::AbstractVector{<:Real})
    n = length(a)
    n == length(b) == 1 && return [float(a[1] * b[1])]
    iseven(n) && length(b) == n || throw(DimensionMismatch("The lengths must be the same power of two."))
    m = n ÷ 2
    conjugate(v) = [v[1]; -v[2:end]]
    a1, a2, b1, b2 = a[1:m], a[m+1:n], b[1:m], b[m+1:n]
    return [cayley_dickson_product(a1, b1) - cayley_dickson_product(conjugate(b2), a2);
            cayley_dickson_product(b2, a1) + cayley_dickson_product(a2, conjugate(b1))]
end

"""True for the sizes 1, 2, 4 and 8, for which a linear steering field exists (theorem of Hurwitz)."""
linear_steering_exists(n::Integer) = n in (1, 2, 4, 8)

"""The matrix of `v -> u v` in ℝ, ℂ, ℍ or 𝕆. For a unit vector u it is a rotation that takes e₁ to u."""
function left_multiplication(u::AbstractVector{<:Real})
    linear_steering_exists(length(u)) || throw(DimensionMismatch("Normed division algebras exist only for N = 1, 2, 4, 8 (Hurwitz)."))
    return reduce(hcat, [cayley_dickson_product(u, e) for e in eachcol(eye(length(u)))])
end

"""A random rotation matrix with the uniform (Haar) distribution: `random_rotation([rng], n)`."""
function random_rotation(rng::AbstractRNG, n::Integer)
    f = qr(randn(rng, n, n))
    q = Matrix(f.Q) * Diagonal([x < 0 ? -1.0 : 1.0 for x in diag(f.R)])
    det(q) < 0 && (q[:, 1] *= -1)
    return q
end
random_rotation(n::Integer) = random_rotation(default_rng(), n)

"""The rotation `Φ(u)⁻¹ g⁻¹ Φ(g u)`, which keeps e₁, for a steering field Φ, a rotation g and a unit vector u."""
stabilizer_factor(steering, g::AbstractMatrix{<:Real}, u::AbstractVector{<:Real}) = steering(u)' * g' * steering(g * u)

"""
    SteeredConvolution(kernel, steering = minimal_rotor)

The convolution `Σ_τ |x(τ)| Φ(x̂(τ)) h(t − τ)` of a periodic `T × N` signal with a `T × N` kernel h and a steering field Φ. The default is the rotor
convolution of Dalal. Use it as a function: `op(x)`.
"""
struct SteeredConvolution{F}
    kernel::Matrix{Float64}
    steering::F
    SteeredConvolution(kernel::AbstractMatrix{<:Real}, steering::F = minimal_rotor) where {F} = new{F}(kernel, steering)
end
Base.show(io::IO, c::SteeredConvolution) = print(io, "SteeredConvolution(T = ", size(c.kernel, 1), ", N = ", size(c.kernel, 2), ")")

"""The component of the kernel along e₁, which is the scalar kernel of the linear part."""
aligned_kernel(c::SteeredConvolution) = c.kernel[:, 1]

"""The kernel without its component along e₁."""
perpendicular_kernel(c::SteeredConvolution) = [zeros(size(c.kernel, 1)) c.kernel[:, 2:end]]

check_signal(c::SteeredConvolution, x) = size(x) == size(c.kernel) || throw(DimensionMismatch("Expected a signal of size $(size(c.kernel))."))

function (c::SteeredConvolution)(x::AbstractMatrix{<:Real})
    check_signal(c, x)
    y = zeros(size(x))
    for τ in axes(x, 1)
        v = x[τ, :]
        r = norm(v)
        r > 0 && (y += circshift(c.kernel * (r * c.steering(v / r))', (τ - 1, 0)))
    end
    return y
end

"""The convolution of every channel with the aligned kernel: the part of the operator that commutes with all rotations (Theorem 18)."""
function linear_part(c::SteeredConvolution, x::AbstractMatrix{<:Real})
    check_signal(c, x)
    h, t = aligned_kernel(c), size(x, 1)
    return [h[mod(i - j, t)+1] for i in 1:t, j in 1:t] * x
end

"""The rest of the operator, the convolution with the perpendicular kernel. Both parts add up to the operator (Theorem 16b)."""
nonlinear_part(c::SteeredConvolution, x::AbstractMatrix{<:Real}) = SteeredConvolution(perpendicular_kernel(c), c.steering)(x)

"""
    haar_average([rng], op, x, samples)

The mean of `g⁻¹ T[g x]` over random rotations g. It converges to [`linear_part`](@ref) with the rate `1/√samples`.
"""
function haar_average(rng::AbstractRNG, c::SteeredConvolution, x::AbstractMatrix{<:Real}, samples::Integer)
    check_signal(c, x)
    return sum(1:samples) do _
        g = random_rotation(rng, size(x, 2))
        c(x * g') * g
    end / samples
end
haar_average(c::SteeredConvolution, x::AbstractMatrix{<:Real}, samples::Integer) = haar_average(default_rng(), c, x, samples)

"""
    wiener_kernel(op)

The best linear approximation of the minimal rotor convolution for white Gaussian input: the matrices `h₁ I + h⊥ e₁ᵀ/(N − 1) − e₁ h⊥ᵀ`, a `T × N × N` array.
"""
function wiener_kernel(c::SteeredConvolution)
    period, n = size(c.kernel)
    h, p = aligned_kernel(c), perpendicular_kernel(c)
    return [h[t] * (i == j) + (j == 1 ? p[t, i] / (n - 1) : 0.0) - (i == 1 ? p[t, j] : 0.0) for t in 1:period, i in 1:n, j in 1:n]
end
