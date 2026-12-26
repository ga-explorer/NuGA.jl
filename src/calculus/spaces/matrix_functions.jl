# Derivatives of the matrix functions that the bivectors and the similitudes need. Rates are lists of matrices, one for each direction.

# B_k / k! of the series x / (exp(x) - 1)
const BERNOULLI = (1.0, -1 / 2, 1 / 12, 0.0, -1 / 720, 0.0, 1 / 30240, 0.0, -1 / 1209600, 0.0, 1 / 47900160, 0.0, -691 / 1307674368000, 0.0,
    1 / 74724249600, 0.0, -3617 / 10670622842880000)

skew(a::AbstractMatrix) = 0.5 * (a - a')
twice_skew(a::AbstractMatrix) = a - a'

function halvings(generator, size)
    n = opnorm(generator, Inf)
    isfinite(n) || throw(OverflowError("The generator is not finite."))
    return n > 0 ? max(0, exponent(n / size) + 1) : 0
end

# ∫₀¹ exp(s L) C' exp(s Lᵀ) ds for each C' of the rates.
#
# For L = C M with a skew-symmetric C and a symmetric M, the derivative of R = exp(C M) along C' is W M R with this skew-symmetric integral W.
# No inverse of M is needed.
function exponential_rates(generator::AbstractMatrix, rates)
    isempty(generator) && return rates
    steps = halvings(generator, 0.5)
    h = 2.0^-steps
    step = generator * h
    first_factor = exp(step)
    return map(rates) do rate
        term = rate * h
        total = copy(term)
        for k in 2:29
            term = twice_skew(step * term) / k   # the terms are skew-symmetric, so T Lᵀ = -(L T)ᵀ
            total += term
            maximum(abs, term) <= 1e-18 * maximum(abs, total) && break
        end
        factor = first_factor
        for _ in 1:steps   # W(2h) = W(h) + exp(hL) W(h) exp(hL)ᵀ
            total += factor * total * factor'
            factor = factor * factor
        end
        skew(total)
    end
end

# The inverse of exponential_rates: the rates C' of the logarithm for the rates W of exp(L). At a half turn the logarithm jumps from one branch
# to another, which is an error.
function logarithm_rates(generator::AbstractMatrix, rates)
    n = size(generator, 1)
    (n == 0 || isempty(rates)) && return rates
    f = schur(complex(Matrix(generator)))
    t, u = UpperTriangular(f.T), f.Z
    minimum(abs, exp.(diag(t)) .+ 1.0) <= 1e-12 * n && throw(ArgumentError("The logarithm has no derivative at a half turn."))
    steps = halvings(generator, 0.25)
    factors = [(exp(t * 2.0^-i), exp(t * -(2.0^-i))) for i in 1:steps]
    h = 2.0^-steps
    step = generator * h
    return map(rates) do rate
        y = u' * rate * conj(u)
        for (e, g) in factors   # solve W(2h) = W(h) + E W(h) Eᵀ with E = exp(hL) for W(h)
            x, scale = LAPACK.trsyl!('N', 'C', Matrix(g), Matrix(conj(e)), Matrix(g * y))
            y = x * inv(scale)
        end
        w = skew(real(u * y * transpose(u)))
        total, term = w, w
        for c in BERNOULLI[2:end]
            term = twice_skew(step * term)
            total += c * term
        end
        skew(total) / h
    end
end

# The Fréchet derivative of the principal logarithm at exp(L) for a change of exp(L)
function logarithm_derivative(generator::AbstractMatrix, change)
    f = schur(complex(Matrix(generator)))
    t, u = UpperTriangular(f.T), f.Z
    y = u' * change * u
    steps = halvings(generator, 0.25)
    for i in 1:steps   # solve E(2h) = F E(h) + E(h) F with F = exp(hL) for E(h)
        e = Matrix(exp(t * 2.0^-i))
        x, scale = LAPACK.trsyl!('N', 'N', e, e, Matrix(y))
        y = x * inv(scale)
    end
    h = 2.0^-steps
    step = generator * h
    term = real(u * y * u') * exp(-step)
    total = term
    for c in BERNOULLI[2:end]
        term = step * term - term * step
        total += c * term
    end
    return total / h
end

# (adj K, det K) of a square matrix. It works for a singular matrix as well.
function adjugate_and_determinant(k::AbstractMatrix)
    m = size(k, 1)
    m == 0 && return zeros(0, 0), 1.0
    f = svd(Matrix(k))
    if f.S[end] > 1e-3 * f.S[1]   # the inverse has smaller rounding errors than the singular vectors here
        d = det(k)
        return inv(Matrix(k)) * d, d
    end
    s = sign(det(f.U) * det(f.Vt))
    others = [prod(f.S[j] for j in 1:m if j != i; init = 1.0) for i in 1:m]
    return s * (f.V .* others') * f.U', s * prod(f.S)
end
trace_of_product(a, b) = dot(a, transpose(b))
