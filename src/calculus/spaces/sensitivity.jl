# The sensitivity of the exponential and the logarithm of bivectors to errors of their arguments.
#
# A condition number κ says how many digits a result can lose: a relative error e of the argument can cause a relative error κ·e of the result. Errors are
# measured by the root of the sum of the squared matrix entries. The estimates need only a few derivatives and adjoint derivatives, not the matrix of the
# derivative for all directions.

"""
    exponential_adjoint(bivector, Y)

The adjoint derivative of the exponential. For each bivector rate C' (a skew-symmetric coefficient matrix) and each matrix Y the sum of the products of the
entries of Y and of the derivative of the matrix `exp(B)` along C' equals the sum for the result and C'. If Y is the gradient of a function by the entries
of `exp(B)`, the result is its gradient by the coefficient matrix of B.
"""
function exponential_adjoint(b::Bivector, y::AbstractMatrix{<:Real})
    r = get_isometry_matrix(exp(b))
    return exponential_rates(Matrix(generator_matrix(b)'), [skew(y * (metric_matrix(b.space) * r)')])[1]
end
"""
    logarithm_adjoint(similitude, Y)

The adjoint derivative of the logarithm. For each angular velocity W of the similitude and each skew-symmetric matrix Y the sum of the products of the entries
of Y and of the rate of `get_logarithm_bivector(S)` equals the sum for the result and W. It is an error at a half turn, where the logarithm jumps.
"""
logarithm_adjoint(f::Similitude, y::AbstractMatrix{<:Real}) = logarithm_rates(Matrix(generator_matrix(get_logarithm_bivector(f))'), [skew(y)])[1]

# The root of the largest eigenvalue of a symmetric operator on the skew-symmetric matrices, by power iteration
function root_of_largest_eigenvalue(apply, n)
    # The fractions of k² φ look random, and every language gives the same numbers.
    x = skew([mod(Float64((i - 1) * n + j)^2 * 0.6180339887498949, 1.0) - 0.5 for i in 1:n, j in 1:n])
    last, new = 0.0, 0.0
    for _ in 1:100
        x = apply(x / norm(x))
        new = norm(x)
        (!isfinite(new) || new == 0.0) && return new
        abs(new - last) <= 1e-4 * new && break
        last = new
    end
    return sqrt(new)
end

"""
    exponential_condition(bivector)

An estimate of the relative condition number of `exp(bivector)`. It is a lower bound, in general within 1%.
"""
function exponential_condition(b::Bivector)
    n, size = dimensions(b), norm(coefficients_matrix(b))
    (n < 2 || size == 0.0) && return 0.0
    l = generator_matrix(b)
    r = get_isometry_matrix(exp(b))
    g = metric_matrix(b.space) * r
    g = g * g'
    return root_of_largest_eigenvalue(c -> exponential_rates(Matrix(l'), [skew(exponential_rates(l, [c])[1] * g)])[1], n) * size / norm(r)
end
"""
    logarithm_condition(similitude)

An estimate of the relative condition number of `get_logarithm_bivector(similitude)` for errors that keep the similitude an isometry times a number. It is a
lower bound, in general within 1%. It is infinite at a half turn, where the logarithm jumps, and at the identity, where the logarithm is zero.
"""
function logarithm_condition(f::Similitude)
    b = get_logarithm_bivector(f)
    n, size = space_dimensions(f), norm(coefficients_matrix(b))
    n < 2 && return 0.0
    size == 0.0 && return Inf
    is_degenerate(f.space) && throw(ArgumentError("The condition number of the logarithm needs a metric that is not degenerate."))
    l = generator_matrix(b)
    r = get_isometry_matrix(f)
    mr = metric_matrix(f.space) * r
    # The squared size of the change W M R of the matrix is a quadratic form of W with the matrix G = M R Rᵀ M.
    lam, v = eigen(Symmetric(mr * mr'))
    function apply(w)   # the rates C = L⁻¹(W) of the logarithm, for the operator L⁻ᵀ G⁻¹ L⁻¹ with the same largest eigenvalue
        x = v' * logarithm_rates(Matrix(l'), [w])[1] * v
        return logarithm_rates(l, [skew(v * (2.0 * x ./ (lam .+ lam')) * v')])[1]
    end
    try
        return root_of_largest_eigenvalue(apply, n) * norm(r) / size
    catch e
        e isa ArgumentError || rethrow()
        return Inf
    end
end
