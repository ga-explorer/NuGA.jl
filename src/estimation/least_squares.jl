# The Levenberg-Marquardt method for unknowns that live in a group.

"""
    LeastSquaresResult

The best state that [`least_squares`](@ref) found, with the fields `state`, `residuals`, `iterations` and `is_converged`. The root of the sum of the
squared residuals is [`fit_error`](@ref)`(result)`.
"""
struct LeastSquaresResult{X}
    state::X
    residuals::Vector{Float64}
    iterations::Int
    is_converged::Bool
end
"""The root of the sum of the squared residuals of a result."""
fit_error(r::LeastSquaresResult) = norm(r.residuals)

"""
    least_squares(evaluate, move, start; max_iterations = 100, tolerance = 1e-10, size = 0.0)

Minimise `½ |r(x)|²`.

`evaluate(x, with_rates)` returns the residuals r and, if asked, their Jacobian matrix for small steps d of `move(x, d)` from `d = 0`; otherwise
`nothing`. The method stops when the Jacobian can explain only the fraction `tolerance` of the residuals. `size` is the size of the numbers whose
difference is r. Residuals of `1e-14 · size` count as zero.
"""
function least_squares(evaluate, move, start; max_iterations::Integer = 100, tolerance::Real = 1e-10, size::Real = 0.0)
    x = start
    r, jacobian = evaluate(x, true)
    error = norm(r)
    size = max(size, error)
    damping, growth = 1e-3, 4.0
    n = Base.size(jacobian, 2)
    scales = zeros(n)
    for iteration in 0:max_iterations
        all(isfinite, r) && all(isfinite, jacobian) || return LeastSquaresResult(x, r, iteration, false)
        # The part of the residuals that a step can remove to first order
        scales = max.(scales, norm.(eachcol(jacobian)))
        units = [s > 0 ? s : 1.0 for s in scales]
        scaled = jacobian ./ units'
        reducible = norm(scaled * minimum_norm_solution(scaled, -r, 1e-13)[1])
        reducible <= tolerance * error + 1e-14 * size && return LeastSquaresResult(x, r, iteration, true)
        iteration == max_iterations && break
        candidate = x
        while true
            step = [scaled; sqrt(damping) * eye(n)] \ [-r; zeros(n)]
            trial = Inf
            try
                candidate = move(x, step ./ units)
                trial = norm(evaluate(candidate, false)[1])
            catch problem # the step leaves the domain of the function
                problem isa InterruptException && rethrow()
            end
            if trial < error
                predicted = norm(scaled * step)^2 / 2 + damping * dot(step, step)
                gain = (error - trial) * (error + trial) / 2 / predicted
                damping = max(damping * max(0.1, 1 - (2gain - 1)^3), 1e-15)
                growth = 4.0
                break
            end
            damping *= growth
            growth *= 2
            # No step reduces the error. A possible reduction below the rounding error of |r|² means success.
            damping > 1e15 && return LeastSquaresResult(x, r, iteration, reducible <= 1e-7 * error)
        end
        x = candidate
        r, jacobian = evaluate(x, true)
        error = norm(r)
    end
    return LeastSquaresResult(x, r, Int(max_iterations), false)
end
"""The solution of least norm, and the rank for the relative tolerance."""
function minimum_norm_solution(a::AbstractMatrix, b::AbstractVector, tolerance::Real)
    f = svd(a)
    k = count(>(tolerance * maximum(f.S; init = 0.0)), f.S)
    return f.V[:, 1:k] * ((f.U[:, 1:k]' * b) ./ f.S[1:k]), k
end
