# Tests that tell whether the covariance of a filter agrees with its errors.

"""The difference between `log Γ(x)` and the first terms of Stirling's formula, for x ≥ 15."""
stirling_rest(x) = evalpoly(1 / (x * x), (1 / 12, -1 / 360, 1 / 1260, -1 / 1680, 1 / 1188, -691 / 360360)) / x
function log_gamma(x)
    product = 1.0
    while x < 15
        product *= x
        x += 1
    end
    return (x - 0.5) * log(x) - x + 0.5 * log(2pi) + stirling_rest(x) - log(product)
end
"""`xᵃ e⁻ˣ / Γ(a)`"""
function gamma_front(a, x)
    a > 15 || return exp(a * log(x) - x - log_gamma(a))
    u = (x - a) / a # without the cancellation of large logarithms
    return exp(a * (log1p(u) - u) - stirling_rest(a)) * sqrt(a / 2pi)
end
"""The regularised lower and upper incomplete gamma functions P(a, x) and Q(a, x)."""
function incomplete_gamma(a, x)
    x <= 0 && return (0.0, 1.0)
    if x < a + 1
        term = total = 1 / a
        n = a
        while term > 1e-17 * total
            n += 1
            term *= x / n
            total += term
        end
        p = total * gamma_front(a, x)
        return (p, 1 - p)
    end
    b = x + 1 - a
    c, d = 1e300, 1 / b
    h = d
    for i in 1:100_000
        k = -i * (i - a)
        b += 2
        d = 1 / (k * d + b)
        c = b + k / c
        h *= d * c
        abs(d * c - 1) < 1e-16 && break
    end
    q = h * gamma_front(a, x)
    return (1 - q, q)
end

"""
    chi_squared_quantile(probability, degrees_of_freedom)

The number that a sample of the χ² distribution does not exceed with this probability.
"""
function chi_squared_quantile(probability::Real, degrees_of_freedom::Integer)
    0 <= probability < 1 || throw(ArgumentError("the probability must be at least 0 and less than 1"))
    a = 0.5 * degrees_of_freedom
    (probability == 0 || a == 0) && return 0.0
    # Newton's method for the logarithm of x, inside an interval that always contains the solution.
    low, high = 0.0, max(a, 1.0)
    while incomplete_gamma(a, high)[1] < probability
        low, high = high, 2high
    end
    x = 0.5 * (low + high)
    for _ in 1:200
        p, q = incomplete_gamma(a, x)
        error = probability < 0.5 ? p - probability : (1 - probability) - q
        error > 0 ? (high = x) : (low = x)
        next = x * exp(-clamp(error / gamma_front(a, x), -2.0, 2.0))
        done = abs(next - x) <= 1e-15 * x
        done || low < next < high || (next = low > 0 ? 0.5 * (low + high) : 0.1 * high)
        x = next
        done && break
    end
    return 2x
end

"""
The test of normalised squared errors against the χ² distribution.

- `mean`: the mean of the normalised squares divided by the degrees of freedom. A correct filter has a value near 1, and a filter that trusts its
  estimate too much has a larger one.
- `lower`, `upper`: the limits between which the mean of a correct filter is with the given probability.
- `p_value`: the probability that a correct filter has a mean at least as far from the centre of the distribution.
"""
struct ConsistencyResult
    mean::Float64
    lower::Float64
    upper::Float64
    p_value::Float64
end
"""True if the errors agree with the covariance."""
is_consistent(r::ConsistencyResult) = r.lower <= r.mean <= r.upper

"""
    check_consistency(normalized_squares, degrees_of_freedom; probability = 0.95)

The test of independent normalised squares.

The squares are normalised estimation errors of different runs, or normalised innovations, also of the same run. `degrees_of_freedom` is one number
or one for each square. The errors of one run at different times depend on each other, so they need [`simulate`](@ref), which tests each time alone.
"""
function check_consistency(normalized_squares, degrees_of_freedom; probability::Real = 0.95)
    total = degrees_of_freedom isa Number ? length(normalized_squares) * degrees_of_freedom : sum(degrees_of_freedom)
    total == 0 && throw(ArgumentError("the test needs at least one degree of freedom"))
    s, side = sum(normalized_squares), 0.5 * (1 - probability)
    below, above = isfinite(s) ? incomplete_gamma(0.5 * total, 0.5 * s) : (1.0, 0.0)
    return ConsistencyResult(s / total, chi_squared_quantile(side, total) / total, chi_squared_quantile(1 - side, total) / total, 2 * min(below, above))
end

"""The normalised squared errors of many runs, with one row for each run and one column for each time."""
struct SimulationResult
    normalized_errors::Matrix{Float64}
    degrees_of_freedom::Int
end
"""The test of the estimates of all runs at one time."""
check_consistency(r::SimulationResult, time::Integer; probability::Real = 0.95) =
    check_consistency(r.normalized_errors[:, time], r.degrees_of_freedom; probability)
"""The mean normalised square at each time, divided by the degrees of freedom."""
mean_errors(r::SimulationResult) = vec(sum(r.normalized_errors; dims = 1)) ./ (size(r.normalized_errors, 1) * r.degrees_of_freedom)

"""
    simulate(run, count; seed = 0)

Runs a filter many times with random data.

`run(random)` gets a random number generator. It makes the true states and the measurements, runs the filter, and returns pairs (estimate, true
state), one for each time that should be tested.
"""
function simulate(run, count::Integer; seed::Integer = 0)
    seeds = rand(MersenneTwister(seed), UInt32, count)
    runs = [run(MersenneTwister(s)) for s in seeds]
    errors = [normalized_error_squared(estimate, truth) for r in runs for (estimate, truth) in r]
    return SimulationResult(permutedims(reshape(errors, :, count)), dimension(first(first(runs))[1]))
end
