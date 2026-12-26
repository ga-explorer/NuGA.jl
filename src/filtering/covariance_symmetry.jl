# The symmetry of covariances: distances, a statistical test, estimation from samples, and filters with averaged noise.

"""
    symmetry_shares(covariance, groups)

The parts of `‖P‖²` that the layers of a chain of symmetries explain. Their sum is 1.

`groups` is a chain in which each group contains the one before it. The result has one number more than the chain. The first is the share that breaks
even the smallest symmetry. Number i is the share that has the symmetry i − 1 and breaks the symmetry i. The last one has all symmetries.
"""
function symmetry_shares(p, groups)
    a = covariance_matrix(covariance(p, dimension(first(groups))))
    total = sum(abs2, a)
    total > 0 || throw(ArgumentError("the covariance is zero"))
    parts = [[a]; [average(g, a) for g in groups]; [zero(a)]]
    return [sum(abs2, parts[i] - parts[i+1]) for i in 1:length(parts)-1] / total
end

"""
    circularity_coefficients(covariance)

How far an uncertain phasor vector is from a proper one: n numbers between 0 and 1, largest first.

The covariance belongs to `[real(z); imag(z)]` of z in ℂⁿ. If all numbers are zero, the errors of z and `e^{iφ} z` have the same distribution, and a
complex filter loses nothing. The number 1 means that some complex combination of z is real.
"""
function circularity_coefficients(p::Covariance)
    iseven(dimension(p)) || throw(ArgumentError("the covariance needs an even number of coordinates"))
    n = dimension(p) ÷ 2
    # With whitened z = A u, the pseudo-covariance A⁻¹ E[z zᵀ] A⁻ᵀ has these singular values.
    z = complex.(p.root[1:n, :], p.root[n+1:end, :])
    f = svd(z)
    rank = rank_of(f.S, 1e-10 * maximum(f.S; init = 0.0))
    white = f.U[:, 1:rank]' * z ./ f.S[1:rank]
    return [rank > 0 ? clamp.(svdvals(white * transpose(white)), 0.0, 1.0) : Float64[]; zeros(n - rank)]
end
circularity_coefficients(p::AbstractMatrix) = circularity_coefficients(covariance_from_matrix(p))

"""
    SymmetryTest

The likelihood-ratio test of the statement that the distribution of some samples has a symmetry, from [`symmetry_test`](@ref).

- `statistic`: twice the logarithm of the likelihood ratio, scaled so that its mean is right for few samples too.
- `degrees_of_freedom`: the number of independent conditions that the symmetry puts on a covariance.
- `p_value`: the probability of a value at least as large if the symmetry is true. A small one speaks against the symmetry.
"""
struct SymmetryTest
    statistic::Float64
    degrees_of_freedom::Int
    p_value::Float64
end

centered(x::AbstractMatrix{<:Real}, ::Nothing) = x .- sum(x; dims = 1) ./ size(x, 1), size(x, 1) - 1
centered(x::AbstractMatrix{<:Real}, mean) = x .- mean', size(x, 1)

"""
    estimate_symmetric_covariance(samples, group; mean = nothing)

The most likely covariance with a symmetry for normal samples, one in each row.

The mean of the samples is used if `mean` is not given. The symmetry reduces the error, so that fewer samples suffice.
"""
function estimate_symmetric_covariance(samples::AbstractMatrix{<:Real}, g::SymmetryGroup; mean = nothing)
    x, count = centered(samples, mean)
    count >= 1 || throw(ArgumentError("there are not enough samples"))
    return average_covariance(Covariance(x' / sqrt(count)), g)
end

"""
    symmetry_test(samples, group; mean = nothing, simulations = 0, rng = MersenneTwister(0))

Tests if the covariance of normal samples, one in each row, commutes with a group. The result is a [`SymmetryTest`](@ref).

It needs more samples than coordinates. The p-value uses the χ² distribution. With `simulations` it comes from this number of random data sets, which
is exact also for few samples, because the statistic has the same distribution for every covariance with the symmetry.
"""
function symmetry_test(samples::AbstractMatrix{<:Real}, group; mean = nothing, simulations::Integer = 0, rng::AbstractRNG = MersenneTwister(0))
    modes = modes_of(group)
    n = dimension(modes.group)
    size(samples, 2) == n || throw(ArgumentError("the samples need $n coordinates"))
    x, count = centered(samples, mean)
    count >= n || throw(ArgumentError("the test needs more samples than coordinates"))
    freedom = n * (n + 1) ÷ 2 - sum(symmetric_block_dimension, modes)
    freedom == 0 && return SymmetryTest(0.0, 0, 1.0)
    ratio(y) = (s = y' * y / count; count * (logabsdet(average(modes.group, s))[1] - logabsdet(s)[1]))
    # The mean of the logarithm of the determinant of a Wishart matrix is known. This makes the mean of the statistic exact.
    expected = sum(irrep_dimension(m) * mean_log_determinant(multiplicity(m), count * repetitions(m), Int(m.type)) for m in modes)
    unit = freedom / (count * (expected - mean_log_determinant(n, count, 1)))
    value = ratio(x) * unit
    simulations == 0 && return SymmetryTest(value, freedom, incomplete_gamma(0.5 * freedom, 0.5 * max(value, 0.0))[2])
    larger = sum(ratio(randn(rng, count, n)) * unit >= value for _ in 1:simulations)
    return SymmetryTest(value, freedom, (1 + larger) / (simulations + 1))
end
"""The number of real parameters of a self-adjoint block."""
symmetric_block_dimension(mode::Mode) = (m = multiplicity(mode); m + Int(mode.type) * m * (m - 1) ÷ 2)
"""The mean of log det of the sample covariance of `count` vectors with m entries in ℝ, ℂ or ℍ of the variance 1."""
mean_log_determinant(m, count, d) = sum(digamma(0.5 * d * (count - i)) for i in 0:m-1) - m * log(0.5 * d * count)
"""The derivative of the logarithm of the gamma function, for positive numbers."""
function digamma(x)
    result = 0.0
    while x < 10
        result -= 1 / x
        x += 1
    end
    y = 1 / x^2
    return result + log(x) - 0.5 / x - y * (1 / 12 - y * (1 / 120 - y * (1 / 252 - y * (1 / 240 - y * (1 / 132 - y * (691 / 32760 - y / 12))))))
end

"""
    AveragedFilterReport

What a filter loses if it uses averaged noise covariances to get a symmetry, from [`averaged_filter_report`](@ref).

- `averaged`: the [`SteadyState`](@ref) that the filter with the averaged noise computes.
- `optimal`: the steady state of the filter with the true noise.
- `actual`: the covariance of the prediction error that the averaged filter really has with the true noise. Its average over the group is
  `averaged.prediction`, so the total error that the filter reports is right.

[`total_variance`](@ref) and [`loss`](@ref) compare the two.
"""
struct AveragedFilterReport
    averaged::SteadyState
    optimal::SteadyState
    actual::Covariance{Float64}
end
"""The sum of the variances of the prediction error. The averaged filter reports the same number."""
total_variance(r::AveragedFilterReport) = tr(covariance_matrix(r.actual))
"""The relative increase of the sum of the variances against the optimal filter."""
loss(r::AveragedFilterReport) = total_variance(r) / tr(covariance_matrix(r.optimal.prediction)) - 1

"""
    averaged_filter_report(group, measurement_group, matrix, noise, measurement_matrix, measurement_noise)

Compares the filter with averaged noise covariances with the best one, as an [`AveragedFilterReport`](@ref).

F must commute with the group. H must turn the action of `group` on the states into the one of `measurement_group` on the measurements, with the
generators in the same order. Only the noise can break the symmetry.
"""
function averaged_filter_report(g::SymmetryGroup, k::SymmetryGroup, f::AbstractMatrix, noise, h::AbstractMatrix, measurement_noise)
    q, r = covariance(noise, dimension(g)), covariance(measurement_noise, dimension(k))
    length(generators(g)) == length(generators(k)) || throw(ArgumentError("the two groups need the same number of generators"))
    breaks(difference, a) = maximum(abs, difference) > 1e-9 * maximum(abs, a)
    any(breaks(f * x - x * f, f) || breaks(h * x - y * h, h) for (x, y) in zip(generators(g), generators(k))) &&
        throw(ArgumentError("F or H does not have the symmetry"))
    averaged = steady_state(FilterStep(f, average_covariance(q, g), h, average_covariance(r, k)))
    optimal = steady_state(FilterStep(f, q, h, r))
    averaged.is_stable && optimal.is_stable || throw(ArgumentError("the filter has no stable steady state"))
    return AveragedFilterReport(averaged, optimal, stationary_covariance(averaged.closed_loop, [q.root f * averaged.gain * r.root]))
end
"""The covariance P with `P = A P A' + S S'` for a stable matrix A, as a sum with doubled steps."""
function stationary_covariance(step, root)
    for _ in 1:60
        more = step * root
        all(row_norms(more) .<= 1e-17 .* row_norms(root)) && break
        root, step = compress([root more]), step * step
    end
    return Covariance(compress(root))
end
