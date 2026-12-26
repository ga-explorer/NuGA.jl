# The update of the linear filter as a projection of vectors.

"""
    UpdateGeometry(mean, covariance, measured, matrix, noise)

A linear measurement as vectors and a blade of a Euclidean space.

Each random number of the problem with variance 1 is an axis of `space`: first those of the state, then those of the noise. A random variable with
mean 0 is a vector, and the covariance of two variables is their inner product. The measured variables span `measurement_blade`. The best estimate
of the state is the projection on this blade, the error of the estimate is the rejection, and the weight of the blade is the root of the determinant
of the innovation covariance.

This view is for teaching and for checks. [`LinearKalmanFilter`](@ref) gives the same numbers. The rows of `state_vectors` and
`measurement_vectors` are the vectors. See also [`data_vector`](@ref) and [`error_vectors`](@ref).
"""
struct UpdateGeometry
    mean::Vector{Float64}
    space::Space
    state_vectors::Matrix{Float64}
    measurement_vectors::Matrix{Float64}
    innovation::Vector{Float64}
    measurement_blade::Subspace
end
function UpdateGeometry(mean::AbstractVector, p, measured::AbstractVector, matrix::AbstractMatrix, noise)
    n, m = length(mean), length(measured)
    p, r = covariance(p, n), covariance(noise, m)
    is_finite(p) || throw(ArgumentError("a state with unknown directions has no finite vectors"))
    space = euclidean(size(p.root, 2) + size(r.root, 2))
    vectors = [matrix * p.root r.root]
    blade = subspace(space, Matrix(vectors'))
    iszero(blade) && throw(ArgumentError("the measurements depend on each other, so their outer product is zero"))
    return UpdateGeometry(mean, space, [p.root zeros(n, size(r.root, 2))], vectors, measured - matrix * mean, blade)
end
"""
The vector y of the measurement blade whose inner products with the measurement vectors are the innovations. It has the most probable values of all
random numbers, and `|y|²` is the normalised innovation squared.
"""
function data_vector(u::UpdateGeometry)
    q = basis_matrix(u.measurement_blade)
    return q * ((u.measurement_vectors * q) \ u.innovation)
end
"""The updated estimate."""
estimate(u::UpdateGeometry) = Gaussian(u.mean + u.state_vectors * data_vector(u), Covariance(error_vectors(u)))
"""The rejections of the state vectors from the measurement blade, as rows. Their inner products are the updated covariance."""
function error_vectors(u::UpdateGeometry)
    q = basis_matrix(u.measurement_blade)
    return u.state_vectors - (u.state_vectors * q) * q'
end
"""The logarithm of the density of the measurement."""
log_likelihood(u::UpdateGeometry) =
    -0.5 * (sum(abs2, data_vector(u)) + length(u.innovation) * log(2pi)) - log(abs(weight(u.measurement_blade)))
