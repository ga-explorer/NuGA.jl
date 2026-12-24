using NuGA.Signals

const SIGNAL_OPERATIONS = Dict{String,Function}(
    "polar" => c -> (p = polar_decomposition(c.x, c.reference); (p.magnitudes, p.cosines, p.sines, p.angles, p.plane_vectors, p.status)),
    "rotations" => c -> polar_rotation_matrices(c.x, c.reference),
    "similarities" => c -> polar_similarity_matrices(c.x, c.reference; antipodal = c.p),
    "raise" => c -> polar_rotation_matrices(c.x, c.reference; antipodal = :raise),
    "normals" => c -> (r = polar_reflection_normals(c.x, c.reference; antipodal = c.p); (r[1], r[2], r[3])),
    "similitudes" => c -> [Matrix(f) for f in polar_similitudes(EuclideanQuadraticSpace(c.n), c.x, c.reference) if f !== nothing],
    "scale_rotate" => c -> (scale_rotate_batch(c.x, c.v, c.reference), scale_rotate_batch(c.x, c.v[1, :], c.reference; antipodal = c.p)),
    "reflections" => c -> map_vectors_by_reflections_batch(cat(reshape(c.v, :, 1, c.n), reshape(c.x .+ 0.1, :, 1, c.n); dims = 2), c.x[:, 1], c.v),
    "convolve" => c -> vv_convolve(c.x, c.h, 0.1, c.reference; method = :direct).y,
    "convolve_fft" => c -> vv_convolve(c.x, c.h, 0.1, c.reference; method = :fft).y,
    "convolve_at" => c -> vv_convolve_at(c.x, c.h, 0.1, [1, 6, size(c.x, 1)], c.reference),
    "matrix_convolve" => c -> matrix_sequence_convolve(polar_similarity_matrices(c.x, c.reference), c.h, 0.5),
    "planes" => c -> canonical_planes(c.n),
    "components" => c -> planar_components(c.x),
    "spectra" => c -> planar_spectra(c.x, 0.1, 0.4, [0.0, 1.0, -2.5]),
    "spectra_dft" => c -> planar_spectra_dft(c.x, 0.1, 0.4),
    "inverse_dft" => c -> planar_inverse_dft(planar_spectra_dft(c.x, 0.1, 0.4)[2], 0.1, 0.4; n = c.n),
    "sandwich" => c -> sandwich_fourier_transform(c.x, 0.1, 0.4, NuGA.thin_qr(c.v[1:2, :]')[1]', [0.0, 1.0, -2.5]),
)

function signal_case(inputs)
    n = inputs["n"]
    x(name) = reshape(Float64.(inputs[name]), :, n)
    return (; n, reference = inputs["reference"], x = x("x"), h = x("h"), v = x("v"), p = Float64.(inputs["p"]))
end

@testset "Results of NuGApy: signals" begin
    replay("signals.toml", SIGNAL_OPERATIONS, signal_case; tolerance = 1e-10)
end
