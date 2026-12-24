# NuGA.Signals: polar form of vector-valued signals

Written by `docs/make_reference.jl` from the docstrings.

- [`src/signals/convolution.jl`](#srcsignalsconvolutionjl)
- [`src/signals/polar.jl`](#srcsignalspolarjl)
- [`src/signals/spectra.jl`](#srcsignalsspectrajl)

## src/signals/convolution.jl

Convolution of vector-valued signals.

### matrix_sequence_convolve

    matrix_sequence_convolve(S, h, dt = 1, method = :auto)

The causal convolution `y_k = Δt Σ_j S_j h_{k−j}` of a sequence of matrices with a sequence of vectors. S is a `T × n × n` array, for example of
`polar_similarity_matrices`, and h an `L × n` matrix sampled from t = 0. The output has T rows.

`:fft` evaluates the n² scalar convolutions with fast Fourier transforms, `:direct` sums the terms, and `:auto` chooses `:fft` for long
sequences.

### VVConvolution

The result of `vv_convolve`: the output `y` (T × n), the numbers of samples of x that are zero (`zero_count`) or antipodal
(`antipodal_count`), and the `method` that was used.

### vv_convolve

    vv_convolve(x, h, dt = 1, reference = 1; method = :auto, antipodal = :skip, …)

The VV convolution of Dalal (his equation 4.29f) `y_k = Δt Σ_j |x_j| R_{x_j}(h_{k−j})` on the uniform grid of x. x is a `T × n` signal, and the impulse
response h an `L × n` matrix sampled from t = 0. `:direct` costs O(T L n) and `:fft` O(n² (T + L) log(T + L)). Returns a `VVConvolution`.

### vv_convolve_at

    vv_convolve_at(x, h, dt, indices, reference = 1; antipodal = :skip, …)

The rows of `vv_convolve` at the given indices only, by direct sums.

## src/signals/polar.jl

Checks of the arguments, and the polar decomposition of the samples of a signal.

### POLAR_REGULAR

Status of a sample with a unique plane of rotation, `0 < θ < π`.

### POLAR_ZERO

Status of a sample without a direction, `|x| ≤ zero_tolerance`.

### POLAR_ALIGNED

Status of a sample along the reference axis, whose rotation is the identity.

### POLAR_ANTIPODAL

Status of a sample opposite to the reference axis, without a unique plane of rotation.

### PolarDecomposition

    PolarDecomposition

The polar data of a batch of vectors; see `polar_decomposition` and the notes of `NuGA.Signals`.

| Field | Size | Meaning |
|:------|:-----|:--------|
| `reference` | | index of the reference axis |
| `magnitudes` | T | `|x|` |
| `cosines`, `sines` | T | `c = cos θ` and `s = sin θ ≥ 0` |
| `angles` | T | θ in [0, π] |
| `plane_vectors` | T × n | the unit vectors b, zero where they are not defined |
| `status` | T | `POLAR_REGULAR`, `POLAR_ZERO`, `POLAR_ALIGNED` or `POLAR_ANTIPODAL` |

### polar_decomposition

    polar_decomposition(x, reference = 1; antipodal_tolerance = 1e-12, zero_tolerance = 0)

Magnitude, angle from the reference axis and plane vector of each row of x, as a `PolarDecomposition`. The sine comes from the
other coordinates, so nothing cancels, and each row is divided by its largest coordinate first, so tiny or huge vectors do not underflow
or overflow. A sample counts as aligned or antipodal if `s ≤ antipodal_tolerance`.

### polar_rotation_matrices

    polar_rotation_matrices(x, reference = 1; antipodal = :skip, …)

The `T × n × n` array of the matrices of the polar rotations, zero for samples that do not contribute. x is a signal or its
`PolarDecomposition`. The other keywords are those of `polar_decomposition`.

### polar_similarity_matrices

    polar_similarity_matrices(x, reference = 1; antipodal = :skip, …)

The matrices `|x_k| M_k` of the polar similitudes; see `polar_rotation_matrices`.

### polar_reflection_normals

    polar_reflection_normals(x, reference = 1; antipodal = :skip, …) -> (normals, scaling, active)

The reflection normals of the polar similitudes in a `T × 2 × n` array: `normals[k, 1, :]` is m and `normals[k, 2, :]` is e, which acts first.
`scaling` holds `|x_k|`, and `active` marks the samples that contribute.

### polar_similitudes

    polar_similitudes(space, x, reference = 1; antipodal = :skip, …)

The polar similitudes as a list of `Similitude` objects of a Euclidean space, `nothing` where they are not defined.

### scale_rotate_batch

    scale_rotate_batch(x, v, reference = 1; antipodal = :skip, …)

The scale-rotations `|x_k| R_{x_k}(v_k)` in O(T n). v is a signal like x, or one vector for all samples. Samples that do not contribute give
zero rows.

### map_vectors_by_reflections_batch

    map_vectors_by_reflections_batch(normals, scaling, v)

One similitude for each sample, given by its reflection normals: `scaling_k · H_{k,1} ⋯ H_{k,K} v_k`. `normals` is a `T × K × n` array, and the last
normal of each sample acts first, as in `similitude(space, columns)`. The normals need not be unit vectors. `scaling` is a number or a vector.

## src/signals/spectra.jl

Planes and Fourier transforms of vector-valued signals.

### canonical_planes

    canonical_planes(n)

The totally orthogonal coordinate planes `(e₁, e₂), (e₃, e₄), …` of ℝⁿ as a `⌈n/2⌉ × 2 × n` array. For odd n the last entry is the line `(e_n, 0)`.

### invariant_planes

    invariant_planes(b::Bivector) -> (planes, rates)

The invariant planes and the rates of a Euclidean bivector. A signal `x(t) = exp(t L) x₀` with the isometry generator L of the bivector rotates in the
plane `(u, w)` number p at the rate `rates[p]` from w towards u, so its planar spectrum in this plane has one line, at `ω = −rates[p]`.

### planar_components

    planar_components(x, planes = nothing)

The complex components `z_p(t_k) = x_k·u_p + i x_k·w_p` as a `P × T` matrix. The default planes are the `canonical_planes`.

### planar_spectra

    planar_spectra(x, dt, t0, ω, planes = nothing)

The spectra `X_p(ω) = Σ_k z_p(t_k) exp(−iω t_k) Δt` at any frequencies, as a `P × W` matrix. With the canonical planes this is equation 5.19 of Dalal. See
`planar_spectra_dft` for the frequencies of the discrete Fourier transform.

### planar_spectra_dft

    planar_spectra_dft(x, dt, t0 = 0, planes = nothing) -> (ω, spectra)

The spectra of `planar_spectra` at the frequencies `2π q / (T Δt)` of the discrete Fourier transform, by a fast transform. The frequencies
have the usual order: 0, the positive ones, the negative ones.

### planar_inverse_dft

    planar_inverse_dft(spectra, dt, t0 = 0; planes = nothing, n = nothing)

The inverse of `planar_spectra_dft`: `x_k = Σ_p (u_p Re z_p(t_k) + w_p Im z_p(t_k))`. It is exact if the planes are orthonormal and span ℝⁿ. n is needed
if no planes are given. The imaginary part of a line is discarded.

### sandwich_fourier_transform

    sandwich_fourier_transform(x, dt, t0, plane, ω)

The sandwich Fourier transform of Dalal (his equation 5.1) `Σ_k exp(j ω t_k/2) x_k exp(−j ω t_k/2) Δt` in the plane `j = u ∧ w`, as a `W × n` matrix of vectors.
`plane` is the 2 × n matrix with the rows u and w. The sandwich rotates the part in the plane by `−ω t` and leaves the rest fixed.
