"""
    NuGA.Signals

Batched scale-rotations, vector-valued (VV) convolution and VV Fourier transforms over a Euclidean space (the module `nuga.signals` of
NuGApy). It serves the rotor-based signal theory of Dalal and Sandoval ("Vector Signals and Invariant Systems: Re-Tooling Linear Systems
Theory", *Signals* 6(2):28, 2025) and related transforms, but every function is plain linear algebra on arrays.

- A signal is a real `T × n` matrix: **T samples as rows**, each a vector of ℝⁿ. Sequences of matrices are `T × n × n` arrays. These are the
  shapes of NuGApy, so data can be exchanged. Only Euclidean spaces are supported.
- `reference` is the index r of the reference axis `e = e_r`; the default is 1, as in the paper of Dalal.
- **Polar similitude.** For `x ≠ 0` with the unit direction x̂, let `c = x̂·e`, `w = x̂ − c e`, `s = |w|`, `θ = atan(s, c) ∈ [0, π]` and `b = w/s`.
  The polar rotation is the smallest rotation that takes e to x̂. Its matrix is
  `M = I + (c − 1)(e eᵀ + b bᵀ) + s (b eᵀ − e bᵀ)`, and the polar similitude is `v -> |x| M v`. As a similitude of NuGA it is
  `similitude(space, [m e], |x|)` with `m = cos(θ/2) e + sin(θ/2) b`.
- **Degenerate samples** get a status code. A zero vector has no direction, `x̂ = e` gives the identity, and `x̂ = −e` has no unique plane of
  rotation. The keyword `antipodal` chooses what is done with the last kind: `:skip` (it contributes nothing and is counted), `:raise`, or a
  vector p that is not parallel to e, for the rotation by π in the plane `e ∧ p`.
- **Planes.** A plane is an orthonormal pair (u, w), read with the complex structure `z = x·u + i x·w`. Planes are a `P × 2 × n` array. A zero w
  marks a line, whose component is real.
- **Fourier transforms** are `X(ω) = Σ_k z(t_k) exp(−iω t_k) Δt` with `t_k = t0 + kΔt`. The spacing Δt multiplies every convolution and transform,
  so the results approximate the continuous integrals.
"""
module Signals

using LinearAlgebra
using ..NuGA
using ..NuGA: GeometryError, IdentityMetricSpace, eye, fft, ifft, fft_frequencies
import ..NuGA: dimensions
import ..NuGA.Algebra: invariant_planes
import ..NuGA.Outermorphisms: polar_decomposition

include("polar.jl")
include("convolution.jl")
include("spectra.jl")
include("exports.jl")

end # module Signals
