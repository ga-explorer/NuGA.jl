# The discrete Fourier transform as a rotation: its eigenspaces, its logarithm, fractional powers and its lift to the spin group.

# The eigenvalues of the unitary DFT with their names, the signs of the Hartley and reversal matrices, and the angles
const DFT_EIGENVALUES = (one = (1.0 + 0im, 1, 1, 0.0), minus_one = (-1.0 + 0im, -1, 1, float(π)),
                         minus_j = (-1.0im, 1, -1, -π / 2), j = (1.0im, -1, -1, π / 2))

dft_eigenvalue(e::Symbol) = haskey(DFT_EIGENVALUES, e) ? DFT_EIGENVALUES[e] :
    throw(ArgumentError("The eigenvalues of the DFT are :one, :minus_one, :minus_j and :j."))

"""
    predicted_dft_multiplicities(N)

The multiplicities of the eigenvalues 1, −1, −i and i of the unitary N-point DFT (McClellan and Parks), a named tuple
`(one, minus_one, minus_j, j)`.
"""
predicted_dft_multiplicities(n::Integer) = (one = n ÷ 4 + 1, minus_one = (n + 2) ÷ 4, minus_j = (n + 1) ÷ 4, j = (n - 1) ÷ 4)

"""
    dft_eigenvalue_angle(eigenvalue, alternative_branch = false)

The angle of an eigenvalue `:one`, `:minus_one`, `:minus_j` or `:j`: 0, π (−π on the alternative branch), −π/2 or π/2.
"""
dft_eigenvalue_angle(e::Symbol, alternative_branch::Bool = false) =
    (angle = dft_eigenvalue(e)[4]; alternative_branch && e == :minus_one ? -angle : angle)

"""
    DftCartanStructure(N)

The N-point DFT as `exp(iK)` with the real symmetric logarithm `K = (π/4)(I + R − 2H)` (Theorem 11), where H is the Hartley matrix and R the
[`reversal_matrix`](@ref). The projectors on the eigenspaces are `¼(I ± H)(I ± R)`, so no eigenvector is computed. The fields are `dft`,
`hartley`, `reversal`, `logarithm` and `alternative_logarithm`.
"""
struct DftCartanStructure
    size::Int
    dft::Matrix{ComplexF64}
    hartley::Matrix{Float64}
    reversal::Matrix{Float64}
    logarithm::Matrix{Float64}
    alternative_logarithm::Matrix{Float64}
    function DftCartanStructure(n::Integer)
        n >= 2 || throw(ArgumentError("The DFT needs N ≥ 2."))
        f, r = dft_matrix(n), reversal_matrix(n)
        h = real(f) - imag(f)
        return new(n, f, h, r, π / 4 * (I + r - 2h), π / 4 * (2h * r - I - r))
    end
end
Base.show(io::IO, c::DftCartanStructure) = print(io, "DftCartanStructure(", c.size, ")")

"""The orthogonal projector on the eigenspace of an eigenvalue (`:one`, `:minus_one`, `:minus_j`, `:j`), a real symmetric matrix."""
function eigenvalue_projector(c::DftCartanStructure, e::Symbol)
    _, h, r, _ = dft_eigenvalue(e)
    return 0.25 * (I + h * c.hartley) * (I + r * c.reversal)
end

"""The multiplicity of an eigenvalue."""
multiplicity(c::DftCartanStructure, e::Symbol) = round(Int, tr(eigenvalue_projector(c, e)))

"""The multiplicities of all eigenvalues, a named tuple `(one, minus_one, minus_j, j)`."""
multiplicities(c::DftCartanStructure) = map(e -> multiplicity(c, e), (one = :one, minus_one = :minus_one, minus_j = :minus_j, j = :j))

"""Real orthonormal eigenvectors of an eigenvalue, as columns."""
function real_eigenbasis(c::DftCartanStructure, e::Symbol)
    f = eigen(Symmetric(eigenvalue_projector(c, e)))
    return f.vectors[:, f.values .> 0.5]
end

"""The bivector of an eigenspace: the skew matrix `[0 −P; P 0]` with the projector P."""
eigenblade(c::DftCartanStructure, e::Symbol) = realify(im * eigenvalue_projector(c, e))

"""
    dft_generator(cartan)

The skew matrix `[0 −K; K 0]` whose exponential is the real form of the DFT.
"""
dft_generator(c::DftCartanStructure) = realify(im * c.logarithm)

"""
    fractional_power(cartan, t, alternative_branch = false)

The fractional Fourier transform: a group in t with the identity at t = 0 and the DFT at t = 1.
"""
fractional_power(c::DftCartanStructure, t::Real, alternative_branch::Bool = false) =
    sum(cis(t * dft_eigenvalue_angle(e, alternative_branch)) * eigenvalue_projector(c, e) for e in keys(DFT_EIGENVALUES))

"""The real form of [`fractional_power`](@ref)."""
real_fractional_path(c::DftCartanStructure, t::Real, alternative_branch::Bool = false) = realify(fractional_power(c, t, alternative_branch))

"""The dimension of the space of real operators that commute with the DFT, `(2m₁)² + (2m₋₁)² + 2(m_j + m₋ⱼ)²` (Corollary 11.1)."""
predicted_commutant_dimension(c::DftCartanStructure) = (m = multiplicities(c); 4m.one^2 + 4m.minus_one^2 + 2 * (m.j + m.minus_j)^2)

"""
    spin_lift_period(cartan)
    predicted_spin_lift_period(N)

The order of the DFT in the spin group: 8 for N ≡ 0 or 3 (mod 4), and 4 otherwise (Corollary 11.2).
"""
spin_lift_period(c::DftCartanStructure) = (m = multiplicities(c); iseven(m.j + m.minus_j) ? 4 : 8)
@doc (@doc spin_lift_period)
predicted_spin_lift_period(n::Integer) = mod(n, 4) in (0, 3) ? 8 : 4

"""The product of `cos(θ/2)` over all eigenvalues. It is zero, because −1 is always an eigenvalue."""
spin_lift_scalar_part(c::DftCartanStructure) = prod(cos(dft_eigenvalue_angle(e) / 2)^multiplicity(c, e) for e in keys(DFT_EIGENVALUES))

"""
    RealifiedDftRotor(N)

The real form of the unitary DFT: a rotation of ℝ²ᴺ with the angles 0, ±π/2 and π whose fourth power is the identity (Theorem 7).
`complex_matrix` and `matrix` are the two forms, and `cartan` is the [`DftCartanStructure`](@ref).
"""
struct RealifiedDftRotor
    size::Int
    complex_matrix::Matrix{ComplexF64}
    matrix::Matrix{Float64}
    cartan::DftCartanStructure
    RealifiedDftRotor(n::Integer) = (c = DftCartanStructure(n); new(n, c.dft, realify(c.dft), c))
end
Base.show(io::IO, r::RealifiedDftRotor) = print(io, "RealifiedDftRotor(", r.size, ")")

"""The multiplicities of the eigenvalues, computed from the ranks of `F − λI`."""
eigenvalue_multiplicities(r::RealifiedDftRotor) = map(DFT_EIGENVALUES) do (λ, _, _, _)
    s = svdvals(r.complex_matrix - λ * I)
    count(<=(1e-9 * max(1.0, s[1])), s)
end
dft_generator(r::RealifiedDftRotor) = dft_generator(r.cartan)
real_fractional_path(r::RealifiedDftRotor, t::Real, alternative_branch::Bool = false) = real_fractional_path(r.cartan, t, alternative_branch)
spin_lift_period(r::RealifiedDftRotor) = spin_lift_period(r.cartan)

"""
    jordan_wigner_gammas(m)

2m anticommuting matrices of size 2ᵐ with the square I: the generators of the Clifford algebra of ℝ²ᵐ.
"""
function jordan_wigner_gammas(m::Integer)
    x, y, z, one2 = ComplexF64[0 1; 1 0], ComplexF64[0 -im; im 0], ComplexF64[1 0; 0 -1], Matrix{ComplexF64}(I, 2, 2)
    return [foldl(kron, [q < k ? z : q == k ? p : one2 for q in 1:m]; init = ones(ComplexF64, 1, 1)) for k in 1:m for p in (x, y)]
end

"""
    SpinLift(B)

The spinor matrix `exp(¼ Σ B_ab γ_a γ_b)` of the rotation `exp(B)` for a skew matrix B of even size 2m. The spinor has the size 2ᵐ, so m must
be small. The fields are `generator`, `gammas`, `spinor` and `rotation`.
"""
struct SpinLift
    generator::Matrix{Float64}
    gammas::Vector{Matrix{ComplexF64}}
    spinor::Matrix{ComplexF64}
    rotation::Matrix{Float64}
    function SpinLift(b::AbstractMatrix{<:Real})
        n = size(b, 1)
        size(b, 2) == n && iseven(n) || throw(DimensionMismatch("The generator must be a square matrix of even size."))
        γ = jordan_wigner_gammas(n ÷ 2)
        exponent = sum(b[i, j] / 4 * γ[i] * γ[j] for i in 1:n, j in 1:n if i != j)
        return new(Matrix{Float64}(b), γ, exp(exponent), exp(Matrix{Float64}(b)))
    end
end

"""The matrix `Σ vₐ γₐ` of a vector."""
embed(s::SpinLift, v::AbstractVector) = sum(v .* s.gammas)

"""The largest distance of `S γ_b S⁻¹` from the matrix of the rotated vector. It is zero up to rounding."""
vector_action_error(s::SpinLift) = maximum(norm(s.spinor * g / s.spinor - embed(s, s.rotation[:, b])) for (b, g) in enumerate(s.gammas))

"""The scalar part of the spinor."""
spinor_scalar_part(s::SpinLift) = tr(s.spinor) / size(s.spinor, 1)

"""
    spinor_period(lift; max_period = 16, tolerance = 1e-9)

The smallest p with `Sᵖ = I`, or 0 if there is none up to `max_period`.
"""
function spinor_period(s::SpinLift; max_period::Integer = 16, tolerance::Real = 1e-9)
    power = s.spinor
    for p in 1:max_period
        norm(power - I) < tolerance && return p
        power = power * s.spinor
    end
    return 0
end

"""
    closed_product(cartan, gammas)

The spinor of the DFT as a product over its invariant planes (Theorem 11d). It is equal to that of [`SpinLift`](@ref) up to the sign.
"""
function closed_product(c::DftCartanStructure, gammas::AbstractVector{<:AbstractMatrix})
    product = Matrix{ComplexF64}(I, size(gammas[1])...)
    for e in (:minus_one, :minus_j, :j), v in eachcol(real_eigenbasis(c, e))
        blade = sum(v .* gammas[1:c.size]) * sum(v .* gammas[c.size+1:2c.size])
        product *= e == :minus_one ? -blade : e == :j ? (I - blade) / sqrt(2) : (I + blade) / sqrt(2)
    end
    return product
end
