function _has_bool_numeric_entry(A::AbstractArray)
    ET = eltype(A)
    (ET === Bool || ET <: Complex{Bool}) && return true
    if ET <: Complex
        isconcretetype(real(ET)) && return false
        return any(x -> real(x) isa Bool || imag(x) isa Bool, A)
    end
    isconcretetype(ET) && return false
    return any(
        x -> x isa Bool || (x isa Complex && (real(x) isa Bool || imag(x) isa Bool)), A)
end

function _has_bool_real_entry(A::AbstractArray)
    ET = eltype(A)
    ET === Bool && return true
    isconcretetype(ET) && return false
    return any(x -> x isa Bool, A)
end

function _check_tucker_dims_2d(basis::CoadjointFourierBasis2D,
        Phi::AbstractMatrix, Xi::AbstractMatrix, C::AbstractArray{<:Any, 3},
        Λ::AbstractVector, context::AbstractString, prefix::AbstractString)
    Nx, Ny = basis.Nx, basis.Ny
    size(Phi, 1) == Nx || throw(DimensionMismatch(
        "$context: $(prefix)Phi has $(size(Phi, 1)) rows, expected Nx = $Nx"))
    size(Xi, 1) == Ny || throw(DimensionMismatch(
        "$context: $(prefix)Xi has $(size(Xi, 1)) rows, expected Ny = $Ny"))
    mx = size(Phi, 2)
    my = size(Xi, 2)
    (size(C, 1) == mx && size(C, 2) == my) || throw(DimensionMismatch(
        "$context: $(prefix)C has core size ($(size(C, 1)), $(size(C, 2))), " *
        "expected ($mx, $my)"))
    R = size(C, 3)
    length(Λ) == R || throw(DimensionMismatch(
        "$context: $(prefix)Λ has length $(length(Λ)), expected $R"))
    1 <= mx <= Nx || throw(ArgumentError(
        "$context: mx = $mx must lie in 1:$Nx"))
    1 <= my <= Ny || throw(ArgumentError(
        "$context: my = $my must lie in 1:$Ny"))
    1 <= R <= mx * my || throw(ArgumentError(
        "$context: rank R = $R must lie in 1:$(mx * my)"))
    return nothing
end

function _validate_tucker_factors_2d(basis::CoadjointFourierBasis2D{T},
        Phi::AbstractMatrix{<:Number}, Xi::AbstractMatrix{<:Number},
        C::AbstractArray{<:Number, 3}, Λ::AbstractVector{<:Real},
        q::Real) where {T <: Union{Float32, Float64}}
    Base.require_one_based_indexing(Phi, Xi, C, Λ)
    _check_tucker_dims_2d(basis, Phi, Xi, C, Λ, "CoadjointTuckerDistribution2D", "")
    q_T = _validate_charge_2d(T, q, "CoadjointTuckerDistribution2D")
    !_has_bool_numeric_entry(Phi) || throw(ArgumentError(
        "CoadjointTuckerDistribution2D: Phi entries must be numeric, not Bool"))
    !_has_bool_numeric_entry(Xi) || throw(ArgumentError(
        "CoadjointTuckerDistribution2D: Xi entries must be numeric, not Bool"))
    !_has_bool_numeric_entry(C) || throw(ArgumentError(
        "CoadjointTuckerDistribution2D: C entries must be numeric, not Bool"))
    !_has_bool_real_entry(Λ) || throw(ArgumentError(
        "CoadjointTuckerDistribution2D: Λ entries must be real numbers, not Bool"))
    Phi_T = Matrix{Complex{T}}(Phi)
    Xi_T = Matrix{Complex{T}}(Xi)
    C_T = Array{Complex{T}, 3}(C)
    Λ_T = Vector{T}(Λ)
    all(isfinite, Phi_T) || throw(ArgumentError(
        "CoadjointTuckerDistribution2D: Phi contains non-finite entries in Complex{$T}"))
    all(isfinite, Xi_T) || throw(ArgumentError(
        "CoadjointTuckerDistribution2D: Xi contains non-finite entries in Complex{$T}"))
    all(isfinite, C_T) || throw(ArgumentError(
        "CoadjointTuckerDistribution2D: C contains non-finite entries in Complex{$T}"))
    all(isfinite, Λ_T) || throw(ArgumentError(
        "CoadjointTuckerDistribution2D: Λ contains non-finite entries in $T"))
    all(>=(zero(T)), Λ_T) || throw(ArgumentError(
        "CoadjointTuckerDistribution2D: Λ entries must be non-negative in $T"))
    return q_T, Phi_T, Xi_T, C_T, Λ_T
end

@doc raw"""
    CoadjointTuckerDistribution2D{T <: Union{Float32, Float64}}

Coordinate-tensor Tucker / MCTDH dynamical low-rank coadjoint-orbit state over a
[`CoadjointFourierBasis2D`](@ref) in floating-point precision `T ∈ {Float32, Float64}`:

```math
U_{i, j, a} = \sum_{p=1}^{m_x} \sum_{q=1}^{m_y} C_{p, q, a} \, \Phi_{i, p} \, \Xi_{j, q} ,
\qquad \rho = U_{\mathrm{mat}} \Lambda U_{\mathrm{mat}}^\dagger ,
```

where `Phi` (`Nx × mx`) and `Xi` (`Ny × my`) hold orthonormal 1D single-particle functions
(``\Phi^\dagger \Phi = I_{m_x}``, ``\Xi^\dagger \Xi = I_{m_y}``), `C` (`mx × my × R`) holds
the core tensor with orthonormal matricised columns (``C_{(3)}^\dagger C_{(3)} = I_R``), `Λ`
holds non-negative orbital weights, and `q` is the nonzero particle charge (default `-one(T)`).

The type does not subtype `DistributionFunction`, because it provides no pointwise evaluation of
the distribution function.

Fields:

  - `basis::CoadjointFourierBasis2D{T}` (`const`): 2D periodic Fourier spectral basis;
  - `q::T` (`const`): particle charge (finite and nonzero);
  - `Phi::Matrix{Complex{T}}`: `Nx × mx` x-axis single-particle functions;
  - `Xi::Matrix{Complex{T}}`: `Ny × my` y-axis single-particle functions;
  - `C::Array{Complex{T}, 3}`: `mx × my × R` core tensor;
  - `Λ::Vector{T}`: length-`R` vector of non-negative orbital weights.

    CoadjointTuckerDistribution2D(basis, Phi, Xi, C, Λ; q = -one(T))

Direct constructor copying `Phi`, `Xi`, `C`, and `Λ` into fresh typed arrays. Throws
`DimensionMismatch` on shape mismatches and `ArgumentError` on non-1-based arrays, invalid ranks
(`mx ∉ 1:Nx`, `my ∉ 1:Ny`, `R ∉ 1:(mx * my)`), zero, `Bool`, or non-finite `q`, `Bool` or
non-finite factor entries, or `Bool`, negative, or non-finite `Λ`.

    CoadjointTuckerDistribution2D(d::CoadjointOrbitDistribution2D{T}, mx::Integer, my::Integer)

Project an exact 2D2V [`CoadjointOrbitDistribution2D`](@ref) onto a Tucker state of SPF ranks
`(mx, my)` via weighted HOSVD (mode-1 and mode-2 SVDs of
``\sqrt{\Lambda_a / \max(\Lambda)} U_{:,:,a}``) followed by polar SVD re-orthonormalisation of
the core tensor `C = reshape(Fc.U * Fc.Vt, mx, my, R)`. Throws `ArgumentError` unless
`1 ≤ mx ≤ Nx`, `1 ≤ my ≤ Ny`, and `R ≤ mx * my`.

The constructors evaluate in plain `T` arithmetic without rescaling intermediate quantities
(SVDs, matrix products, FFTs), so values near `floatmin(T)` or `floatmax(T)` can underflow or
overflow (K193).
"""
mutable struct CoadjointTuckerDistribution2D{T <: Union{Float32, Float64}}
    const basis::CoadjointFourierBasis2D{T}
    const q::T
    Phi::Matrix{Complex{T}}
    Xi::Matrix{Complex{T}}
    C::Array{Complex{T}, 3}
    Λ::Vector{T}

    function CoadjointTuckerDistribution2D(basis::CoadjointFourierBasis2D{T},
            Phi::AbstractMatrix{<:Number}, Xi::AbstractMatrix{<:Number},
            C::AbstractArray{<:Number, 3}, Λ::AbstractVector{<:Real};
            q::Real = -one(T)) where {T <: Union{Float32, Float64}}
        q_T, Phi_T, Xi_T, C_T, Λ_T = _validate_tucker_factors_2d(
            basis, Phi, Xi, C, Λ, q)
        return new{T}(basis, q_T, Phi_T, Xi_T, C_T, Λ_T)
    end
end

function CoadjointTuckerDistribution2D(d::CoadjointOrbitDistribution2D{T},
        mx::Integer, my::Integer) where {T <: Union{Float32, Float64}}
    _check_distribution_2d_shape(d, "CoadjointTuckerDistribution2D")
    Nx, Ny, R = size(d.U)
    !(mx isa Bool) && 1 <= mx <= Nx || throw(ArgumentError(
        "CoadjointTuckerDistribution2D: mx = $mx must be an integer in 1:$Nx"))
    !(my isa Bool) && 1 <= my <= Ny || throw(ArgumentError(
        "CoadjointTuckerDistribution2D: my = $my must be an integer in 1:$Ny"))
    mx_int = Int(mx)
    my_int = Int(my)
    R <= mx_int * my_int || throw(ArgumentError(
        "CoadjointTuckerDistribution2D: rank R = $R exceeds mx * my = $(mx_int * my_int)"))
    all(isfinite, d.U) || throw(ArgumentError(
        "CoadjointTuckerDistribution2D: d.U contains non-finite entries"))
    all(isfinite, d.Λ) || throw(ArgumentError(
        "CoadjointTuckerDistribution2D: d.Λ contains non-finite entries"))
    all(>=(zero(T)), d.Λ) || throw(ArgumentError(
        "CoadjointTuckerDistribution2D: d.Λ entries must be non-negative"))

    W = Array{Complex{T}, 3}(undef, Nx, Ny, R)
    max_Λ = maximum(d.Λ; init = zero(T))
    if iszero(max_Λ)
        copyto!(W, d.U)
    else
        @inbounds for a in 1:R
            sw = sqrt(d.Λ[a] / max_Λ)
            for j in 1:Ny, i in 1:Nx

                W[i, j, a] = sw * d.U[i, j, a]
            end
        end
    end

    F1 = svd(reshape(W, Nx, Ny * R); full = (Ny * R < mx_int))
    Phi = Matrix{Complex{T}}(F1.U[:, 1:mx_int])
    W2 = permutedims(W, (2, 1, 3))
    F2 = svd(reshape(W2, Ny, Nx * R); full = (Nx * R < my_int))
    Xi = Matrix{Complex{T}}(F2.U[:, 1:my_int])

    C_raw = Array{Complex{T}, 3}(undef, mx_int, my_int, R)
    PhiH = adjoint(Phi)
    Xi_conj = conj(Xi)
    for a in 1:R
        @views mul!(C_raw[:, :, a], PhiH * d.U[:, :, a], Xi_conj)
    end
    C_mat = reshape(C_raw, mx_int * my_int, R)
    Fc = svd!(C_mat)
    C_orth = reshape(Matrix{Complex{T}}(Fc.U * Fc.Vt), mx_int, my_int, R)
    return CoadjointTuckerDistribution2D(d.basis, Phi, Xi, C_orth, d.Λ; q = d.q)
end

Base.eltype(::CoadjointTuckerDistribution2D{T}) where {T} = T
Base.size(d::CoadjointTuckerDistribution2D) = (d.basis.Nx, d.basis.Ny, size(d.C, 3))

function Base.size(d::CoadjointTuckerDistribution2D, dim::Integer)
    dim < 1 && throw(BoundsError(size(d), dim))
    return dim == 1 ? d.basis.Nx :
           dim == 2 ? d.basis.Ny :
           dim == 3 ? size(d.C, 3) : 1
end

function _check_tucker_shape_2d(
        d::CoadjointTuckerDistribution2D, context::AbstractString)
    return _check_tucker_dims_2d(d.basis, d.Phi, d.Xi, d.C, d.Λ, context, "d.")
end

@doc raw"""
    reconstruct_orbitals(d::CoadjointTuckerDistribution2D{T}) -> Array{Complex{T}, 3}

Reconstruct the full `Nx × Ny × R` orbital tensor
``U_{i, j, a} = \sum_{p=1}^{m_x} \sum_{q=1}^{m_y} C_{p, q, a} \Phi_{i, p} \Xi_{j, q}`` from the
coordinate-tensor Tucker state `d`.

Throws `DimensionMismatch` or `ArgumentError` if `d.Phi`, `d.Xi`, `d.C`, or `d.Λ` has been
rebound to incompatible dimensions.
"""
function reconstruct_orbitals(
        d::CoadjointTuckerDistribution2D{T}) where {T <: Union{Float32, Float64}}
    _check_tucker_shape_2d(d, "reconstruct_orbitals")
    Nx, Ny = d.basis.Nx, d.basis.Ny
    mx, my, R = size(d.C)
    T1 = reshape(d.Phi * reshape(d.C, mx, my * R), Nx, my, R)
    U = Array{Complex{T}, 3}(undef, Nx, Ny, R)
    XiT = transpose(d.Xi)
    for a in 1:R
        @views mul!(U[:, :, a], T1[:, :, a], XiT)
    end
    return U
end

# Evaluate 2D spatial density n(x, y) directly from (Phi, Xi, C, Λ) without reconstructing U.
function _tucker_density_2d(basis::CoadjointFourierBasis2D{T},
        Phi::Matrix{Complex{T}}, Xi::Matrix{Complex{T}},
        C::Array{Complex{T}, 3}, Λ::Vector{T}) where {T <: Union{Float32, Float64}}
    Nx, mx = size(Phi)
    Ny, my = size(Xi)
    R = size(C, 3)
    mxy = mx * my
    C_mat = reshape(C, mxy, R)
    W_mat = Matrix{Complex{T}}(undef, mxy, R)
    @inbounds for a in 1:R
        la = Λ[a]
        for k in 1:mxy
            W_mat[k, a] = la * C_mat[k, a]
        end
    end
    rho_C = reshape(W_mat * adjoint(C_mat), mx, my, mx, my)
    P_xy = reshape(permutedims(rho_C, (1, 3, 2, 4)), mx * mx, my * my)

    Mx = Matrix{Complex{T}}(undef, Nx, mx * mx)
    @inbounds for pp in 1:mx, p in 1:mx

        col = p + (pp - 1) * mx
        for i in 1:Nx
            Mx[i, col] = Phi[i, p] * conj(Phi[i, pp])
        end
    end
    My = Matrix{Complex{T}}(undef, Ny, my * my)
    @inbounds for qq in 1:my, q in 1:my

        col = q + (qq - 1) * my
        for j in 1:Ny
            My[j, col] = Xi[j, q] * conj(Xi[j, qq])
        end
    end

    n_c = if Nx * my * my <= Ny * mx * mx
        (Mx * P_xy) * transpose(My)
    else
        Mx * (P_xy * transpose(My))
    end
    inv_hxhy = inv(basis.hx * basis.hy)
    n = Matrix{T}(undef, Nx, Ny)
    @inbounds for j in 1:Ny, i in 1:Nx

        n[i, j] = real(n_c[i, j]) * inv_hxhy
    end
    return n
end

function _tucker_poisson_2d(basis::CoadjointFourierBasis2D{T}, q::T,
        n::Matrix{T}) where {T <: Union{Float32, Float64}}
    Nx, Ny = basis.Nx, basis.Ny
    n_c = Matrix{Complex{T}}(undef, Nx, Ny)
    @inbounds for j in 1:Ny, i in 1:Nx

        n_c[i, j] = Complex{T}(n[i, j])
    end
    n_hat = fft(n_c)
    ϕ_hat = Matrix{Complex{T}}(undef, Nx, Ny)
    @inbounds for j in 1:Ny, i in 1:Nx

        ϕ_hat[i, j] = (q * basis.G_hat[i, j]) * n_hat[i, j]
    end
    ϕ = real.(ifft(ϕ_hat))
    return ϕ, ϕ_hat
end

function _tucker_potential_2d(basis::CoadjointFourierBasis2D{T}, q::T,
        Phi::Matrix{Complex{T}}, Xi::Matrix{Complex{T}},
        C::Array{Complex{T}, 3}, Λ::Vector{T}) where {T <: Union{Float32, Float64}}
    n = _tucker_density_2d(basis, Phi, Xi, C, Λ)
    all(isfinite, n) || throw(ErrorException(
        "coadjoint_step!: 2D Tucker density overflowed in $T"))
    ϕ, _ = _tucker_poisson_2d(basis, q, n)
    Nx, Ny = basis.Nx, basis.Ny
    V = Matrix{T}(undef, Nx, Ny)
    @inbounds for j in 1:Ny, i in 1:Nx

        V[i, j] = q * ϕ[i, j]
    end
    all(isfinite, V) || throw(ErrorException(
        "coadjoint_step!: 2D Tucker potential overflowed in $T"))
    return V
end

@doc raw"""
    coadjoint_invariants(d::CoadjointTuckerDistribution2D{T})

Compute the exact 2D2V operator invariants of the Tucker / MCTDH state `d` directly from
`(Phi, Xi, C, Λ)` in precision `T` without reconstructing the full `Nx × Ny × R` orbital tensor.

Returns a `NamedTuple` with fields `mass`, `energy_kinetic`, `energy_potential`, `energy`,
`momentum_x`, `momentum_y`, `purity_casimir`, `cubic_casimir`, `gauss_error`, `orth_Phi`,
`orth_Xi`, `orth_C`, and `max_orthonormality_error`, each of type `T`:

  - exact 2D periodic Poisson solve ``-\Delta \phi = q (n - \bar{n})`` matching
    [`CoadjointOrbitDistribution2D`](@ref), with
    `energy_potential = T(0.5) * q * hx * hy * dot(n, ϕ)` and exact
    `energy == energy_kinetic + energy_potential`;
  - kinetic energy and momenta computed from 1D FFTs of `Phi` and `Xi` contracted with the
    reduced density matrices;
  - `purity_casimir = Tr((G_ov Λ)^2) / (8π^2 ħ^2)` and
    `cubic_casimir = Tr((G_ov Λ)^3) / (48π^4 ħ^4)`;
  - factor orthonormality errors `orth_Phi`, `orth_Xi`, `orth_C` and full orbital overlap error
    `max_orthonormality_error = max_{a,b} |(G_ov - I_R)[a, b]|`.

Throws `DimensionMismatch` or `ArgumentError` if `d.Phi`, `d.Xi`, `d.C`, or `d.Λ` has been
rebound to incompatible dimensions. Every quantity evaluates in plain `T` arithmetic without
rescaling intermediates (density contractions, matrix products, FFTs, `Λ^2`, `Λ^3`, `ħ^2`,
`ħ^4`), so a state or basis whose values approach `floatmin(T)` or `floatmax(T)` can underflow or
overflow (K193, K197).
"""
function coadjoint_invariants(
        d::CoadjointTuckerDistribution2D{T}) where {T <: Union{Float32, Float64}}
    _check_tucker_shape_2d(d, "coadjoint_invariants")
    basis = d.basis
    Phi = d.Phi
    Xi = d.Xi
    C = d.C
    Λ = d.Λ
    q = d.q
    Nx, Ny = basis.Nx, basis.Ny
    mx, my, R = size(C)

    n = _tucker_density_2d(basis, Phi, Xi, C, Λ)
    ϕ, ϕ_hat = _tucker_poisson_2d(basis, q, n)

    lap_hat = Matrix{Complex{T}}(undef, Nx, Ny)
    @inbounds for j in 1:Ny, i in 1:Nx

        lap_hat[i, j] = basis.k2[i, j] * ϕ_hat[i, j]
    end
    neg_lap_ϕ = real.(ifft(lap_hat))

    mass = (basis.hx * basis.hy) * sum(n)
    n_bar = (mass / basis.Lx) / basis.Ly
    energy_potential = (T(0.5) * q) * (basis.hx * basis.hy) * dot(n, ϕ)

    gauss_error = zero(T)
    @inbounds for j in 1:Ny, i in 1:Nx

        err_ij = abs(neg_lap_ϕ[i, j] - q * (n[i, j] - n_bar))
        gauss_error = max(gauss_error, err_ij)
    end

    G_Phi = Matrix{Complex{T}}(adjoint(Phi) * Phi)
    G_Xi = Matrix{Complex{T}}(adjoint(Xi) * Xi)
    C_mat = reshape(C, mx * my, R)
    G_C = Matrix{Complex{T}}(adjoint(C_mat) * C_mat)
    orth_Phi = _max_gram_error(G_Phi)
    orth_Xi = _max_gram_error(G_Xi)
    orth_C = _max_gram_error(G_C)

    G_Phi_T = transpose(G_Phi)
    G_Xi_T = transpose(G_Xi)
    G1_eff = zeros(Complex{T}, mx, mx)
    G2_eff = zeros(Complex{T}, my, my)
    C_tilde = Array{Complex{T}, 3}(undef, mx, my, R)
    for a in 1:R
        Ca = @view C[:, :, a]
        @views C_tilde[:, :, a] .= G_Phi * Ca * G_Xi_T
        la = Λ[a]
        iszero(la) && continue
        G1_eff .+= la .* (Ca * G_Xi_T * adjoint(Ca))
        G2_eff .+= la .* (transpose(Ca) * G_Phi_T * conj(Ca))
    end

    Phi_k = fft(Phi, 1)
    Xi_k = fft(Xi, 1)
    inv_Nx = inv(T(Nx))
    inv_Ny = inv(T(Ny))
    T_Phi = (adjoint(Phi_k) * (basis.Tx .* Phi_k)) .* inv_Nx
    T_Xi = (adjoint(Xi_k) * (basis.Ty .* Xi_k)) .* inv_Ny
    Px_Phi = (adjoint(Phi_k) * (basis.vx .* Phi_k)) .* inv_Nx
    Py_Xi = (adjoint(Xi_k) * (basis.vy .* Xi_k)) .* inv_Ny

    energy_kinetic = real(tr(G1_eff * T_Phi)) + real(tr(G2_eff * T_Xi))
    momentum_x = real(tr(G1_eff * Px_Phi))
    momentum_y = real(tr(G2_eff * Py_Xi))

    G_ov = Matrix{Complex{T}}(adjoint(C_mat) * reshape(C_tilde, mx * my, R))
    purity_casimir, cubic_casimir = _casimirs_2d(G_ov, Λ, basis.hbar)
    max_orthonormality_error = _max_gram_error(G_ov)
    energy = energy_kinetic + energy_potential

    return (; mass, energy_kinetic, energy_potential, energy,
        momentum_x, momentum_y, purity_casimir, cubic_casimir,
        gauss_error, orth_Phi, orth_Xi, orth_C, max_orthonormality_error)
end

function _validate_tucker_splitting(::Type{T}, variant::Symbol, order::Integer,
        n_iter::Integer, reg_eps::Real, svd_rtol::Real) where {T <: AbstractFloat}
    (variant === :df || variant === :ksl) || throw(ArgumentError(
        "CoadjointTuckerSplitting: variant must be :df or :ksl, got :$variant"))
    !(order isa Bool) && (order == 2 || order == 4) || throw(ArgumentError(
        "CoadjointTuckerSplitting: order must be 2 or 4, got $order"))
    !(n_iter isa Bool) && 1 <= n_iter <= typemax(Int32) || throw(ArgumentError(
        "CoadjointTuckerSplitting: n_iter must lie in 1:$(typemax(Int32)), got $n_iter"))
    !(reg_eps isa Bool) || throw(ArgumentError(
        "CoadjointTuckerSplitting: reg_eps must be a real number, got Bool $reg_eps"))
    !(svd_rtol isa Bool) || throw(ArgumentError(
        "CoadjointTuckerSplitting: svd_rtol must be a real number, got Bool $svd_rtol"))
    reg_T = convert(T, reg_eps)
    isfinite(reg_T) && reg_T >= zero(T) || throw(ArgumentError(
        "CoadjointTuckerSplitting: reg_eps must be finite and ≥ 0 in $T, got $reg_eps"))
    svd_T = convert(T, svd_rtol)
    isfinite(svd_T) && svd_T >= zero(T) || throw(ArgumentError(
        "CoadjointTuckerSplitting: svd_rtol must be finite and ≥ 0 in $T, got $svd_rtol"))
    return Int(order), Int(n_iter), reg_T, svd_T
end

@doc raw"""
    CoadjointTuckerSplitting(; variant = :df, order = 2, self_consistent = true, n_iter = 4, reg_eps = 1e-4, svd_rtol = 1e-13, adapt_spf = true)

Split-step time integrator for a 2D2V coordinate-tensor Tucker / MCTDH state
[`CoadjointTuckerDistribution2D`](@ref), composing exact 1D FFT kinetic steps on `(Phi, Xi)`
with a Tucker potential step via symmetric Strang (`order = 2`,
``T(\tau/2) \circ V(\tau) \circ T(\tau/2)``) or 4th-order Yoshida triple-jump (`order = 4`).

Supported variants:

  - `:df` (default): self-consistent symmetric Lie-group midpoint Dirac–Frenkel integrator using
    exact `2m × 2m` Stiefel geodesics on `(Phi, Xi)` and exact Hermitian eigendecomposition
    unitary propagation on the core `C`. Preserves factor/orbital orthonormality, mass, and all
    spectral Casimirs (`purity_casimir`, `cubic_casimir`).
  - `:ksl`: symmetric Lubich Tucker projector-splitting integrator (a forward half sweep and its
    adjoint) with a self-consistent midpoint potential, the potential of the state after the
    forward half sweep. It never inverts the reduced density matrices ``G^{(1)}`` or ``G^{(2)}``
    and evolves rank-deficient / singular-``G`` states smoothly. After each step of
    [`coadjoint_step!`](@ref), Strang or Yoshida, it replaces the matricised core ``C_{(3)}`` by
    its polar factor, so it keeps ``C_{(3)}^\dagger C_{(3)} = I_R`` and, with orthonormal
    `(Phi, Xi)`, mass and the spectral Casimirs.

Keywords:

  - `variant::Symbol = :df`: `:df` or `:ksl`;
  - `order::Integer = 2`: `2` (Strang) or `4` (Yoshida);
  - `self_consistent::Bool = true`: refresh the 2D Poisson potential at the midpoint of the
    potential step on each midpoint iteration, in both variants (`false` freezes the potential of
    the state at the start of the potential step; at reduced rank the projected potential flow
    changes the density, so a frozen potential can reduce the order in time to one);
  - `n_iter::Integer = 4`: number of midpoint fixed-point iterations in both variants
    (`1 ≤ n_iter ≤ typemax(Int32)`). The first iteration uses the potential at the start of the
    potential step. `:df` re-evaluates its SPF and core generators at the midpoint state on each
    iteration; `:ksl` re-evaluates only the potential, so `:ksl` with `n_iter = 1` freezes the
    potential as `self_consistent = false` does. On the reduced-rank test state of `:ksl` (SPF
    ranks `(2, 2)` on a `4 × 4` grid, `q = -2`, up to `t = 0.4`), `n_iter = 2`, `3` and `4` give
    the observed orders `2.00` (Strang) and `4.00` (Yoshida), and `n_iter = 1` gives `1.2` to
    `1.5` and `1.0`. On the two-stream test state at SPF ranks `(6, 6)`, the orbitals after
    `:ksl` steps with `n_iter = 4` differ from those with `n_iter = 40` by a relative `6e-10`
    (steps of `0.1`) and `3e-12` (steps of `0.025`);
  - `reg_eps::Real = 1e-4`: Tikhonov regularisation scale for ``G^{(1)}``, ``G^{(2)}`` in `:df`
    (finite and `≥ 0`, converted to the distribution's precision `T` at step time). The SPF
    generators use ``g / (g^2 + \delta^2)`` in place of ``1/g`` for each eigenvalue ``g`` of
    ``G^{(k)}``, with ``\delta = \epsilon \lambda_{\max}(G^{(k)})`` and ``\epsilon`` = `reg_eps`,
    a relative change of ``(\delta/g)^2 / (1 + (\delta/g)^2)``: below `1e-4` for
    ``g \ge 10^{-2} \lambda_{\max}``, and `0.15` for ``g = 2.4 \cdot 10^{-4} \lambda_{\max}``.
    On the two-stream test state at SPF ranks `(6, 6)`, whose smallest relative eigenvalue is
    `2.4e-4`, the orbitals after 30 steps of `0.1` differ by a relative `3.3e-4` from
    `reg_eps = 1e-6`, against `1.7e-3` between the steps `0.1` and `0.025`. On a core of exactly deficient multilinear rank, where ``G^{(k)}`` is
    singular, a smaller `reg_eps` puts the peak ``1/(2\delta)`` of the regularised inverse near
    the eigenvalue that the midpoint core lifts from zero: at `reg_eps = 1e-10` the midpoint
    iteration does not converge and the order falls to about one, at the default it converges
    to round-off and the step is second order;
  - `svd_rtol::Real = 1e-13`: relative singular-value truncation threshold for the 2D potential
    SVD in both `:df` and `:ksl` (finite and `≥ 0`, converted to `T` at step time);
  - `adapt_spf::Bool = true`: evolve `(Phi, Xi)` during the potential step (`false` holds the
    single-particle functions fixed to kinetic-only evolution and propagates only the core `C`).

Throws `ArgumentError` for invalid option values or `Bool` numeric arguments.
"""
struct CoadjointTuckerSplitting{T <: AbstractFloat}
    variant::Symbol
    order::Int
    self_consistent::Bool
    n_iter::Int
    reg_eps::T
    svd_rtol::T
    adapt_spf::Bool

    function CoadjointTuckerSplitting{T}(variant::Symbol, order::Integer,
            self_consistent::Bool, n_iter::Integer, reg_eps::Real,
            svd_rtol::Real, adapt_spf::Bool) where {T <: AbstractFloat}
        ord, nit, reg_T, svd_T = _validate_tucker_splitting(
            T, variant, order, n_iter, reg_eps, svd_rtol)
        return new{T}(variant, ord, self_consistent, nit, reg_T, svd_T, adapt_spf)
    end
end

function CoadjointTuckerSplitting(; variant::Symbol = :df, order::Integer = 2,
        self_consistent::Bool = true, n_iter::Integer = 4,
        reg_eps::Real = 1e-4, svd_rtol::Real = 1e-13, adapt_spf::Bool = true)
    !(reg_eps isa Bool) || throw(ArgumentError(
        "CoadjointTuckerSplitting: reg_eps must be a real number, got Bool $reg_eps"))
    !(svd_rtol isa Bool) || throw(ArgumentError(
        "CoadjointTuckerSplitting: svd_rtol must be a real number, got Bool $svd_rtol"))
    T = promote_type(typeof(float(reg_eps)), typeof(float(svd_rtol)))
    return CoadjointTuckerSplitting{T}(
        variant, order, self_consistent, n_iter, reg_eps, svd_rtol, adapt_spf)
end

function _tucker_project_potential_1d(Y::Matrix{Complex{T}},
        F::Matrix{T}) where {T <: Union{Float32, Float64}}
    rV = size(F, 2)
    U = Vector{Matrix{Complex{T}}}(undef, rV)
    for s in 1:rV
        u = adjoint(Y) * (@view(F[:, s]) .* Y)
        U[s] = T(0.5) .* (u .+ adjoint(u))
    end
    return U
end

function _tucker_kinetic_axis!(Y::Matrix{Complex{T}}, T_eig::Vector{T}, hbar::T,
        τ_kin::T) where {T <: Union{Float32, Float64}}
    N, m = size(Y)
    Yk = fft(Y, 1)
    @inbounds for i in 1:N
        ti = T_eig[i]
        iszero(ti) && continue
        θ = -(τ_kin * ti) / hbar
        isfinite(θ) || _throw_phase_overflow("2D Tucker kinetic", T)
        p = cis(θ)
        for k in 1:m
            Yk[i, k] *= p
        end
    end
    copyto!(Y, ifft(Yk, 1))
    all(isfinite, Y) || throw(ErrorException(
        "coadjoint_step!: 2D Tucker kinetic step produced non-finite factors in $T"))
    return nothing
end

function _tucker_kinetic_step!(d::CoadjointTuckerDistribution2D{T},
        τ_kin::T) where {T <: Union{Float32, Float64}}
    _tucker_kinetic_axis!(d.Phi, d.basis.Tx, d.basis.hbar, τ_kin)
    _tucker_kinetic_axis!(d.Xi, d.basis.Ty, d.basis.hbar, τ_kin)
    return nothing
end

function _tucker_svd_potential(
        V::Matrix{T}, svd_rtol::T) where {T <: Union{Float32, Float64}}
    all(isfinite, V) || throw(ErrorException(
        "coadjoint_step!: 2D Tucker potential contains non-finite entries in $T"))
    F = svd(V)
    if isempty(F.S) || iszero(F.S[1])
        return T[], Matrix{T}(undef, size(V, 1), 0), Matrix{T}(undef, size(V, 2), 0)
    end
    thresh = svd_rtol * F.S[1]
    rV = count(>=(thresh), F.S)
    rV == 0 && return T[], Matrix{T}(undef, size(V, 1), 0), Matrix{T}(undef, size(V, 2), 0)
    return Vector{T}(F.S[1:rV]), Matrix{T}(F.U[:, 1:rV]), Matrix{T}(F.V[:, 1:rV])
end

function _tucker_evolve_core_exact(C0::Array{Complex{T}, 3}, τ::T, hbar::T,
        σ::Vector{T}, Ux::Vector{Matrix{Complex{T}}},
        Uy::Vector{Matrix{Complex{T}}}) where {T <: Union{Float32, Float64}}
    isempty(σ) && return copy(C0)
    mx, my, R = size(C0)
    mxy = mx * my
    H_eff = zeros(Complex{T}, mxy, mxy)
    for s in eachindex(σ)
        H_eff .+= σ[s] .* kron(Uy[s], Ux[s])
    end
    H_herm = Hermitian(T(0.5) .* (H_eff .+ adjoint(H_eff)))
    all(isfinite, H_herm.data) || throw(ErrorException(
        "coadjoint_step!: effective core Hamiltonian overflowed in $T"))
    ev = eigen(H_herm)
    vals = ev.values
    vecs = ev.vectors
    phases = Vector{Complex{T}}(undef, mxy)
    @inbounds for k in 1:mxy
        vk = vals[k]
        if iszero(vk)
            phases[k] = one(Complex{T})
        else
            θ = -(τ * vk) / hbar
            isfinite(θ) || _throw_phase_overflow("2D Tucker core", T)
            phases[k] = cis(θ)
        end
    end
    C_mat = reshape(C0, mxy, R)
    C_proj = adjoint(vecs) * C_mat
    C_proj .*= phases
    C_out = vecs * C_proj
    return reshape(Matrix{Complex{T}}(C_out), mx, my, R)
end

function _tucker_stiefel_geodesic(Y::Matrix{Complex{T}}, Z::Matrix{Complex{T}},
        τ::T) where {T <: Union{Float32, Float64}}
    N, m = size(Y)
    N == m && return copy(Y)
    Z_perp = Z .- Y * (adjoint(Y) * Z)
    Z_perp .-= Y * (adjoint(Y) * Z_perp)
    nz = norm(Z_perp)
    isfinite(nz) || throw(ErrorException(
        "coadjoint_step!: Stiefel tangent vector overflowed in $T"))
    iszero(nz) && return copy(Y)
    F = qr(Z_perp)
    Q = Matrix{Complex{T}}(F.Q)
    Rm = Matrix{Complex{T}}(F.R)
    A = zeros(Complex{T}, 2 * m, 2 * m)
    A[1:m, (m + 1):(2 * m)] .= -adjoint(Rm)
    A[(m + 1):(2 * m), 1:m] .= Rm
    τA = τ .* A
    all(isfinite, τA) || throw(ErrorException(
        "coadjoint_step!: Stiefel geodesic generator overflowed in $T"))
    E = exp(τA)
    all(isfinite, E) || throw(ErrorException(
        "coadjoint_step!: Stiefel geodesic exponential overflowed in $T"))
    return Matrix{Complex{T}}(Y * E[1:m, 1:m] .+ Q * E[(m + 1):(2 * m), 1:m])
end

function _tucker_reg_inv(
        G::Matrix{Complex{T}}, reg_eps::T) where {T <: Union{Float32, Float64}}
    ev = eigen(Hermitian(G))
    vals = ev.values
    λmax = maximum(abs, vals; init = zero(T))
    δ = reg_eps * λmax
    inv_vals = Vector{T}(undef, length(vals))
    @inbounds for k in eachindex(vals)
        v = vals[k]
        iv = if v <= zero(T)
            zero(T)
        elseif v >= δ
            t = δ / v
            inv(v * (one(T) + t * t))
        else
            t = v / δ
            t / (δ * (one(T) + t * t))
        end
        isfinite(iv) || throw(ErrorException(
            "coadjoint_step!: Dirac-Frenkel Gram inverse overflowed in $T"))
        inv_vals[k] = iv
    end
    return Matrix{Complex{T}}(ev.vectors * (inv_vals .* adjoint(ev.vectors)))
end

function _tucker_df_generators(basis::CoadjointFourierBasis2D{T},
        Phi::Matrix{Complex{T}}, Xi::Matrix{Complex{T}},
        C::Array{Complex{T}, 3}, Λ::Vector{T}, V::Matrix{T},
        reg_eps::T, svd_rtol::T,
        adapt_spf::Bool) where {T <: Union{Float32, Float64}}
    Nx, mx = size(Phi)
    Ny, my = size(Xi)
    R = size(C, 3)
    σ, U_v, V_v = _tucker_svd_potential(V, svd_rtol)
    rV = length(σ)
    Z_Phi = zeros(Complex{T}, Nx, mx)
    Z_Xi = zeros(Complex{T}, Ny, my)
    if rV == 0
        return σ, Matrix{Complex{T}}[], Matrix{Complex{T}}[], Z_Phi, Z_Xi
    end

    Ux = _tucker_project_potential_1d(Phi, U_v)
    Uy = _tucker_project_potential_1d(Xi, V_v)

    if !adapt_spf
        return σ, Ux, Uy, Z_Phi, Z_Xi
    end

    max_Λ = maximum(Λ; init = zero(T))
    iszero(max_Λ) && return σ, Ux, Uy, Z_Phi, Z_Xi

    G1 = zeros(Complex{T}, mx, mx)
    G2 = zeros(Complex{T}, my, my)
    for a in 1:R
        wa = Λ[a] / max_Λ
        iszero(wa) && continue
        Ca = @view C[:, :, a]
        G1 .+= wa .* (Ca * adjoint(Ca))
        G2 .+= wa .* (transpose(Ca) * conj(Ca))
    end
    G1 .= T(0.5) .* (G1 .+ adjoint(G1))
    G2 .= T(0.5) .* (G2 .+ adjoint(G2))
    G1_inv = _tucker_reg_inv(G1, reg_eps)
    G2_inv = _tucker_reg_inv(G2, reg_eps)

    MF1 = zeros(Complex{T}, Nx, mx)
    MF2 = zeros(Complex{T}, Ny, my)
    M1_s = zeros(Complex{T}, mx, mx)
    M2_s = zeros(Complex{T}, my, my)
    for s in 1:rV
        fill!(M1_s, zero(Complex{T}))
        fill!(M2_s, zero(Complex{T}))
        UyT = transpose(Uy[s])
        UxT = transpose(Ux[s])
        for a in 1:R
            wa = Λ[a] / max_Λ
            iszero(wa) && continue
            Ca = @view C[:, :, a]
            M1_s .+= wa .* (Ca * UyT * adjoint(Ca))
            M2_s .+= wa .* (transpose(Ca) * UxT * conj(Ca))
        end
        MF1 .+= σ[s] .* ((@view(U_v[:, s]) .* Phi) * M1_s)
        MF2 .+= σ[s] .* ((@view(V_v[:, s]) .* Xi) * M2_s)
    end

    neg_im = Complex{T}(zero(T), -one(T))
    hbar = basis.hbar
    Z_Phi .= neg_im .* (((MF1 .- Phi * (adjoint(Phi) * MF1)) * G1_inv) ./ hbar)
    Z_Xi .= neg_im .* (((MF2 .- Xi * (adjoint(Xi) * MF2)) * G2_inv) ./ hbar)
    (all(isfinite, Z_Phi) && all(isfinite, Z_Xi)) || throw(ErrorException(
        "coadjoint_step!: Dirac-Frenkel SPF generators overflowed in $T"))
    return σ, Ux, Uy, Z_Phi, Z_Xi
end

function _tucker_step_V_df!(d::CoadjointTuckerDistribution2D{T},
        method::CoadjointTuckerSplitting, τ::T,
        reg_eps::T, svd_rtol::T) where {T <: Union{Float32, Float64}}
    basis = d.basis
    q = d.q
    Λ = d.Λ
    Phi0 = copy(d.Phi)
    Xi0 = copy(d.Xi)
    C0 = copy(d.C)

    Phi_mid = copy(Phi0)
    Xi_mid = copy(Xi0)
    C_mid = copy(C0)
    V_frozen = _tucker_potential_2d(basis, q, Phi0, Xi0, C0, Λ)
    half_τ = T(0.5) * τ

    σ = T[]
    Ux = Matrix{Complex{T}}[]
    Uy = Matrix{Complex{T}}[]
    Z_Phi = zeros(Complex{T}, size(Phi0))
    Z_Xi = zeros(Complex{T}, size(Xi0))

    for iter in 1:(method.n_iter)
        V_use = if iter == 1 || !method.self_consistent
            V_frozen
        else
            _tucker_potential_2d(basis, q, Phi_mid, Xi_mid, C_mid, Λ)
        end
        σ, Ux, Uy, Z_Phi, Z_Xi = _tucker_df_generators(
            basis, Phi_mid, Xi_mid, C_mid, Λ, V_use, reg_eps, svd_rtol, method.adapt_spf)
        if iter < method.n_iter
            if method.adapt_spf
                Phi_mid = _tucker_stiefel_geodesic(Phi0, Z_Phi, half_τ)
                Xi_mid = _tucker_stiefel_geodesic(Xi0, Z_Xi, half_τ)
            end
            C_mid = _tucker_evolve_core_exact(C0, half_τ, basis.hbar, σ, Ux, Uy)
        end
    end

    if method.adapt_spf
        copyto!(d.Phi, _tucker_stiefel_geodesic(Phi0, Z_Phi, τ))
        copyto!(d.Xi, _tucker_stiefel_geodesic(Xi0, Z_Xi, τ))
    end
    copyto!(d.C, _tucker_evolve_core_exact(C0, τ, basis.hbar, σ, Ux, Uy))
    return nothing
end

function _tucker_evolve_sylvester_gl4(X0::Matrix{Complex{T}}, τ::T, hbar::T,
        σ::Vector{T}, A_apply::F, A_norms::Vector{T},
        B_list::Vector{Matrix{Complex{T}}},
        sgn::T) where {T <: Union{Float32, Float64}, F}
    isempty(σ) && return copy(X0)
    L_op = zero(T)
    for s in eachindex(σ)
        L_op += (abs(σ[s]) * A_norms[s]) * norm(B_list[s])
    end
    step_scale = (abs(τ) * L_op) / hbar
    isfinite(step_scale) || throw(ErrorException(
        "coadjoint_step!: KSL Sylvester step scale overflowed in $T"))
    n_sub_f = ceil(T(2) * step_scale)
    (isfinite(n_sub_f) && n_sub_f <= T(10_000)) || throw(ErrorException(
        "coadjoint_step!: KSL Sylvester substep count exceeded limit in $T"))
    n_sub = max(1, Int(n_sub_f))

    X = copy(X0)
    h = τ / T(n_sub)
    coef = Complex{T}(zero(T), -(sgn / hbar))
    isfinite(imag(coef)) || throw(ErrorException(
        "coadjoint_step!: KSL Sylvester coefficient overflowed in $T"))

    a11 = T(0.25)
    a12 = T(0.25) - sqrt(T(3)) / T(6)
    a21 = T(0.25) + sqrt(T(3)) / T(6)
    a22 = T(0.25)
    tol = T(16) * eps(T)

    function rhs(Y::Matrix{Complex{T}})
        out = zeros(Complex{T}, size(Y))
        for s in eachindex(σ)
            out .+= σ[s] .* (A_apply(s, Y) * B_list[s])
        end
        return coef .* out
    end

    for _ in 1:n_sub
        k1 = rhs(X)
        k2 = k1
        converged = false
        for _ in 1:20
            k1_new = rhs(X .+ h .* (a11 .* k1 .+ a12 .* k2))
            k2_new = rhs(X .+ h .* (a21 .* k1 .+ a22 .* k2))
            err = max(norm(k1_new .- k1), norm(k2_new .- k2))
            k1, k2 = k1_new, k2_new
            isfinite(err) || throw(ErrorException(
                "coadjoint_step!: KSL Sylvester GL4 iteration overflowed in $T"))
            if iszero(err) || err <= tol * max(norm(k1), norm(k2))
                converged = true
                break
            end
        end
        converged || throw(ErrorException(
            "coadjoint_step!: KSL Sylvester GL4 iteration failed to converge in $T"))
        X .+= (T(0.5) * h) .* (k1 .+ k2)
        all(isfinite, X) || throw(ErrorException(
            "coadjoint_step!: KSL Sylvester GL4 step produced non-finite entries in $T"))
    end
    return X
end

function _tucker_ksl_mode_B(V_mat::Matrix{Complex{T}}, Y_other::Matrix{Complex{T}},
        F_other::Matrix{T}, m_other::Int, R::Int,
        r_mode::Int) where {T <: Union{Float32, Float64}}
    U_other = _tucker_project_potential_1d(Y_other, F_other)
    rV = length(U_other)
    V_mat_2d = reshape(V_mat, m_other, R * r_mode)
    B = Vector{Matrix{Complex{T}}}(undef, rV)
    for s in 1:rV
        Q_s = reshape(transpose(U_other[s]) * V_mat_2d, m_other * R, r_mode)
        Bs = adjoint(V_mat) * Q_s
        B[s] = T(0.5) .* (Bs .+ adjoint(Bs))
    end
    return B
end

function _tucker_ksl_mode_forward!(Y::Matrix{Complex{T}}, Y_other::Matrix{Complex{T}},
        W_mat::Matrix{Complex{T}}, τ::T, hbar::T, σ::Vector{T},
        F_self::Matrix{T}, F_other::Matrix{T}, norms_self::Vector{T},
        m_self::Int, m_other::Int, R::Int) where {T <: Union{Float32, Float64}}
    N_self = size(Y, 1)
    F = qr(Matrix{Complex{T}}(adjoint(W_mat)))
    V_m = Matrix{Complex{T}}(F.Q)
    R_m = Matrix{Complex{T}}(adjoint(F.R))
    r_m = size(V_m, 2)
    B_m = _tucker_ksl_mode_B(V_m, Y_other, F_other, m_other, R, r_m)
    K_m = _tucker_evolve_sylvester_gl4(
        Y * R_m, τ, hbar, σ, (s, X) -> @view(F_self[:, s]) .* X, norms_self, B_m, one(T))
    F_K = qr(K_m)
    Y .= r_m == m_self ? Matrix{Complex{T}}(F_K.Q) :
         Matrix{Complex{T}}(F_K.Q * Matrix{Complex{T}}(I, N_self, m_self))
    R_full = zeros(Complex{T}, m_self, r_m)
    R_full[1:r_m, :] .= Matrix{Complex{T}}(F_K.R)
    U_self = _tucker_project_potential_1d(Y, F_self)
    R_tilde = _tucker_evolve_sylvester_gl4(
        R_full, τ, hbar, σ, (s, X) -> U_self[s] * X, norms_self, B_m, -one(T))
    return R_tilde * adjoint(V_m)
end

function _tucker_ksl_mode_adjoint!(Y::Matrix{Complex{T}}, Y_other::Matrix{Complex{T}},
        W_mat::Matrix{Complex{T}}, τ::T, hbar::T, σ::Vector{T},
        F_self::Matrix{T}, F_other::Matrix{T}, norms_self::Vector{T},
        m_self::Int, m_other::Int, R::Int) where {T <: Union{Float32, Float64}}
    N_self = size(Y, 1)
    F = qr(Matrix{Complex{T}}(adjoint(W_mat)))
    V_m = Matrix{Complex{T}}(F.Q)
    R_m = Matrix{Complex{T}}(adjoint(F.R))
    r_m = size(V_m, 2)
    B_m = _tucker_ksl_mode_B(V_m, Y_other, F_other, m_other, R, r_m)
    U_self = _tucker_project_potential_1d(Y, F_self)
    R_back = _tucker_evolve_sylvester_gl4(
        R_m, τ, hbar, σ, (s, X) -> U_self[s] * X, norms_self, B_m, -one(T))
    K_m = _tucker_evolve_sylvester_gl4(
        Y * R_back, τ, hbar, σ, (s, X) -> @view(F_self[:, s]) .* X, norms_self, B_m, one(T))
    F_K = qr(K_m)
    Y .= r_m == m_self ? Matrix{Complex{T}}(F_K.Q) :
         Matrix{Complex{T}}(F_K.Q * Matrix{Complex{T}}(I, N_self, m_self))
    W_new = zeros(Complex{T}, m_self, m_other * R)
    W_new[1:r_m, :] .= Matrix{Complex{T}}(F_K.R) * adjoint(V_m)
    return W_new
end

function _tucker_ksl_sweep!(Phi::Matrix{Complex{T}}, Xi::Matrix{Complex{T}},
        W::Array{Complex{T}, 3}, τ::T, hbar::T, σ::Vector{T},
        U_v::Matrix{T}, V_v::Matrix{T},
        adjoint_order::Bool) where {T <: Union{Float32, Float64}}
    mx = size(Phi, 2)
    my = size(Xi, 2)
    R = size(W, 3)
    rV = length(σ)
    rV == 0 && return nothing
    U_norms = T[maximum(abs, @view(U_v[:, s]); init = zero(T)) for s in 1:rV]
    V_norms = T[maximum(abs, @view(V_v[:, s]); init = zero(T)) for s in 1:rV]

    if !adjoint_order
        W1_new = _tucker_ksl_mode_forward!(
            Phi, Xi, reshape(W, mx, my * R), τ, hbar, σ, U_v, V_v, U_norms, mx, my, R)
        copyto!(W, reshape(W1_new, mx, my, R))
        W2_new = _tucker_ksl_mode_forward!(Xi, Phi,
            reshape(permutedims(W, (2, 1, 3)), my, mx * R), τ, hbar, σ,
            V_v, U_v, V_norms, my, mx, R)
        copyto!(W, permutedims(reshape(W2_new, my, mx, R), (2, 1, 3)))
        Ux = _tucker_project_potential_1d(Phi, U_v)
        Uy = _tucker_project_potential_1d(Xi, V_v)
        copyto!(W, _tucker_evolve_core_exact(W, τ, hbar, σ, Ux, Uy))
    else
        Ux = _tucker_project_potential_1d(Phi, U_v)
        Uy = _tucker_project_potential_1d(Xi, V_v)
        copyto!(W, _tucker_evolve_core_exact(W, τ, hbar, σ, Ux, Uy))
        W2_new = _tucker_ksl_mode_adjoint!(Xi, Phi,
            reshape(permutedims(W, (2, 1, 3)), my, mx * R), τ, hbar, σ,
            V_v, U_v, V_norms, my, mx, R)
        copyto!(W, permutedims(reshape(W2_new, my, mx, R), (2, 1, 3)))
        W1_new = _tucker_ksl_mode_adjoint!(
            Phi, Xi, reshape(W, mx, my * R), τ, hbar, σ, U_v, V_v, U_norms, mx, my, R)
        copyto!(W, reshape(W1_new, mx, my, R))
    end
    return nothing
end

function _tucker_step_V_ksl!(d::CoadjointTuckerDistribution2D{T},
        method::CoadjointTuckerSplitting, τ::T,
        svd_rtol::T) where {T <: Union{Float32, Float64}}
    basis = d.basis
    mx, my, R = size(d.C)
    V = _tucker_potential_2d(basis, d.q, d.Phi, d.Xi, d.C, d.Λ)
    σ, U_v, V_v = _tucker_svd_potential(V, svd_rtol)
    isempty(σ) && return nothing
    # Midpoint fixed-point iterations: each refreshes the potential from the state at τ / 2 of
    # the potential step, propagated with the previous potential
    n_mid = method.self_consistent ? method.n_iter - 1 : 0
    half_τ = T(0.5) * τ

    if !method.adapt_spf
        for _ in 1:n_mid
            Ux = _tucker_project_potential_1d(d.Phi, U_v)
            Uy = _tucker_project_potential_1d(d.Xi, V_v)
            C_mid = _tucker_evolve_core_exact(d.C, half_τ, basis.hbar, σ, Ux, Uy)
            V = _tucker_potential_2d(basis, d.q, d.Phi, d.Xi, C_mid, d.Λ)
            σ, U_v, V_v = _tucker_svd_potential(V, svd_rtol)
        end
        Ux = _tucker_project_potential_1d(d.Phi, U_v)
        Uy = _tucker_project_potential_1d(d.Xi, V_v)
        copyto!(d.C, _tucker_evolve_core_exact(d.C, τ, basis.hbar, σ, Ux, Uy))
        return nothing
    end

    max_Λ = maximum(d.Λ; init = zero(T))
    iszero(max_Λ) && return nothing

    weight_tol = sqrt(eps(T))
    pos_idx = Int[]
    passive_idx = Int[]
    sqrt_w = T[]
    for a in 1:R
        sa = sqrt(d.Λ[a] / max_Λ)
        if sa > weight_tol
            push!(pos_idx, a)
            push!(sqrt_w, sa)
        else
            push!(passive_idx, a)
        end
    end
    isempty(pos_idx) && return nothing

    has_passive = !isempty(passive_idx)
    Phi_old = has_passive ? copy(d.Phi) : d.Phi
    Xi_old = has_passive ? copy(d.Xi) : d.Xi

    R_pos = length(pos_idx)
    W = Array{Complex{T}, 3}(undef, mx, my, R_pos)
    @inbounds for (k, a) in enumerate(pos_idx)
        sa = sqrt_w[k]
        for j in 1:my, i in 1:mx

            W[i, j, k] = sa * d.C[i, j, a]
        end
    end

    # The midpoint state is the forward half sweep. Its density is Σ_a max_Λ |W_a|², the density
    # of the positive slices; a passive slice adds at most a relative eps(T) per slice.
    Λ_W = fill(max_Λ, R_pos)
    for _ in 1:n_mid
        Phi_mid = copy(d.Phi)
        Xi_mid = copy(d.Xi)
        W_mid = copy(W)
        _tucker_ksl_sweep!(Phi_mid, Xi_mid, W_mid, half_τ, basis.hbar, σ, U_v, V_v, false)
        V = _tucker_potential_2d(basis, d.q, Phi_mid, Xi_mid, W_mid, Λ_W)
        σ, U_v, V_v = _tucker_svd_potential(V, svd_rtol)
    end

    _tucker_ksl_sweep!(d.Phi, d.Xi, W, half_τ, basis.hbar, σ, U_v, V_v, false)
    _tucker_ksl_sweep!(d.Phi, d.Xi, W, half_τ, basis.hbar, σ, U_v, V_v, true)

    @inbounds for (k, a) in enumerate(pos_idx)
        inv_sa = inv(sqrt_w[k])
        for j in 1:my, i in 1:mx

            d.C[i, j, a] = inv_sa * W[i, j, k]
        end
    end

    if has_passive
        R_pass = length(passive_idx)
        P_x = adjoint(d.Phi) * Phi_old
        P_yT = transpose(adjoint(d.Xi) * Xi_old)
        C_pass = Array{Complex{T}, 3}(undef, mx, my, R_pass)
        for (k, a) in enumerate(passive_idx)
            @views mul!(C_pass[:, :, k], P_x * d.C[:, :, a], P_yT)
        end
        Ux = _tucker_project_potential_1d(d.Phi, U_v)
        Uy = _tucker_project_potential_1d(d.Xi, V_v)
        C_pass_new = _tucker_evolve_core_exact(C_pass, τ, basis.hbar, σ, Ux, Uy)

        mxy = mx * my
        C_pos_mat = reshape(d.C[:, :, pos_idx], mxy, R_pos)
        F_pos = qr(C_pos_mat)
        n_perp = mxy - R_pos
        E_perp = zeros(Complex{T}, mxy, n_perp)
        @inbounds for j in 1:n_perp
            E_perp[R_pos + j, j] = one(Complex{T})
        end
        Q_perp = Matrix{Complex{T}}(F_pos.Q * E_perp)
        Coords = adjoint(Q_perp) * reshape(C_pass_new, mxy, R_pass)
        Fc = svd!(Coords)
        C_pass_orth = reshape(Matrix{Complex{T}}(Q_perp * (Fc.U * Fc.Vt)), mx, my, R_pass)
        @inbounds for (k, a) in enumerate(passive_idx)
            for j in 1:my, i in 1:mx

                d.C[i, j, a] = C_pass_orth[i, j, k]
            end
        end
    end
    return nothing
end

# Replace the matricised core C_(3) by its polar factor U Vᴴ, the nearest matrix with
# orthonormal columns
function _tucker_polar_core!(C::Array{Complex{T}, 3}) where {T <: Union{Float32, Float64}}
    mx, my, R = size(C)
    F = svd(reshape(C, mx * my, R))
    copyto!(C, F.U * F.Vt)
    return nothing
end

function _tucker_strang_substep!(d::CoadjointTuckerDistribution2D{T},
        method::CoadjointTuckerSplitting, τ_sub::T,
        reg_eps::T, svd_rtol::T) where {T <: Union{Float32, Float64}}
    isfinite(τ_sub) || throw(ErrorException(
        "coadjoint_step!: Tucker substep overflowed in $T"))
    half_τ = T(0.5) * τ_sub
    _tucker_kinetic_step!(d, half_τ)
    if method.variant === :df
        _tucker_step_V_df!(d, method, τ_sub, reg_eps, svd_rtol)
    else
        _tucker_step_V_ksl!(d, method, τ_sub, svd_rtol)
    end
    _tucker_kinetic_step!(d, half_τ)
    return nothing
end

@doc raw"""
    coadjoint_step!(d::CoadjointTuckerDistribution2D{T}, method::CoadjointTuckerSplitting, τ::Real) -> d

Advance the 2D2V coordinate-tensor Tucker / MCTDH state `d` in place by one step of length `τ`
using `method` (`:df` Dirac–Frenkel Lie-group midpoint or `:ksl` Lubich projector-splitting, at
`order = 2` Strang ``T(\tau/2) \circ V(\tau) \circ T(\tau/2)`` or `order = 4` Yoshida triple
jump) and return `d`. With `:ksl`, the step ends with the polar re-orthonormalisation of the
matricised core `C`.

Before any write to `d`, validates the shapes and finiteness of `d.Phi`, `d.Xi`, `d.C`, and
`d.Λ`, non-negativity of `d.Λ`, that `τ` is not a `Bool` and converts to a finite `T`, and that
`method.reg_eps` and `method.svd_rtol` convert to finite non-negative values in `T`. A zero step
(`τ == 0`) returns `d` unchanged; negative `τ` steps backward in time.

If any kinetic phase, potential/core propagation, Stiefel geodesic, or KSL substep overflows or
fails numerically, restores `d.Phi`, `d.Xi`, and `d.C` to their exact pre-step values and throws
`ErrorException`. Any other exception during the step, such as a `LAPACKException`, restores the
same values and is rethrown unchanged. Every quantity evaluates in plain `T` arithmetic without rescaling
intermediates (the kinetic and core phases `-(τ * value) / ħ`, FFTs, SVDs, eigendecompositions,
matrix products), so a step, state, or basis whose values approach `floatmin(T)` or
`floatmax(T)` can underflow or overflow (K193, K197); an overflow throws and restores the state
as above.
"""
function coadjoint_step!(d::CoadjointTuckerDistribution2D{T},
        method::CoadjointTuckerSplitting, τ::Real) where {T <: Union{Float32, Float64}}
    _check_tucker_shape_2d(d, "coadjoint_step!")
    !(τ isa Bool) || throw(ArgumentError(
        "coadjoint_step!: step τ must be a real number, got Bool $τ"))
    τ_T = _finite_step(τ, T)
    reg_eps_T = convert(T, method.reg_eps)
    (isfinite(reg_eps_T) && reg_eps_T >= zero(T)) || throw(ArgumentError(
        "coadjoint_step!: reg_eps must convert to a finite non-negative $T, " *
        "got $(method.reg_eps) (converted to $reg_eps_T)"))
    svd_rtol_T = convert(T, method.svd_rtol)
    (isfinite(svd_rtol_T) && svd_rtol_T >= zero(T)) || throw(ArgumentError(
        "coadjoint_step!: svd_rtol must convert to a finite non-negative $T, " *
        "got $(method.svd_rtol) (converted to $svd_rtol_T)"))
    all(isfinite, d.Phi) || throw(ArgumentError(
        "coadjoint_step!: d.Phi contains non-finite entries"))
    all(isfinite, d.Xi) || throw(ArgumentError(
        "coadjoint_step!: d.Xi contains non-finite entries"))
    all(isfinite, d.C) || throw(ArgumentError(
        "coadjoint_step!: d.C contains non-finite entries"))
    all(isfinite, d.Λ) || throw(ArgumentError(
        "coadjoint_step!: d.Λ contains non-finite entries"))
    all(>=(zero(T)), d.Λ) || throw(ArgumentError(
        "coadjoint_step!: d.Λ entries must be non-negative"))
    iszero(τ_T) && return d

    Phi_backup = copy(d.Phi)
    Xi_backup = copy(d.Xi)
    C_backup = copy(d.C)
    try
        if method.order == 2
            _tucker_strang_substep!(d, method, τ_T, reg_eps_T, svd_rtol_T)
        else
            w1, w0 = _yoshida_weights(T)
            _tucker_strang_substep!(d, method, w1 * τ_T, reg_eps_T, svd_rtol_T)
            _tucker_strang_substep!(d, method, w0 * τ_T, reg_eps_T, svd_rtol_T)
            _tucker_strang_substep!(d, method, w1 * τ_T, reg_eps_T, svd_rtol_T)
        end
        # A projection after each substep would break the symmetry of the Strang substep, which
        # the Yoshida composition needs; after the step it moves d.C by the drift of one step
        method.variant === :ksl && _tucker_polar_core!(d.C)
        (all(isfinite, d.Phi) && all(isfinite, d.Xi) && all(isfinite, d.C)) ||
            throw(ErrorException(
                "coadjoint_step!: Tucker step produced non-finite factors in $T"))
    catch
        copyto!(d.Phi, Phi_backup)
        copyto!(d.Xi, Xi_backup)
        copyto!(d.C, C_backup)
        rethrow()
    end
    return d
end
