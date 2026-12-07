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

function _validate_tucker_factors_2d(basis::CoadjointFourierBasis2D{T},
        Phi::AbstractMatrix{<:Number}, Xi::AbstractMatrix{<:Number},
        C::AbstractArray{<:Number, 3}, Λ::AbstractVector{<:Real},
        q::Real) where {T <: Union{Float32, Float64}}
    Base.require_one_based_indexing(Phi, Xi, C, Λ)
    Nx, Ny = basis.Nx, basis.Ny
    size(Phi, 1) == Nx || throw(DimensionMismatch(
        "CoadjointTuckerDistribution2D: Phi has $(size(Phi, 1)) rows, expected Nx = $Nx"))
    size(Xi, 1) == Ny || throw(DimensionMismatch(
        "CoadjointTuckerDistribution2D: Xi has $(size(Xi, 1)) rows, expected Ny = $Ny"))
    mx = size(Phi, 2)
    my = size(Xi, 2)
    (size(C, 1) == mx && size(C, 2) == my) || throw(DimensionMismatch(
        "CoadjointTuckerDistribution2D: C has core size ($(size(C, 1)), $(size(C, 2))), " *
        "expected ($mx, $my)"))
    R = size(C, 3)
    length(Λ) == R || throw(DimensionMismatch(
        "CoadjointTuckerDistribution2D: Λ has length $(length(Λ)), expected $R"))
    1 <= mx <= Nx || throw(ArgumentError(
        "CoadjointTuckerDistribution2D: mx = $mx must lie in 1:$Nx"))
    1 <= my <= Ny || throw(ArgumentError(
        "CoadjointTuckerDistribution2D: my = $my must lie in 1:$Ny"))
    1 <= R <= mx * my || throw(ArgumentError(
        "CoadjointTuckerDistribution2D: rank R = $R must lie in 1:$(mx * my)"))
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
`(mx, my)` via weighted HOSVD (mode-1 and mode-2 SVDs of ``\sqrt{\Lambda_a} U_{:,:,a}`` scaled
by ``\max(\Lambda)``) followed by polar SVD re-orthonormalisation of the core tensor
`C = reshape(Fc.U * Fc.Vt, mx, my, R)`. Throws `ArgumentError` unless `1 ≤ mx ≤ Nx`,
`1 ≤ my ≤ Ny`, and `R ≤ mx * my`.

Unscaled operator intermediates (plain-`T` SVDs, matrix products, and FFTs) follow the plain-`T`
boundary and can overflow or underflow near `floatmax(T)` or `floatmin(T)`.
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
    Nx, Ny = d.basis.Nx, d.basis.Ny
    size(d.Phi, 1) == Nx || throw(DimensionMismatch(
        "$context: d.Phi has $(size(d.Phi, 1)) rows, expected Nx = $Nx"))
    size(d.Xi, 1) == Ny || throw(DimensionMismatch(
        "$context: d.Xi has $(size(d.Xi, 1)) rows, expected Ny = $Ny"))
    mx = size(d.Phi, 2)
    my = size(d.Xi, 2)
    (size(d.C, 1) == mx && size(d.C, 2) == my) || throw(DimensionMismatch(
        "$context: d.C has core size ($(size(d.C, 1)), $(size(d.C, 2))), expected ($mx, $my)"))
    R = size(d.C, 3)
    length(d.Λ) == R || throw(DimensionMismatch(
        "$context: d.Λ has length $(length(d.Λ)), expected $R"))
    1 <= mx <= Nx || throw(ArgumentError(
        "$context: mx = $mx must lie in 1:$Nx"))
    1 <= my <= Ny || throw(ArgumentError(
        "$context: my = $my must lie in 1:$Ny"))
    1 <= R <= mx * my || throw(ArgumentError(
        "$context: rank R = $R must lie in 1:$(mx * my)"))
    return nothing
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
  - scaled `purity_casimir = Tr((G_ov Λ)^2) / (8π^2 ħ^2)` and
    `cubic_casimir = Tr((G_ov Λ)^3) / (48π^4 ħ^4)` avoiding premature `Λ^2` / `Λ^3` overflow;
  - factor orthonormality errors `orth_Phi`, `orth_Xi`, `orth_C` and full orbital overlap error
    `max_orthonormality_error = max_{a,b} |(G_ov - I_R)[a, b]|`.

Throws `DimensionMismatch` or `ArgumentError` if `d.Phi`, `d.Xi`, `d.C`, or `d.Λ` has been
rebound to incompatible dimensions. Unscaled density contractions, matrix products, and FFTs
evaluate in plain `T` arithmetic and can overflow or underflow near `floatmax(T)` or `floatmin(T)`.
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
    CoadjointTuckerSplitting(; variant = :df, order = 2, self_consistent = true, n_iter = 4, reg_eps = 1e-10, svd_rtol = 1e-13, adapt_spf = true)

Split-step time integrator for a 2D2V coordinate-tensor Tucker / MCTDH state
[`CoadjointTuckerDistribution2D`](@ref), composing exact 1D FFT kinetic steps on `(Phi, Xi)`
with a Tucker potential step via symmetric Strang (`order = 2`,
``T(\tau/2) \circ V(\tau) \circ T(\tau/2)``) or 4th-order Yoshida triple-jump (`order = 4`).

Supported variants:

  - `:df` (default): self-consistent symmetric Lie-group midpoint Dirac–Frenkel integrator using
    exact `2m × 2m` Stiefel geodesics on `(Phi, Xi)` and exact Hermitian eigendecomposition
    unitary propagation on the core `C`. Preserves factor/orbital orthonormality, mass, and all
    spectral Casimirs (`purity_casimir`, `cubic_casimir`).
  - `:ksl`: symmetric Lubich Tucker projector-splitting integrator that never inverts the reduced
    density matrices ``G^{(1)}`` or ``G^{(2)}`` and evolves rank-deficient / singular-``G``
    states smoothly.

Keywords:

  - `variant::Symbol = :df`: `:df` or `:ksl`;
  - `order::Integer = 2`: `2` (Strang) or `4` (Yoshida);
  - `self_consistent::Bool = true`: refresh the midpoint 2D Poisson potential on each `:df`
    midpoint iteration (`false` freezes the initial potential);
  - `n_iter::Integer = 4`: number of midpoint fixed-point iterations in `:df`
    (`1 ≤ n_iter ≤ typemax(Int32)`);
  - `reg_eps::Real = 1e-10`: Tikhonov regularisation scale for ``G^{(1)}``, ``G^{(2)}`` in `:df`
    (finite and `≥ 0`, converted to the distribution's precision `T` at step time);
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
        reg_eps::Real = 1e-10, svd_rtol::Real = 1e-13, adapt_spf::Bool = true)
    !(reg_eps isa Bool) || throw(ArgumentError(
        "CoadjointTuckerSplitting: reg_eps must be a real number, got Bool $reg_eps"))
    !(svd_rtol isa Bool) || throw(ArgumentError(
        "CoadjointTuckerSplitting: svd_rtol must be a real number, got Bool $svd_rtol"))
    T = promote_type(typeof(float(reg_eps)), typeof(float(svd_rtol)))
    return CoadjointTuckerSplitting{T}(
        variant, order, self_consistent, n_iter, reg_eps, svd_rtol, adapt_spf)
end

function _tucker_kinetic_axis!(Y::Matrix{Complex{T}}, T_eig::Vector{T}, hbar::T,
        τ_kin::T) where {T <: Union{Float32, Float64}}
    N, m = size(Y)
    s = τ_kin / hbar
    fast_scale = isfinite(s) && (iszero(τ_kin) || abs(s) >= floatmin(T))
    Yk = fft(Y, 1)
    @inbounds for i in 1:N
        ti = T_eig[i]
        iszero(ti) && continue
        θ = fast_scale ? -(s * ti) : _exact_phase_2d(τ_kin, ti, hbar)
        if !isfinite(θ)
            θ = _exact_phase_2d(τ_kin, ti, hbar)
        end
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
    s_scale = τ / hbar
    fast_scale = isfinite(s_scale) && (iszero(τ) || abs(s_scale) >= floatmin(T))
    phases = Vector{Complex{T}}(undef, mxy)
    @inbounds for k in 1:mxy
        vk = vals[k]
        if iszero(vk)
            phases[k] = one(Complex{T})
        else
            θ = fast_scale ? -(s_scale * vk) : _exact_phase_2d(τ, vk, hbar)
            if !isfinite(θ)
                θ = _exact_phase_2d(τ, vk, hbar)
            end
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
    δ = reg_eps * max(λmax, one(T))
    inv_vals = Vector{T}(undef, length(vals))
    @inbounds for k in eachindex(vals)
        v = vals[k]
        if v <= zero(T)
            inv_vals[k] = zero(T)
        elseif v >= δ
            t = δ / v
            inv_vals[k] = inv(v * (one(T) + t * t))
        else
            t = v / δ
            inv_vals[k] = t / (δ * (one(T) + t * t))
        end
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

    Ux = Vector{Matrix{Complex{T}}}(undef, rV)
    Uy = Vector{Matrix{Complex{T}}}(undef, rV)
    for s in 1:rV
        ux = adjoint(Phi) * (@view(U_v[:, s]) .* Phi)
        uy = adjoint(Xi) * (@view(V_v[:, s]) .* Xi)
        Ux[s] = T(0.5) .* (ux .+ adjoint(ux))
        Uy[s] = T(0.5) .* (uy .+ adjoint(uy))
    end

    if !adapt_spf
        return σ, Ux, Uy, Z_Phi, Z_Xi
    end

    G1 = zeros(Complex{T}, mx, mx)
    G2 = zeros(Complex{T}, my, my)
    for a in 1:R
        la = Λ[a]
        iszero(la) && continue
        Ca = @view C[:, :, a]
        G1 .+= la .* (Ca * adjoint(Ca))
        G2 .+= la .* (transpose(Ca) * conj(Ca))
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
            la = Λ[a]
            iszero(la) && continue
            Ca = @view C[:, :, a]
            M1_s .+= la .* (Ca * UyT * adjoint(Ca))
            M2_s .+= la .* (transpose(Ca) * UxT * conj(Ca))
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
            if err <= tol * max(norm(k1), norm(k2), one(T))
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

function _tucker_ksl_mode1_B(V1::Matrix{Complex{T}}, Xi::Matrix{Complex{T}},
        V_v::Matrix{T}, my::Int, R::Int, r1::Int) where {T <: Union{Float32, Float64}}
    rV = size(V_v, 2)
    V1_3 = reshape(V1, my, R, r1)
    B1 = Vector{Matrix{Complex{T}}}(undef, rV)
    for s in 1:rV
        Uy_s = adjoint(Xi) * (@view(V_v[:, s]) .* Xi)
        Q_s = reshape(transpose(Uy_s) * reshape(V1_3, my, R * r1), my * R, r1)
        Bs = adjoint(V1) * Q_s
        B1[s] = T(0.5) .* (Bs .+ adjoint(Bs))
    end
    return B1
end

function _tucker_ksl_mode2_B(V2::Matrix{Complex{T}}, Phi::Matrix{Complex{T}},
        U_v::Matrix{T}, mx::Int, R::Int, r2::Int) where {T <: Union{Float32, Float64}}
    rV = size(U_v, 2)
    V2_3 = reshape(V2, mx, R, r2)
    B2 = Vector{Matrix{Complex{T}}}(undef, rV)
    for s in 1:rV
        Ux_s = adjoint(Phi) * (@view(U_v[:, s]) .* Phi)
        Q_s = reshape(transpose(Ux_s) * reshape(V2_3, mx, R * r2), mx * R, r2)
        Bs = adjoint(V2) * Q_s
        B2[s] = T(0.5) .* (Bs .+ adjoint(Bs))
    end
    return B2
end

function _tucker_ksl_sweep!(Phi::Matrix{Complex{T}}, Xi::Matrix{Complex{T}},
        W::Array{Complex{T}, 3}, τ::T, hbar::T, σ::Vector{T},
        U_v::Matrix{T}, V_v::Matrix{T},
        adjoint_order::Bool) where {T <: Union{Float32, Float64}}
    Nx, mx = size(Phi)
    Ny, my = size(Xi)
    R = size(W, 3)
    rV = length(σ)
    rV == 0 && return nothing
    U_norms = T[maximum(abs, @view(U_v[:, s]); init = zero(T)) for s in 1:rV]
    V_norms = T[maximum(abs, @view(V_v[:, s]); init = zero(T)) for s in 1:rV]

    function mode1_forward!()
        W1 = reshape(W, mx, my * R)
        F = qr(Matrix{Complex{T}}(adjoint(W1)))
        V1 = Matrix{Complex{T}}(F.Q)
        R1 = Matrix{Complex{T}}(adjoint(F.R))
        r1 = size(V1, 2)
        B1 = _tucker_ksl_mode1_B(V1, Xi, V_v, my, R, r1)
        K1 = Phi * R1
        K1 = _tucker_evolve_sylvester_gl4(
            K1, τ, hbar, σ, (s, X) -> @view(U_v[:, s]) .* X, U_norms, B1, one(T))
        F_K = qr(K1)
        Phi_new = r1 == mx ? Matrix{Complex{T}}(F_K.Q) :
                  Matrix{Complex{T}}(F_K.Q * Matrix{Complex{T}}(I, Nx, mx))
        Phi .= Phi_new
        R1_plus = Matrix{Complex{T}}(F_K.R)
        Q_sub = @view Phi[:, 1:r1]
        Ux_sub = Vector{Matrix{Complex{T}}}(undef, rV)
        for s in 1:rV
            ux = adjoint(Q_sub) * (@view(U_v[:, s]) .* Q_sub)
            Ux_sub[s] = T(0.5) .* (ux .+ adjoint(ux))
        end
        R1_tilde = _tucker_evolve_sylvester_gl4(
            R1_plus, τ, hbar, σ, (s, X) -> Ux_sub[s] * X, U_norms, B1, -one(T))
        W1_new = zeros(Complex{T}, mx, my * R)
        W1_new[1:r1, :] .= R1_tilde * adjoint(V1)
        copyto!(W, reshape(W1_new, mx, my, R))
        return nothing
    end

    function mode2_forward!()
        W2_3 = permutedims(W, (2, 1, 3))
        W2 = reshape(W2_3, my, mx * R)
        F = qr(Matrix{Complex{T}}(adjoint(W2)))
        V2 = Matrix{Complex{T}}(F.Q)
        R2 = Matrix{Complex{T}}(adjoint(F.R))
        r2 = size(V2, 2)
        B2 = _tucker_ksl_mode2_B(V2, Phi, U_v, mx, R, r2)
        K2 = Xi * R2
        K2 = _tucker_evolve_sylvester_gl4(
            K2, τ, hbar, σ, (s, X) -> @view(V_v[:, s]) .* X, V_norms, B2, one(T))
        F_K = qr(K2)
        Xi_new = r2 == my ? Matrix{Complex{T}}(F_K.Q) :
                 Matrix{Complex{T}}(F_K.Q * Matrix{Complex{T}}(I, Ny, my))
        Xi .= Xi_new
        R2_plus = Matrix{Complex{T}}(F_K.R)
        Q_sub = @view Xi[:, 1:r2]
        Uy_sub = Vector{Matrix{Complex{T}}}(undef, rV)
        for s in 1:rV
            uy = adjoint(Q_sub) * (@view(V_v[:, s]) .* Q_sub)
            Uy_sub[s] = T(0.5) .* (uy .+ adjoint(uy))
        end
        R2_tilde = _tucker_evolve_sylvester_gl4(
            R2_plus, τ, hbar, σ, (s, X) -> Uy_sub[s] * X, V_norms, B2, -one(T))
        W2_new = zeros(Complex{T}, my, mx * R)
        W2_new[1:r2, :] .= R2_tilde * adjoint(V2)
        copyto!(W, permutedims(reshape(W2_new, my, mx, R), (2, 1, 3)))
        return nothing
    end

    function mode2_adjoint!()
        W2_3 = permutedims(W, (2, 1, 3))
        W2 = reshape(W2_3, my, mx * R)
        F = qr(Matrix{Complex{T}}(adjoint(W2)))
        V2 = Matrix{Complex{T}}(F.Q)
        R2 = Matrix{Complex{T}}(adjoint(F.R))
        r2 = size(V2, 2)
        B2 = _tucker_ksl_mode2_B(V2, Phi, U_v, mx, R, r2)
        Uy = Vector{Matrix{Complex{T}}}(undef, rV)
        for s in 1:rV
            uy = adjoint(Xi) * (@view(V_v[:, s]) .* Xi)
            Uy[s] = T(0.5) .* (uy .+ adjoint(uy))
        end
        R2_back = _tucker_evolve_sylvester_gl4(
            R2, τ, hbar, σ, (s, X) -> Uy[s] * X, V_norms, B2, -one(T))
        K2 = _tucker_evolve_sylvester_gl4(
            Xi * R2_back, τ, hbar, σ, (s, X) -> @view(V_v[:, s]) .* X, V_norms, B2, one(T))
        F_K = qr(K2)
        Xi_new = r2 == my ? Matrix{Complex{T}}(F_K.Q) :
                 Matrix{Complex{T}}(F_K.Q * Matrix{Complex{T}}(I, Ny, my))
        Xi .= Xi_new
        W2_new = zeros(Complex{T}, my, mx * R)
        W2_new[1:r2, :] .= Matrix{Complex{T}}(F_K.R) * adjoint(V2)
        copyto!(W, permutedims(reshape(W2_new, my, mx, R), (2, 1, 3)))
        return nothing
    end

    function mode1_adjoint!()
        W1 = reshape(W, mx, my * R)
        F = qr(Matrix{Complex{T}}(adjoint(W1)))
        V1 = Matrix{Complex{T}}(F.Q)
        R1 = Matrix{Complex{T}}(adjoint(F.R))
        r1 = size(V1, 2)
        B1 = _tucker_ksl_mode1_B(V1, Xi, V_v, my, R, r1)
        Ux = Vector{Matrix{Complex{T}}}(undef, rV)
        for s in 1:rV
            ux = adjoint(Phi) * (@view(U_v[:, s]) .* Phi)
            Ux[s] = T(0.5) .* (ux .+ adjoint(ux))
        end
        R1_back = _tucker_evolve_sylvester_gl4(
            R1, τ, hbar, σ, (s, X) -> Ux[s] * X, U_norms, B1, -one(T))
        K1 = _tucker_evolve_sylvester_gl4(
            Phi * R1_back, τ, hbar, σ, (s, X) -> @view(U_v[:, s]) .* X, U_norms, B1, one(T))
        F_K = qr(K1)
        Phi_new = r1 == mx ? Matrix{Complex{T}}(F_K.Q) :
                  Matrix{Complex{T}}(F_K.Q * Matrix{Complex{T}}(I, Nx, mx))
        Phi .= Phi_new
        W1_new = zeros(Complex{T}, mx, my * R)
        W1_new[1:r1, :] .= Matrix{Complex{T}}(F_K.R) * adjoint(V1)
        copyto!(W, reshape(W1_new, mx, my, R))
        return nothing
    end

    function core_step!()
        Ux = Vector{Matrix{Complex{T}}}(undef, rV)
        Uy = Vector{Matrix{Complex{T}}}(undef, rV)
        for s in 1:rV
            ux = adjoint(Phi) * (@view(U_v[:, s]) .* Phi)
            uy = adjoint(Xi) * (@view(V_v[:, s]) .* Xi)
            Ux[s] = T(0.5) .* (ux .+ adjoint(ux))
            Uy[s] = T(0.5) .* (uy .+ adjoint(uy))
        end
        copyto!(W, _tucker_evolve_core_exact(W, τ, hbar, σ, Ux, Uy))
        return nothing
    end

    if !adjoint_order
        mode1_forward!()
        mode2_forward!()
        core_step!()
    else
        core_step!()
        mode2_adjoint!()
        mode1_adjoint!()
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

    if !method.adapt_spf
        rV = length(σ)
        Ux = Vector{Matrix{Complex{T}}}(undef, rV)
        Uy = Vector{Matrix{Complex{T}}}(undef, rV)
        for s in 1:rV
            ux = adjoint(d.Phi) * (@view(U_v[:, s]) .* d.Phi)
            uy = adjoint(d.Xi) * (@view(V_v[:, s]) .* d.Xi)
            Ux[s] = T(0.5) .* (ux .+ adjoint(ux))
            Uy[s] = T(0.5) .* (uy .+ adjoint(uy))
        end
        copyto!(d.C, _tucker_evolve_core_exact(d.C, τ, basis.hbar, σ, Ux, Uy))
        return nothing
    end

    max_Λ = maximum(d.Λ; init = zero(T))
    iszero(max_Λ) && return nothing

    pos_idx = Int[]
    zero_idx = Int[]
    sqrt_w = T[]
    for a in 1:R
        sa = sqrt(d.Λ[a] / max_Λ)
        if sa > zero(T)
            push!(pos_idx, a)
            push!(sqrt_w, sa)
        else
            push!(zero_idx, a)
        end
    end
    isempty(pos_idx) && return nothing

    R_pos = length(pos_idx)
    W = Array{Complex{T}, 3}(undef, mx, my, R_pos)
    @inbounds for (k, a) in enumerate(pos_idx)
        sa = sqrt_w[k]
        for j in 1:my, i in 1:mx

            W[i, j, k] = sa * d.C[i, j, a]
        end
    end

    half_τ = T(0.5) * τ
    _tucker_ksl_sweep!(d.Phi, d.Xi, W, half_τ, basis.hbar, σ, U_v, V_v, false)
    _tucker_ksl_sweep!(d.Phi, d.Xi, W, half_τ, basis.hbar, σ, U_v, V_v, true)

    @inbounds for (k, a) in enumerate(pos_idx)
        inv_sa = inv(sqrt_w[k])
        for j in 1:my, i in 1:mx

            d.C[i, j, a] = inv_sa * W[i, j, k]
        end
    end

    if !isempty(zero_idx)
        rV = length(σ)
        Ux = Vector{Matrix{Complex{T}}}(undef, rV)
        Uy = Vector{Matrix{Complex{T}}}(undef, rV)
        for s in 1:rV
            ux = adjoint(d.Phi) * (@view(U_v[:, s]) .* d.Phi)
            uy = adjoint(d.Xi) * (@view(V_v[:, s]) .* d.Xi)
            Ux[s] = T(0.5) .* (ux .+ adjoint(ux))
            Uy[s] = T(0.5) .* (uy .+ adjoint(uy))
        end
        C_zero = d.C[:, :, zero_idx]
        C_zero_new = _tucker_evolve_core_exact(C_zero, τ, basis.hbar, σ, Ux, Uy)
        @inbounds for (k, a) in enumerate(zero_idx)
            for j in 1:my, i in 1:mx

                d.C[i, j, a] = C_zero_new[i, j, k]
            end
        end
    end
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
jump) and return `d`.

Before any write to `d`, validates the shapes and finiteness of `d.Phi`, `d.Xi`, `d.C`, and
`d.Λ`, non-negativity of `d.Λ`, that `τ` is not a `Bool` and converts to a finite `T`, and that
`method.reg_eps` and `method.svd_rtol` convert to finite non-negative values in `T`. A zero step
(`τ == 0`) returns `d` unchanged; negative `τ` steps backward in time.

If any kinetic phase, potential/core propagation, Stiefel geodesic, or KSL substep overflows or
fails numerically, restores `d.Phi`, `d.Xi`, and `d.C` to their exact pre-step values and throws
`ErrorException`. Unscaled operator intermediates (plain-`T` FFTs, SVDs, eigendecompositions,
and matrix products) follow the plain-`T` boundary near `floatmax(T)` or `floatmin(T)`.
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
        (all(isfinite, d.Phi) && all(isfinite, d.Xi) && all(isfinite, d.C)) ||
            throw(ErrorException(
                "coadjoint_step!: Tucker step produced non-finite factors in $T"))
    catch err
        copyto!(d.Phi, Phi_backup)
        copyto!(d.Xi, Xi_backup)
        copyto!(d.C, C_backup)
        err isa ErrorException && rethrow()
        throw(ErrorException(
            "coadjoint_step!: Tucker step failed in $T with $(typeof(err))"))
    end
    return d
end
