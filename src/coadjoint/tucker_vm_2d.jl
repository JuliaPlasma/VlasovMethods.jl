function _check_tucker_maxwell_dims_2d(basis::CoadjointFourierBasis2D,
        Phi::AbstractMatrix, Xi::AbstractMatrix, C::AbstractArray{<:Any, 3},
        Λ::AbstractVector, Ax::AbstractMatrix, Ay::AbstractMatrix,
        Ex_perp::AbstractMatrix, Ey_perp::AbstractMatrix,
        context::AbstractString, prefix::AbstractString)
    _check_tucker_dims_2d(basis, Phi, Xi, C, Λ, context, prefix)
    Nx, Ny = basis.Nx, basis.Ny
    size(Ax) == (Nx, Ny) || throw(DimensionMismatch(
        "$context: $(prefix)Ax has size $(size(Ax)), expected ($Nx, $Ny)"))
    size(Ay) == (Nx, Ny) || throw(DimensionMismatch(
        "$context: $(prefix)Ay has size $(size(Ay)), expected ($Nx, $Ny)"))
    size(Ex_perp) == (Nx, Ny) || throw(DimensionMismatch(
        "$context: $(prefix)Ex_perp has size $(size(Ex_perp)), expected ($Nx, $Ny)"))
    size(Ey_perp) == (Nx, Ny) || throw(DimensionMismatch(
        "$context: $(prefix)Ey_perp has size $(size(Ey_perp)), expected ($Nx, $Ny)"))
    return nothing
end

function _validate_tucker_maxwell_2d_state(basis::CoadjointFourierBasis2D{T},
        Phi::AbstractMatrix{<:Number}, Xi::AbstractMatrix{<:Number},
        C::AbstractArray{<:Number, 3}, Λ::AbstractVector{<:Real},
        Ax::AbstractMatrix{<:Real}, Ay::AbstractMatrix{<:Real},
        Ex_perp::AbstractMatrix{<:Real}, Ey_perp::AbstractMatrix{<:Real},
        q::Real) where {T <: Union{Float32, Float64}}
    Base.require_one_based_indexing(Phi, Xi, C, Λ, Ax, Ay, Ex_perp, Ey_perp)
    _check_tucker_maxwell_dims_2d(basis, Phi, Xi, C, Λ, Ax, Ay, Ex_perp, Ey_perp,
        "CoadjointTuckerMaxwellState2D", "")
    q_T = _validate_charge_2d(T, q, "CoadjointTuckerMaxwellState2D")
    !_has_bool_numeric_entry(Phi) || throw(ArgumentError(
        "CoadjointTuckerMaxwellState2D: Phi entries must be numeric, not Bool"))
    !_has_bool_numeric_entry(Xi) || throw(ArgumentError(
        "CoadjointTuckerMaxwellState2D: Xi entries must be numeric, not Bool"))
    !_has_bool_numeric_entry(C) || throw(ArgumentError(
        "CoadjointTuckerMaxwellState2D: C entries must be numeric, not Bool"))
    !_has_bool_real_entry(Λ) || throw(ArgumentError(
        "CoadjointTuckerMaxwellState2D: Λ entries must be real numbers, not Bool"))
    !_has_bool_real_entry(Ax) || throw(ArgumentError(
        "CoadjointTuckerMaxwellState2D: Ax entries must be real numbers, not Bool"))
    !_has_bool_real_entry(Ay) || throw(ArgumentError(
        "CoadjointTuckerMaxwellState2D: Ay entries must be real numbers, not Bool"))
    !_has_bool_real_entry(Ex_perp) || throw(ArgumentError(
        "CoadjointTuckerMaxwellState2D: Ex_perp entries must be real numbers, not Bool"))
    !_has_bool_real_entry(Ey_perp) || throw(ArgumentError(
        "CoadjointTuckerMaxwellState2D: Ey_perp entries must be real numbers, not Bool"))
    Phi_T = Matrix{Complex{T}}(Phi)
    Xi_T = Matrix{Complex{T}}(Xi)
    C_T = Array{Complex{T}, 3}(C)
    Λ_T = Vector{T}(Λ)
    Ax_T = Matrix{T}(Ax)
    Ay_T = Matrix{T}(Ay)
    Ex_T = Matrix{T}(Ex_perp)
    Ey_T = Matrix{T}(Ey_perp)
    all(isfinite, Phi_T) || throw(ArgumentError(
        "CoadjointTuckerMaxwellState2D: Phi contains non-finite entries in Complex{$T}"))
    all(isfinite, Xi_T) || throw(ArgumentError(
        "CoadjointTuckerMaxwellState2D: Xi contains non-finite entries in Complex{$T}"))
    all(isfinite, C_T) || throw(ArgumentError(
        "CoadjointTuckerMaxwellState2D: C contains non-finite entries in Complex{$T}"))
    all(isfinite, Λ_T) || throw(ArgumentError(
        "CoadjointTuckerMaxwellState2D: Λ contains non-finite entries in $T"))
    all(>=(zero(T)), Λ_T) || throw(ArgumentError(
        "CoadjointTuckerMaxwellState2D: Λ entries must be non-negative in $T"))
    all(isfinite, Ax_T) || throw(ArgumentError(
        "CoadjointTuckerMaxwellState2D: Ax contains non-finite entries in $T"))
    all(isfinite, Ay_T) || throw(ArgumentError(
        "CoadjointTuckerMaxwellState2D: Ay contains non-finite entries in $T"))
    all(isfinite, Ex_T) || throw(ArgumentError(
        "CoadjointTuckerMaxwellState2D: Ex_perp contains non-finite entries in $T"))
    all(isfinite, Ey_T) || throw(ArgumentError(
        "CoadjointTuckerMaxwellState2D: Ey_perp contains non-finite entries in $T"))
    return q_T, Phi_T, Xi_T, C_T, Λ_T, Ax_T, Ay_T, Ex_T, Ey_T
end

@doc raw"""
    CoadjointTuckerMaxwellState2D{T <: Union{Float32, Float64}}

Coordinate-tensor Tucker / MCTDH dynamical low-rank coadjoint-orbit Vlasov–Maxwell state coupled
to 2D Coulomb-gauge electromagnetic fields ``(A_x, A_y, E_{\perp,x}, E_{\perp,y})`` over a
[`CoadjointFourierBasis2D`](@ref) in floating-point precision `T ∈ {Float32, Float64}`:

```math
U_{i, j, a} = \sum_{p=1}^{m_x} \sum_{q=1}^{m_y} C_{p, q, a} \, \Phi_{i, p} \, \Xi_{j, q} ,
\qquad \rho = U_{\mathrm{mat}} \Lambda U_{\mathrm{mat}}^\dagger ,
\qquad \nabla \cdot A = \nabla \cdot E_\perp = 0 ,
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
  - `Λ::Vector{T}`: length-`R` vector of non-negative orbital weights;
  - `Ax::Matrix{T}`, `Ay::Matrix{T}`: `Nx × Ny` Coulomb-gauge vector potential components;
  - `Ex_perp::Matrix{T}`, `Ey_perp::Matrix{T}`: `Nx × Ny` solenoidal transverse electric field
    components.

    CoadjointTuckerMaxwellState2D(basis, Phi, Xi, C, Λ, Ax, Ay, Ex_perp, Ey_perp; q = -one(T))

Direct constructor copying all mutable inputs (`Phi`, `Xi`, `C`, `Λ`, `Ax`, `Ay`, `Ex_perp`,
`Ey_perp`) into fresh typed arrays. Throws `DimensionMismatch` on shape mismatches and
`ArgumentError` on non-1-based arrays, invalid ranks (`mx ∉ 1:Nx`, `my ∉ 1:Ny`, `R ∉ 1:(mx * my)`),
zero, `Bool`, or non-finite `q`, `Bool` or non-finite factor/field entries, or `Bool`, negative,
or non-finite `Λ`. It does not check or enforce factor/core orthonormality
(``\Phi^\dagger \Phi = I_{m_x}``, ``\Xi^\dagger \Xi = I_{m_y}``,
``C_{(3)}^\dagger C_{(3)} = I_R``) or Coulomb-gauge solenoidality
(``\nabla \cdot A = \nabla \cdot E_\perp = 0``): callers must supply orthonormal factors and
core when `Λ` is to hold the spectrum of `ρ`, and divergence-free fields (or project via HOSVD
from a [`CoadjointMaxwellState2D`](@ref)).

    CoadjointTuckerMaxwellState2D(st::CoadjointMaxwellState2D{T}, mx::Integer, my::Integer)

Project an exact 2D2V [`CoadjointMaxwellState2D`](@ref) onto a Tucker Vlasov–Maxwell state of
SPF ranks `(mx, my)` via weighted HOSVD (mode-1 and mode-2 SVDs of
``\sqrt{\Lambda_a / \max(\Lambda)} U_{:,:,a}``) followed by polar SVD re-orthonormalisation of
the core tensor `C = reshape(Fc.U * Fc.Vt, mx, my, R)`, copying `(Λ, Ax, Ay, Ex_perp, Ey_perp)`
without aliasing. Throws `ArgumentError` unless `1 ≤ mx ≤ Nx`, `1 ≤ my ≤ Ny`, and `R ≤ mx * my`.

Unscaled operator intermediates (plain-`T` contractions, SVDs, eigendecompositions, FFTs, and
field squares) follow the plain-`T` boundary and can overflow or underflow near `floatmax(T)`
or `floatmin(T)`.
"""
mutable struct CoadjointTuckerMaxwellState2D{T <: Union{Float32, Float64}}
    const basis::CoadjointFourierBasis2D{T}
    const q::T
    Phi::Matrix{Complex{T}}
    Xi::Matrix{Complex{T}}
    C::Array{Complex{T}, 3}
    Λ::Vector{T}
    Ax::Matrix{T}
    Ay::Matrix{T}
    Ex_perp::Matrix{T}
    Ey_perp::Matrix{T}

    function CoadjointTuckerMaxwellState2D(basis::CoadjointFourierBasis2D{T},
            Phi::AbstractMatrix{<:Number}, Xi::AbstractMatrix{<:Number},
            C::AbstractArray{<:Number, 3}, Λ::AbstractVector{<:Real},
            Ax::AbstractMatrix{<:Real}, Ay::AbstractMatrix{<:Real},
            Ex_perp::AbstractMatrix{<:Real}, Ey_perp::AbstractMatrix{<:Real};
            q::Real = -one(T)) where {T <: Union{Float32, Float64}}
        q_T, Phi_T, Xi_T, C_T, Λ_T, Ax_T, Ay_T, Ex_T,
        Ey_T = _validate_tucker_maxwell_2d_state(
            basis, Phi, Xi, C, Λ, Ax, Ay, Ex_perp, Ey_perp, q)
        return new{T}(basis, q_T, Phi_T, Xi_T, C_T, Λ_T, Ax_T, Ay_T, Ex_T, Ey_T)
    end
end

function CoadjointTuckerMaxwellState2D(st::CoadjointMaxwellState2D{T},
        mx::Integer, my::Integer) where {T <: Union{Float32, Float64}}
    _check_maxwell_2d_shape(st, "CoadjointTuckerMaxwellState2D")
    Nx, Ny, R = size(st.U)
    !(mx isa Bool) && 1 <= mx <= Nx || throw(ArgumentError(
        "CoadjointTuckerMaxwellState2D: mx = $mx must be an integer in 1:$Nx"))
    !(my isa Bool) && 1 <= my <= Ny || throw(ArgumentError(
        "CoadjointTuckerMaxwellState2D: my = $my must be an integer in 1:$Ny"))
    mx_int = Int(mx)
    my_int = Int(my)
    R <= mx_int * my_int || throw(ArgumentError(
        "CoadjointTuckerMaxwellState2D: rank R = $R exceeds mx * my = $(mx_int * my_int)"))
    _check_maxwell_2d_state_finite(st, "CoadjointTuckerMaxwellState2D")

    W = Array{Complex{T}, 3}(undef, Nx, Ny, R)
    max_Λ = maximum(st.Λ; init = zero(T))
    if iszero(max_Λ)
        copyto!(W, st.U)
    else
        @inbounds for a in 1:R
            sw = sqrt(st.Λ[a] / max_Λ)
            for j in 1:Ny, i in 1:Nx

                W[i, j, a] = sw * st.U[i, j, a]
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
        @views mul!(C_raw[:, :, a], PhiH * st.U[:, :, a], Xi_conj)
    end
    C_mat = reshape(C_raw, mx_int * my_int, R)
    Fc = svd!(C_mat)
    C_orth = reshape(Matrix{Complex{T}}(Fc.U * Fc.Vt), mx_int, my_int, R)
    return CoadjointTuckerMaxwellState2D(st.basis, Phi, Xi, C_orth, st.Λ,
        st.Ax, st.Ay, st.Ex_perp, st.Ey_perp; q = st.q)
end

Base.eltype(::Type{CoadjointTuckerMaxwellState2D{T}}) where {T} = T
Base.eltype(::CoadjointTuckerMaxwellState2D{T}) where {T} = T
Base.size(st::CoadjointTuckerMaxwellState2D) = (st.basis.Nx, st.basis.Ny, size(st.C, 3))

function Base.size(st::CoadjointTuckerMaxwellState2D, dim::Integer)
    dim < 1 && throw(BoundsError(size(st), dim))
    return dim == 1 ? st.basis.Nx :
           dim == 2 ? st.basis.Ny :
           dim == 3 ? size(st.C, 3) : 1
end

function _check_tucker_maxwell_shape_2d(
        st::CoadjointTuckerMaxwellState2D, context::AbstractString)
    return _check_tucker_maxwell_dims_2d(st.basis, st.Phi, st.Xi, st.C, st.Λ,
        st.Ax, st.Ay, st.Ex_perp, st.Ey_perp, context, "st.")
end

function _check_tucker_maxwell_state_finite(
        st::CoadjointTuckerMaxwellState2D{T}, context::AbstractString) where {T}
    all(isfinite, st.Phi) || throw(ArgumentError(
        "$context: st.Phi contains non-finite entries"))
    all(isfinite, st.Xi) || throw(ArgumentError(
        "$context: st.Xi contains non-finite entries"))
    all(isfinite, st.C) || throw(ArgumentError(
        "$context: st.C contains non-finite entries"))
    all(isfinite, st.Λ) || throw(ArgumentError(
        "$context: st.Λ contains non-finite entries"))
    all(>=(zero(T)), st.Λ) || throw(ArgumentError(
        "$context: st.Λ entries must be non-negative"))
    all(isfinite, st.Ax) || throw(ArgumentError(
        "$context: st.Ax contains non-finite entries"))
    all(isfinite, st.Ay) || throw(ArgumentError(
        "$context: st.Ay contains non-finite entries"))
    all(isfinite, st.Ex_perp) || throw(ArgumentError(
        "$context: st.Ex_perp contains non-finite entries"))
    all(isfinite, st.Ey_perp) || throw(ArgumentError(
        "$context: st.Ey_perp contains non-finite entries"))
    return nothing
end

@doc raw"""
    reconstruct_orbitals(st::CoadjointTuckerMaxwellState2D{T}) -> Array{Complex{T}, 3}

Reconstruct the full `Nx × Ny × R` orbital tensor
``U_{i, j, a} = \sum_{p=1}^{m_x} \sum_{q=1}^{m_y} C_{p, q, a} \Phi_{i, p} \Xi_{j, q}`` from the
coordinate-tensor Tucker Vlasov–Maxwell state `st`.

Throws `DimensionMismatch` or `ArgumentError` if any field of `st` has been rebound to
incompatible dimensions.
"""
function reconstruct_orbitals(
        st::CoadjointTuckerMaxwellState2D{T}) where {T <: Union{Float32, Float64}}
    _check_tucker_maxwell_shape_2d(st, "reconstruct_orbitals")
    Nx, Ny = st.basis.Nx, st.basis.Ny
    mx, my, R = size(st.C)
    T1 = reshape(st.Phi * reshape(st.C, mx, my * R), Nx, my, R)
    U = Array{Complex{T}, 3}(undef, Nx, Ny, R)
    XiT = transpose(st.Xi)
    for a in 1:R
        @views mul!(U[:, :, a], T1[:, :, a], XiT)
    end
    return U
end

# Fast O(N m^2 + m^4) Tucker density n(x, y) and Weyl currents (Jx, Jy) without reconstructing U.
function _tucker_maxwell_density_currents_2d(basis::CoadjointFourierBasis2D{T}, q::T,
        Phi::Matrix{Complex{T}}, Xi::Matrix{Complex{T}},
        C::Array{Complex{T}, 3}, Λ::Vector{T},
        Ax::Matrix{T}, Ay::Matrix{T}) where {T <: Union{Float32, Float64}}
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

    pPhi = fft(Phi, 1)
    pPhi .*= basis.vx
    ifft!(pPhi, 1)
    pXi = fft(Xi, 1)
    pXi .*= basis.vy
    ifft!(pXi, 1)

    Mx = Matrix{Complex{T}}(undef, Nx, mx * mx)
    Mx_p = Matrix{Complex{T}}(undef, Nx, mx * mx)
    @inbounds for pp in 1:mx, p in 1:mx

        col = p + (pp - 1) * mx
        for i in 1:Nx
            cph = conj(Phi[i, pp])
            Mx[i, col] = Phi[i, p] * cph
            Mx_p[i, col] = pPhi[i, p] * cph
        end
    end
    My = Matrix{Complex{T}}(undef, Ny, my * my)
    My_p = Matrix{Complex{T}}(undef, Ny, my * my)
    @inbounds for qq in 1:my, q_idx in 1:my

        col = q_idx + (qq - 1) * my
        for j in 1:Ny
            cxi = conj(Xi[j, qq])
            My[j, col] = Xi[j, q_idx] * cxi
            My_p[j, col] = pXi[j, q_idx] * cxi
        end
    end

    MyT = transpose(My)
    My_pT = transpose(My_p)
    if Nx * my * my <= Ny * mx * mx
        Tx = Mx * P_xy
        n_c = Tx * MyT
        jy_c = Tx * My_pT
        jx_c = (Mx_p * P_xy) * MyT
    else
        Ty = P_xy * MyT
        n_c = Mx * Ty
        jx_c = Mx_p * Ty
        jy_c = Mx * (P_xy * My_pT)
    end

    inv_hxhy = inv(basis.hx * basis.hy)
    n = Matrix{T}(undef, Nx, Ny)
    Jx = Matrix{T}(undef, Nx, Ny)
    Jy = Matrix{T}(undef, Nx, Ny)
    @inbounds for j in 1:Ny, i in 1:Nx

        nij = real(n_c[i, j]) * inv_hxhy
        n[i, j] = nij
        jx_can = q * (real(jx_c[i, j]) * inv_hxhy)
        jy_can = q * (real(jy_c[i, j]) * inv_hxhy)
        ax = Ax[i, j]
        ay = Ay[i, j]
        dia_x = (iszero(ax) || iszero(nij)) ? zero(T) : (q * q) * (ax * nij)
        dia_y = (iszero(ay) || iszero(nij)) ? zero(T) : (q * q) * (ay * nij)
        Jx[i, j] = jx_can - dia_x
        Jy[i, j] = jy_can - dia_y
    end
    return n, Jx, Jy
end

function _tucker_maxwell_poisson_2d(basis::CoadjointFourierBasis2D{T}, q::T,
        n::Matrix{T}) where {T <: Union{Float32, Float64}}
    Nx, Ny = basis.Nx, basis.Ny
    n_c = Matrix{Complex{T}}(undef, Nx, Ny)
    @inbounds for j in 1:Ny, i in 1:Nx

        n_c[i, j] = Complex{T}(n[i, j])
    end
    fft!(n_c)
    ϕ_hat = Matrix{Complex{T}}(undef, Nx, Ny)
    @inbounds for j in 1:Ny, i in 1:Nx

        ph = _scaled_mul_complex(q, basis.G_hat[i, j], n_c[i, j])
        ϕ_hat[i, j] = ph
        n_c[i, j] = ph
    end
    ifft!(n_c)
    ϕ = real.(n_c)
    return ϕ, ϕ_hat
end

@doc raw"""
    coadjoint_maxwell_fields(st::CoadjointTuckerMaxwellState2D{T})

Evaluate the 2D2V Coulomb-gauge electromagnetic fields, spatial density, and Weyl minimal-coupling
currents of the Tucker / MCTDH state `st` directly from `(Phi, Xi, C, Λ)` in ``O(N m^2 + m^4)``
without reconstructing `U`, returning `(; n, ϕ, Ex, Ey, Bz, Ax, Ay, Ex_perp, Ey_perp, Jx, Jy)`
where every field is a fresh `Matrix{T}` of size `(Nx, Ny)`:

  - `n`: spatial density ``n(x_i, y_j)``;
  - `ϕ`: zero-mean 2D periodic Poisson potential solving ``-\Delta \phi = q(n - \bar{n})``;
  - `Ex`, `Ey`: total electric field ``E = -\nabla \phi + E_\perp`` (using `basis.kx_d1`,
    `basis.ky_d1`);
  - `Bz`: scalar magnetic field ``B_z = \partial_x A_y - \partial_y A_x`` (using `basis.kx_d1`,
    `basis.ky_d1`);
  - `Ax`, `Ay`, `Ex_perp`, `Ey_perp`: independent copies of the state's Coulomb-gauge fields;
  - `Jx`, `Jy`: Weyl minimal-coupling currents
    ``J = q \operatorname{Re}\sum_a \Lambda_a U_a^* (p U_a) / (h_x h_y) - q^2 A n``.

Throws `DimensionMismatch` or `ArgumentError` if any mutable field of `st` has been rebound to an
incompatible shape. Unscaled plain-`T` contractions, FFTs, and derivative products can overflow or
underflow near `floatmax(T)` or `floatmin(T)`.
"""
function coadjoint_maxwell_fields(
        st::CoadjointTuckerMaxwellState2D{T}) where {T <: Union{Float32, Float64}}
    _check_tucker_maxwell_shape_2d(st, "coadjoint_maxwell_fields")
    basis = st.basis
    Nx, Ny = basis.Nx, basis.Ny
    n, Jx, Jy = _tucker_maxwell_density_currents_2d(
        basis, st.q, st.Phi, st.Xi, st.C, st.Λ, st.Ax, st.Ay)
    ϕ, ϕ_hat = _tucker_maxwell_poisson_2d(basis, st.q, n)

    Ex_l_hat = Matrix{Complex{T}}(undef, Nx, Ny)
    Ey_l_hat = Matrix{Complex{T}}(undef, Nx, Ny)
    kx_d1, ky_d1 = basis.kx_d1, basis.ky_d1
    @inbounds for j in 1:Ny
        kyj = ky_d1[j]
        for i in 1:Nx
            ph = ϕ_hat[i, j]
            kxi = kx_d1[i]
            Ex_l_hat[i, j] = Complex{T}(kxi * imag(ph), -kxi * real(ph))
            Ey_l_hat[i, j] = Complex{T}(kyj * imag(ph), -kyj * real(ph))
        end
    end
    ifft!(Ex_l_hat)
    ifft!(Ey_l_hat)
    Ex = Matrix{T}(undef, Nx, Ny)
    Ey = Matrix{T}(undef, Nx, Ny)
    @inbounds for j in 1:Ny, i in 1:Nx

        Ex[i, j] = real(Ex_l_hat[i, j]) + st.Ex_perp[i, j]
        Ey[i, j] = real(Ey_l_hat[i, j]) + st.Ey_perp[i, j]
    end

    Ahx = Matrix{Complex{T}}(st.Ax)
    Ahy = Matrix{Complex{T}}(st.Ay)
    fft!(Ahx)
    fft!(Ahy)
    @inbounds for j in 1:Ny
        kyj = ky_d1[j]
        for i in 1:Nx
            s = kx_d1[i] * Ahy[i, j] - kyj * Ahx[i, j]
            Ahx[i, j] = Complex{T}(-imag(s), real(s))
        end
    end
    ifft!(Ahx)
    Bz = real.(Ahx)

    return (; n, ϕ, Ex, Ey, Bz, Ax = copy(st.Ax), Ay = copy(st.Ay),
        Ex_perp = copy(st.Ex_perp), Ey_perp = copy(st.Ey_perp), Jx, Jy)
end

@doc raw"""
    coadjoint_maxwell_invariants(st::CoadjointTuckerMaxwellState2D{T})

Compute the exact 2D2V operator and electromagnetic invariants of the Tucker / MCTDH state `st`
directly from `(Phi, Xi, C, Λ)` in precision `T` without reconstructing `U`, returning a
`NamedTuple` with fields `mass`, `energy_kinetic`, `energy_E_long`, `energy_E_perp`, `energy_B`,
`energy`, `purity_casimir`, `cubic_casimir`, `gauss_error`, `div_A_error`, `div_E_perp_error`,
`orth_Phi`, `orth_Xi`, `orth_C`, and `max_orthonormality_error`, each of type `T`:

  - exact discrete Weyl minimal-coupling kinetic energy
    ``E_{\mathrm{kin}} = \frac{1}{2} \sum_a \Lambda_a \bigl(\|(p_x - q A_x) U_a\|_2^2 + \|(p_y - q A_y) U_a\|_2^2\bigr)``
    evaluated directly from the 1D kinetic contractions and fast Weyl currents `(Jx, Jy)`;
  - exact 2D periodic Poisson electrostatic energy
    `energy_E_long = T(0.5) * q * hx * hy * dot(n, ϕ)` (scaled via `frexp`/`ldexp` against
    subnormal/overflow loss) and transverse electric energy
    `energy_E_perp = T(0.5) * hx * hy * (sum(abs2, Ex_perp) + sum(abs2, Ey_perp))`;
  - Nyquist-consistent magnetic energy
    ``E_B = \frac{h_x h_y}{2 N_x N_y} \sum_{i,j} k_{i,j}^2 (|\hat{A}_{x,i,j}|^2 + |\hat{A}_{y,i,j}|^2)``
    using the full `basis.k2`, matching the exact quadratic form conserved by the electromagnetic
    rotation substep;
  - exact additivity `energy == energy_kinetic + energy_E_long + energy_E_perp + energy_B`;
  - scaled `purity_casimir = Tr((G_ov Λ)^2) / (8π^2 ħ^2)` and
    `cubic_casimir = Tr((G_ov Λ)^3) / (48π^4 ħ^4)` via `frexp`/`ldexp`;
  - discrete Gauss residual `gauss_error = max|-Δ ϕ - q (n - n_bar)|`, Coulomb-gauge divergence
    residuals `div_A_error`, `div_E_perp_error`, factor orthonormality residuals `orth_Phi`,
    `orth_Xi`, `orth_C`, and full orbital overlap error `max_orthonormality_error`.

Throws `DimensionMismatch` or `ArgumentError` if any mutable field of `st` has been rebound to an
incompatible shape. Unscaled plain-`T` contractions, FFTs, and field squares can overflow or
underflow near `floatmax(T)` or `floatmin(T)`.
"""
function coadjoint_maxwell_invariants(
        st::CoadjointTuckerMaxwellState2D{T}) where {T <: Union{Float32, Float64}}
    _check_tucker_maxwell_shape_2d(st, "coadjoint_maxwell_invariants")
    basis = st.basis
    Phi = st.Phi
    Xi = st.Xi
    C = st.C
    Λ = st.Λ
    q = st.q
    Nx, Ny = basis.Nx, basis.Ny
    mx, my, R = size(C)
    hxy = basis.hx * basis.hy
    invN = inv(T(Nx) * T(Ny))

    n, Jx, Jy = _tucker_maxwell_density_currents_2d(
        basis, q, Phi, Xi, C, Λ, st.Ax, st.Ay)
    ϕ, ϕ_hat = _tucker_maxwell_poisson_2d(basis, q, n)

    @inbounds for j in 1:Ny, i in 1:Nx

        ϕ_hat[i, j] = basis.k2[i, j] * ϕ_hat[i, j]
    end
    ifft!(ϕ_hat)

    mass = hxy * sum(n)
    n_bar = (mass / basis.Lx) / basis.Ly
    gauss_error = zero(T)
    @inbounds for j in 1:Ny, i in 1:Nx

        gauss_error = max(gauss_error, abs(real(ϕ_hat[i, j]) - q * (n[i, j] - n_bar)))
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
    e_kin0 = real(tr(G1_eff * T_Phi)) + real(tr(G2_eff * T_Xi))

    # Minimal-coupling shift: -q <p·A> + 1/2 q^2 <A^2> = -<A·J_Weyl> - 1/2 q^2 <A^2 n>.
    a2_n_sum = zero(T)
    @inbounds for j in 1:Ny, i in 1:Nx

        ax = st.Ax[i, j]
        ay = st.Ay[i, j]
        a2 = ax * ax + ay * ay
        if !iszero(a2)
            a2_n_sum += a2 * n[i, j]
        end
    end
    e_a2 = iszero(a2_n_sum) ? zero(T) : (T(0.5) * hxy) * ((q * q) * a2_n_sum)
    e_mc_shift = -hxy * (dot(st.Ax, Jx) + dot(st.Ay, Jy)) - e_a2
    energy_kinetic = e_kin0 + e_mc_shift

    dnϕ = dot(n, ϕ)
    q_hxy = T(0.5) * (q * hxy)
    el = (isfinite(q_hxy) && abs(q_hxy) >= floatmin(T)) ? q_hxy * dnϕ :
         _exact_half_mul3(q, hxy, dnϕ)
    energy_E_long = isfinite(el) ? el : _exact_half_mul3(q, hxy, dnϕ)
    energy_E_perp = T(0.5) * hxy * (sum(abs2, st.Ex_perp) + sum(abs2, st.Ey_perp))

    Ahx = Matrix{Complex{T}}(st.Ax)
    Ahy = Matrix{Complex{T}}(st.Ay)
    fft!(Ahx)
    fft!(Ahy)
    eb_sum = zero(T)
    k2 = basis.k2
    @inbounds for j in 1:Ny, i in 1:Nx

        eb_sum += k2[i, j] * (abs2(Ahx[i, j]) + abs2(Ahy[i, j]))
    end
    energy_B = (T(0.5) * (hxy * invN)) * eb_sum
    energy = energy_kinetic + energy_E_long + energy_E_perp + energy_B

    G_ov = Matrix{Complex{T}}(adjoint(C_mat) * reshape(C_tilde, mx * my, R))
    purity_casimir, cubic_casimir = _casimirs_2d(G_ov, Λ, basis.hbar)
    max_orthonormality_error = _max_gram_error(G_ov)
    div_A_error = _div_2d_max(basis, st.Ax, st.Ay)
    div_E_perp_error = _div_2d_max(basis, st.Ex_perp, st.Ey_perp)

    return (; mass, energy_kinetic, energy_E_long, energy_E_perp, energy_B, energy,
        purity_casimir, cubic_casimir, gauss_error, div_A_error, div_E_perp_error,
        orth_Phi, orth_Xi, orth_C, max_orthonormality_error)
end

function _tucker_maxwell_plasma_freq2(
        st::CoadjointTuckerMaxwellState2D{T}) where {T <: Union{Float32, Float64}}
    mass_Λ = zero(T)
    @inbounds for lc in st.Λ
        mass_Λ += lc
    end
    iszero(mass_Λ) && return zero(T)
    isfinite(mass_Λ) || throw(ErrorException(
        "coadjoint_maxwell_step!: 2D Tucker plasma frequency squared overflowed in $T"))
    m_q, e_q = frexp(abs(st.q))
    m_m, e_m = frexp(mass_Λ)
    m_lx, e_lx = frexp(st.basis.Lx)
    m_ly, e_ly = frexp(st.basis.Ly)
    ωp2 = ldexp(((m_q * m_q) * m_m) / (m_lx * m_ly), 2 * e_q + e_m - e_lx - e_ly)
    isfinite(ωp2) || throw(ErrorException(
        "coadjoint_maxwell_step!: 2D Tucker plasma frequency squared overflowed in $T"))
    return ωp2
end

# Exact 2D electromagnetic + diamagnetic plasma rotation H_EM^dia(τ) using full basis.k2.
function _tucker_maxwell_step_EM!(st::CoadjointTuckerMaxwellState2D{T},
        τ_sub::T, ωp2::T, diamagnetic::Bool) where {T <: Union{Float32, Float64}}
    basis = st.basis
    Nx, Ny = basis.Nx, basis.Ny
    Ahx = Matrix{Complex{T}}(st.Ax)
    Ahy = Matrix{Complex{T}}(st.Ay)
    Ehx = Matrix{Complex{T}}(st.Ex_perp)
    Ehy = Matrix{Complex{T}}(st.Ey_perp)
    fft!(Ahx)
    fft!(Ahy)
    fft!(Ehx)
    fft!(Ehy)

    ωp2_use = diamagnetic ? ωp2 : zero(T)
    ωp_use = sqrt(ωp2_use)
    k2 = basis.k2
    @inbounds for j in 1:Ny, i in 1:Nx

        k2_ij = k2[i, j]
        ω2 = k2_ij + ωp2_use
        ax0 = Ahx[i, j]
        ay0 = Ahy[i, j]
        ex0 = Ehx[i, j]
        ey0 = Ehy[i, j]
        if iszero(ω2)
            Ahx[i, j] = ax0 - τ_sub * ex0
            Ahy[i, j] = ay0 - τ_sub * ey0
        else
            ω = isfinite(ω2) ? sqrt(ω2) : hypot(sqrt(k2_ij), ωp_use)
            θ = ω * τ_sub
            isfinite(θ) || throw(ErrorException(
                "coadjoint_maxwell_step!: 2D Tucker EM phase overflowed in $T"))
            s, c = sincos(θ)
            s_div_ω = s / ω
            ω_s = ω * s
            Ahx[i, j] = c * ax0 - s_div_ω * ex0
            Ehx[i, j] = ω_s * ax0 + c * ex0
            Ahy[i, j] = c * ay0 - s_div_ω * ey0
            Ehy[i, j] = ω_s * ay0 + c * ey0
        end
    end

    ifft!(Ahx)
    ifft!(Ahy)
    ifft!(Ehx)
    ifft!(Ehy)
    @inbounds for j in 1:Ny, i in 1:Nx

        ax_new = real(Ahx[i, j])
        ay_new = real(Ahy[i, j])
        ex_new = real(Ehx[i, j])
        ey_new = real(Ehy[i, j])
        (isfinite(ax_new) && isfinite(ay_new) && isfinite(ex_new) && isfinite(ey_new)) ||
            throw(ErrorException(
                "coadjoint_maxwell_step!: 2D Tucker EM update overflowed in $T"))
        st.Ax[i, j] = ax_new
        st.Ay[i, j] = ay_new
        st.Ex_perp[i, j] = ex_new
        st.Ey_perp[i, j] = ey_new
    end
    return nothing
end

# Sum-of-products 1D Hermitian representation of
#   H_int = q ϕ + (q^2 / 2)(Ax^2 + Ay^2) - (q / 2){p_x, Ax} - (q / 2){p_y, Ay}.
# kind == 0: pointwise u(x) ⊗ v(y); kind == 1: {p_x, u(x)} ⊗ v(y); kind == 2: u(x) ⊗ {p_y, v(y)}.
struct _SOPInteraction2D{T <: Union{Float32, Float64}}
    σ::Vector{T}
    U_x::Vector{Vector{T}}
    V_y::Vector{Vector{T}}
    kind::Vector{Int8}
end

function _tucker_vm_build_sop(basis::CoadjointFourierBasis2D{T}, q::T,
        ϕ::Matrix{T}, Ax::Matrix{T}, Ay::Matrix{T},
        svd_rtol::T) where {T <: Union{Float32, Float64}}
    Nx, Ny = basis.Nx, basis.Ny
    V_eff = Matrix{T}(undef, Nx, Ny)
    @inbounds for j in 1:Ny, i in 1:Nx

        ax = Ax[i, j]
        ay = Ay[i, j]
        a2 = ax * ax + ay * ay
        v = q * ϕ[i, j]
        if !iszero(a2)
            v += (T(0.5) * q) * (q * a2)
        end
        V_eff[i, j] = v
    end
    all(isfinite, V_eff) || throw(ErrorException(
        "coadjoint_maxwell_step!: 2D Tucker effective potential overflowed in $T"))

    σ_v, U_v, V_v = _tucker_svd_potential(V_eff, svd_rtol)
    σ_x, U_x, V_x = _tucker_svd_potential(Ax, svd_rtol)
    σ_y, U_y, V_y = _tucker_svd_potential(Ay, svd_rtol)

    n_v = length(σ_v)
    n_x = length(σ_x)
    n_y = length(σ_y)
    n_tot = n_v + n_x + n_y
    σ_all = Vector{T}(undef, n_tot)
    Ux_all = Vector{Vector{T}}(undef, n_tot)
    Vy_all = Vector{Vector{T}}(undef, n_tot)
    kind_all = Vector{Int8}(undef, n_tot)

    neg_half_q = -T(0.5) * q
    pos = 0
    for s in 1:n_v
        pos += 1
        σ_all[pos] = σ_v[s]
        Ux_all[pos] = Vector{T}(@view U_v[:, s])
        Vy_all[pos] = Vector{T}(@view V_v[:, s])
        kind_all[pos] = Int8(0)
    end
    for s in 1:n_x
        pos += 1
        c = neg_half_q * σ_x[s]
        isfinite(c) || throw(ErrorException(
            "coadjoint_maxwell_step!: 2D Tucker SOP x-momentum coefficient overflowed in $T"))
        σ_all[pos] = c
        Ux_all[pos] = Vector{T}(@view U_x[:, s])
        Vy_all[pos] = Vector{T}(@view V_x[:, s])
        kind_all[pos] = Int8(1)
    end
    for s in 1:n_y
        pos += 1
        c = neg_half_q * σ_y[s]
        isfinite(c) || throw(ErrorException(
            "coadjoint_maxwell_step!: 2D Tucker SOP y-momentum coefficient overflowed in $T"))
        σ_all[pos] = c
        Ux_all[pos] = Vector{T}(@view U_y[:, s])
        Vy_all[pos] = Vector{T}(@view V_y[:, s])
        kind_all[pos] = Int8(2)
    end
    return _SOPInteraction2D{T}(σ_all, Ux_all, Vy_all, kind_all)
end

function _tucker_vm_apply_h1(basis::CoadjointFourierBasis2D{T},
        sop::_SOPInteraction2D{T}, s::Int,
        X::Matrix{Complex{T}}) where {T <: Union{Float32, Float64}}
    u = sop.U_x[s]
    if sop.kind[s] == Int8(1)
        pX = fft(X, 1)
        pX .*= basis.vx
        ifft!(pX, 1)
        puX = u .* X
        fft!(puX, 1)
        puX .*= basis.vx
        ifft!(puX, 1)
        puX .+= u .* pX
        return puX
    else
        return u .* X
    end
end

function _tucker_vm_apply_h2(basis::CoadjointFourierBasis2D{T},
        sop::_SOPInteraction2D{T}, s::Int,
        Y::Matrix{Complex{T}}) where {T <: Union{Float32, Float64}}
    v = sop.V_y[s]
    if sop.kind[s] == Int8(2)
        pY = fft(Y, 1)
        pY .*= basis.vy
        ifft!(pY, 1)
        pvY = v .* Y
        fft!(pvY, 1)
        pvY .*= basis.vy
        ifft!(pvY, 1)
        pvY .+= v .* pY
        return pvY
    else
        return v .* Y
    end
end

function _tucker_vm_project_h1(basis::CoadjointFourierBasis2D{T},
        Phi::Matrix{Complex{T}},
        sop::_SOPInteraction2D{T}) where {T <: Union{Float32, Float64}}
    n_terms = length(sop.σ)
    H1 = Vector{Matrix{Complex{T}}}(undef, n_terms)
    for s in 1:n_terms
        h = adjoint(Phi) * _tucker_vm_apply_h1(basis, sop, s, Phi)
        H1[s] = T(0.5) .* (h .+ adjoint(h))
    end
    return H1
end

function _tucker_vm_project_h2(basis::CoadjointFourierBasis2D{T},
        Xi::Matrix{Complex{T}},
        sop::_SOPInteraction2D{T}) where {T <: Union{Float32, Float64}}
    n_terms = length(sop.σ)
    H2 = Vector{Matrix{Complex{T}}}(undef, n_terms)
    for s in 1:n_terms
        h = adjoint(Xi) * _tucker_vm_apply_h2(basis, sop, s, Xi)
        H2[s] = T(0.5) .* (h .+ adjoint(h))
    end
    return H2
end

function _tucker_vm_df_generators(basis::CoadjointFourierBasis2D{T},
        Phi::Matrix{Complex{T}}, Xi::Matrix{Complex{T}},
        C::Array{Complex{T}, 3}, Λ::Vector{T}, sop::_SOPInteraction2D{T},
        reg_eps::T, adapt_spf::Bool) where {T <: Union{Float32, Float64}}
    Nx, mx = size(Phi)
    Ny, my = size(Xi)
    R = size(C, 3)
    n_terms = length(sop.σ)
    Z_Phi = zeros(Complex{T}, Nx, mx)
    Z_Xi = zeros(Complex{T}, Ny, my)
    if n_terms == 0
        return Matrix{Complex{T}}[], Matrix{Complex{T}}[], Z_Phi, Z_Xi
    end

    H1_Phi = Vector{Matrix{Complex{T}}}(undef, n_terms)
    H2_Xi = Vector{Matrix{Complex{T}}}(undef, n_terms)
    H1 = Vector{Matrix{Complex{T}}}(undef, n_terms)
    H2 = Vector{Matrix{Complex{T}}}(undef, n_terms)
    for s in 1:n_terms
        h1p = _tucker_vm_apply_h1(basis, sop, s, Phi)
        h2x = _tucker_vm_apply_h2(basis, sop, s, Xi)
        H1_Phi[s] = h1p
        H2_Xi[s] = h2x
        p1 = adjoint(Phi) * h1p
        p2 = adjoint(Xi) * h2x
        H1[s] = T(0.5) .* (p1 .+ adjoint(p1))
        H2[s] = T(0.5) .* (p2 .+ adjoint(p2))
    end

    if !adapt_spf
        return H1, H2, Z_Phi, Z_Xi
    end

    max_Λ = maximum(Λ; init = zero(T))
    iszero(max_Λ) && return H1, H2, Z_Phi, Z_Xi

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
    for s in 1:n_terms
        fill!(M1_s, zero(Complex{T}))
        fill!(M2_s, zero(Complex{T}))
        H2T = transpose(H2[s])
        H1T = transpose(H1[s])
        for a in 1:R
            wa = Λ[a] / max_Λ
            iszero(wa) && continue
            Ca = @view C[:, :, a]
            M1_s .+= wa .* (Ca * H2T * adjoint(Ca))
            M2_s .+= wa .* (transpose(Ca) * H1T * conj(Ca))
        end
        MF1 .+= sop.σ[s] .* (H1_Phi[s] * M1_s)
        MF2 .+= sop.σ[s] .* (H2_Xi[s] * M2_s)
    end

    neg_im = Complex{T}(zero(T), -one(T))
    hbar = basis.hbar
    Z_Phi .= neg_im .* (((MF1 .- Phi * (adjoint(Phi) * MF1)) * G1_inv) ./ hbar)
    Z_Xi .= neg_im .* (((MF2 .- Xi * (adjoint(Xi) * MF2)) * G2_inv) ./ hbar)
    (all(isfinite, Z_Phi) && all(isfinite, Z_Xi)) || throw(ErrorException(
        "coadjoint_maxwell_step!: 2D Tucker Dirac-Frenkel SPF generators overflowed in $T"))
    return H1, H2, Z_Phi, Z_Xi
end

function _tucker_maxwell_apply_current!(st::CoadjointTuckerMaxwellState2D{T},
        Jx_mid::Matrix{T}, Jy_mid::Matrix{T}, τ::T, ωp2::T,
        diamagnetic::Bool) where {T <: Union{Float32, Float64}}
    basis = st.basis
    Nx, Ny = basis.Nx, basis.Ny
    τ_ωp2 = diamagnetic ? τ * ωp2 : zero(T)
    isfinite(τ_ωp2) || throw(ErrorException(
        "coadjoint_maxwell_step!: 2D Tucker diamagnetic shift overflowed in $T"))
    dQx = Matrix{T}(undef, Nx, Ny)
    dQy = Matrix{T}(undef, Nx, Ny)
    @inbounds for j in 1:Ny, i in 1:Nx

        qx = τ * Jx_mid[i, j]
        qy = τ * Jy_mid[i, j]
        if diamagnetic
            qx += τ_ωp2 * st.Ax[i, j]
            qy += τ_ωp2 * st.Ay[i, j]
        end
        (isfinite(qx) && isfinite(qy)) || throw(ErrorException(
            "coadjoint_maxwell_step!: 2D Tucker current increment overflowed in $T"))
        dQx[i, j] = qx
        dQy[i, j] = qy
    end
    dEx, dEy = _leray_project_2d(basis, dQx, dQy)
    @inbounds for j in 1:Ny, i in 1:Nx

        ex_new = st.Ex_perp[i, j] - dEx[i, j]
        ey_new = st.Ey_perp[i, j] - dEy[i, j]
        (isfinite(ex_new) && isfinite(ey_new)) || throw(ErrorException(
            "coadjoint_maxwell_step!: 2D Tucker E_perp update overflowed in $T"))
        st.Ex_perp[i, j] = ex_new
        st.Ey_perp[i, j] = ey_new
    end
    return nothing
end

function _tucker_maxwell_eval_phi_J(st::CoadjointTuckerMaxwellState2D{T},
        Phi::Matrix{Complex{T}}, Xi::Matrix{Complex{T}},
        C::Array{Complex{T}, 3}) where {T <: Union{Float32, Float64}}
    n, Jx, Jy = _tucker_maxwell_density_currents_2d(
        st.basis, st.q, Phi, Xi, C, st.Λ, st.Ax, st.Ay)
    (all(isfinite, n) && all(isfinite, Jx) && all(isfinite, Jy)) || throw(ErrorException(
        "coadjoint_maxwell_step!: 2D Tucker density or current overflowed in $T"))
    ϕ, _ = _tucker_maxwell_poisson_2d(st.basis, st.q, n)
    all(isfinite, ϕ) || throw(ErrorException(
        "coadjoint_maxwell_step!: 2D Tucker electrostatic potential overflowed in $T"))
    return ϕ, Jx, Jy
end

function _tucker_maxwell_step_int_df!(st::CoadjointTuckerMaxwellState2D{T},
        method::CoadjointTuckerSplitting, τ::T, ωp2::T, diamagnetic::Bool,
        reg_eps::T, svd_rtol::T) where {T <: Union{Float32, Float64}}
    basis = st.basis
    Phi0 = copy(st.Phi)
    Xi0 = copy(st.Xi)
    C0 = copy(st.C)

    Phi_mid = copy(Phi0)
    Xi_mid = copy(Xi0)
    C_mid = copy(C0)
    ϕ_frozen, Jx_frozen, Jy_frozen = _tucker_maxwell_eval_phi_J(st, Phi0, Xi0, C0)
    Jx_mid, Jy_mid = Jx_frozen, Jy_frozen
    half_τ = T(0.5) * τ

    sop = _SOPInteraction2D{T}(T[], Vector{T}[], Vector{T}[], Int8[])
    H1 = Matrix{Complex{T}}[]
    H2 = Matrix{Complex{T}}[]
    Z_Phi = zeros(Complex{T}, size(Phi0))
    Z_Xi = zeros(Complex{T}, size(Xi0))

    for iter in 1:(method.n_iter)
        ϕ_use = if iter == 1 || !method.self_consistent
            ϕ_frozen
        else
            first(_tucker_maxwell_eval_phi_J(st, Phi_mid, Xi_mid, C_mid))
        end
        sop = _tucker_vm_build_sop(basis, st.q, ϕ_use, st.Ax, st.Ay, svd_rtol)
        H1, H2, Z_Phi, Z_Xi = _tucker_vm_df_generators(
            basis, Phi_mid, Xi_mid, C_mid, st.Λ, sop, reg_eps, method.adapt_spf)
        if iter < method.n_iter || method.self_consistent
            if method.adapt_spf
                Phi_mid = _tucker_stiefel_geodesic(Phi0, Z_Phi, half_τ)
                Xi_mid = _tucker_stiefel_geodesic(Xi0, Z_Xi, half_τ)
            end
            C_mid = _tucker_evolve_core_exact(C0, half_τ, basis.hbar, sop.σ, H1, H2)
        end
    end

    if method.adapt_spf
        copyto!(st.Phi, _tucker_stiefel_geodesic(Phi0, Z_Phi, τ))
        copyto!(st.Xi, _tucker_stiefel_geodesic(Xi0, Z_Xi, τ))
    end
    copyto!(st.C, _tucker_evolve_core_exact(C0, τ, basis.hbar, sop.σ, H1, H2))

    if method.self_consistent
        _, Jx_mid, Jy_mid = _tucker_maxwell_eval_phi_J(st, Phi_mid, Xi_mid, C_mid)
    end
    _tucker_maxwell_apply_current!(st, Jx_mid, Jy_mid, τ, ωp2, diamagnetic)
    return nothing
end

function _tucker_vm_ksl_mode_B(V_mat::Matrix{Complex{T}},
        H_other::Vector{Matrix{Complex{T}}}, m_other::Int, R::Int,
        r_mode::Int) where {T <: Union{Float32, Float64}}
    n_terms = length(H_other)
    V_mat_2d = reshape(V_mat, m_other, R * r_mode)
    B = Vector{Matrix{Complex{T}}}(undef, n_terms)
    for s in 1:n_terms
        Q_s = reshape(transpose(H_other[s]) * V_mat_2d, m_other * R, r_mode)
        Bs = adjoint(V_mat) * Q_s
        B[s] = T(0.5) .* (Bs .+ adjoint(Bs))
    end
    return B
end

function _tucker_vm_op_norms(basis::CoadjointFourierBasis2D{T},
        sop::_SOPInteraction2D{T}) where {T <: Union{Float32, Float64}}
    n_terms = length(sop.σ)
    vmax_x = maximum(abs, basis.vx; init = zero(T))
    vmax_y = maximum(abs, basis.vy; init = zero(T))
    norms_1 = Vector{T}(undef, n_terms)
    norms_2 = Vector{T}(undef, n_terms)
    @inbounds for s in 1:n_terms
        umax = maximum(abs, sop.U_x[s]; init = zero(T))
        vmax = maximum(abs, sop.V_y[s]; init = zero(T))
        k = sop.kind[s]
        n1 = k == Int8(1) ? (T(2) * vmax_x) * umax : umax
        n2 = k == Int8(2) ? (T(2) * vmax_y) * vmax : vmax
        (isfinite(n1) && isfinite(n2)) || throw(ErrorException(
            "coadjoint_maxwell_step!: 2D Tucker KSL operator norm overflowed in $T"))
        norms_1[s] = n1
        norms_2[s] = n2
    end
    return norms_1, norms_2
end

function _tucker_vm_ksl_mode1_forward!(basis::CoadjointFourierBasis2D{T},
        Phi::Matrix{Complex{T}}, Xi::Matrix{Complex{T}},
        W_mat::Matrix{Complex{T}}, τ::T, sop::_SOPInteraction2D{T},
        norms_1::Vector{T}, mx::Int, my::Int, R::Int) where {T <: Union{Float32, Float64}}
    Nx = size(Phi, 1)
    F = qr(Matrix{Complex{T}}(adjoint(W_mat)))
    V_m = Matrix{Complex{T}}(F.Q)
    R_m = Matrix{Complex{T}}(adjoint(F.R))
    r_m = size(V_m, 2)
    H_other = _tucker_vm_project_h2(basis, Xi, sop)
    B_m = _tucker_vm_ksl_mode_B(V_m, H_other, my, R, r_m)
    K_m = _tucker_evolve_sylvester_gl4(Phi * R_m, τ, basis.hbar, sop.σ,
        (s, X) -> _tucker_vm_apply_h1(basis, sop, s, X), norms_1, B_m, one(T))
    F_K = qr(K_m)
    Phi .= r_m == mx ? Matrix{Complex{T}}(F_K.Q) :
           Matrix{Complex{T}}(F_K.Q * Matrix{Complex{T}}(I, Nx, mx))
    R_full = zeros(Complex{T}, mx, r_m)
    R_full[1:r_m, :] .= Matrix{Complex{T}}(F_K.R)
    H_self = _tucker_vm_project_h1(basis, Phi, sop)
    R_tilde = _tucker_evolve_sylvester_gl4(
        R_full, τ, basis.hbar, sop.σ, (s, X) -> H_self[s] * X, norms_1, B_m, -one(T))
    return R_tilde * adjoint(V_m)
end

function _tucker_vm_ksl_mode2_forward!(basis::CoadjointFourierBasis2D{T},
        Xi::Matrix{Complex{T}}, Phi::Matrix{Complex{T}},
        W_mat::Matrix{Complex{T}}, τ::T, sop::_SOPInteraction2D{T},
        norms_2::Vector{T}, my::Int, mx::Int, R::Int) where {T <: Union{Float32, Float64}}
    Ny = size(Xi, 1)
    F = qr(Matrix{Complex{T}}(adjoint(W_mat)))
    V_m = Matrix{Complex{T}}(F.Q)
    R_m = Matrix{Complex{T}}(adjoint(F.R))
    r_m = size(V_m, 2)
    H_other = _tucker_vm_project_h1(basis, Phi, sop)
    B_m = _tucker_vm_ksl_mode_B(V_m, H_other, mx, R, r_m)
    K_m = _tucker_evolve_sylvester_gl4(Xi * R_m, τ, basis.hbar, sop.σ,
        (s, X) -> _tucker_vm_apply_h2(basis, sop, s, X), norms_2, B_m, one(T))
    F_K = qr(K_m)
    Xi .= r_m == my ? Matrix{Complex{T}}(F_K.Q) :
          Matrix{Complex{T}}(F_K.Q * Matrix{Complex{T}}(I, Ny, my))
    R_full = zeros(Complex{T}, my, r_m)
    R_full[1:r_m, :] .= Matrix{Complex{T}}(F_K.R)
    H_self = _tucker_vm_project_h2(basis, Xi, sop)
    R_tilde = _tucker_evolve_sylvester_gl4(
        R_full, τ, basis.hbar, sop.σ, (s, X) -> H_self[s] * X, norms_2, B_m, -one(T))
    return R_tilde * adjoint(V_m)
end

function _tucker_vm_ksl_mode1_adjoint!(basis::CoadjointFourierBasis2D{T},
        Phi::Matrix{Complex{T}}, Xi::Matrix{Complex{T}},
        W_mat::Matrix{Complex{T}}, τ::T, sop::_SOPInteraction2D{T},
        norms_1::Vector{T}, mx::Int, my::Int, R::Int) where {T <: Union{Float32, Float64}}
    Nx = size(Phi, 1)
    F = qr(Matrix{Complex{T}}(adjoint(W_mat)))
    V_m = Matrix{Complex{T}}(F.Q)
    R_m = Matrix{Complex{T}}(adjoint(F.R))
    r_m = size(V_m, 2)
    H_other = _tucker_vm_project_h2(basis, Xi, sop)
    B_m = _tucker_vm_ksl_mode_B(V_m, H_other, my, R, r_m)
    H_self = _tucker_vm_project_h1(basis, Phi, sop)
    R_back = _tucker_evolve_sylvester_gl4(
        R_m, τ, basis.hbar, sop.σ, (s, X) -> H_self[s] * X, norms_1, B_m, -one(T))
    K_m = _tucker_evolve_sylvester_gl4(Phi * R_back, τ, basis.hbar, sop.σ,
        (s, X) -> _tucker_vm_apply_h1(basis, sop, s, X), norms_1, B_m, one(T))
    F_K = qr(K_m)
    Phi .= r_m == mx ? Matrix{Complex{T}}(F_K.Q) :
           Matrix{Complex{T}}(F_K.Q * Matrix{Complex{T}}(I, Nx, mx))
    W_new = zeros(Complex{T}, mx, my * R)
    W_new[1:r_m, :] .= Matrix{Complex{T}}(F_K.R) * adjoint(V_m)
    return W_new
end

function _tucker_vm_ksl_mode2_adjoint!(basis::CoadjointFourierBasis2D{T},
        Xi::Matrix{Complex{T}}, Phi::Matrix{Complex{T}},
        W_mat::Matrix{Complex{T}}, τ::T, sop::_SOPInteraction2D{T},
        norms_2::Vector{T}, my::Int, mx::Int, R::Int) where {T <: Union{Float32, Float64}}
    Ny = size(Xi, 1)
    F = qr(Matrix{Complex{T}}(adjoint(W_mat)))
    V_m = Matrix{Complex{T}}(F.Q)
    R_m = Matrix{Complex{T}}(adjoint(F.R))
    r_m = size(V_m, 2)
    H_other = _tucker_vm_project_h1(basis, Phi, sop)
    B_m = _tucker_vm_ksl_mode_B(V_m, H_other, mx, R, r_m)
    H_self = _tucker_vm_project_h2(basis, Xi, sop)
    R_back = _tucker_evolve_sylvester_gl4(
        R_m, τ, basis.hbar, sop.σ, (s, X) -> H_self[s] * X, norms_2, B_m, -one(T))
    K_m = _tucker_evolve_sylvester_gl4(Xi * R_back, τ, basis.hbar, sop.σ,
        (s, X) -> _tucker_vm_apply_h2(basis, sop, s, X), norms_2, B_m, one(T))
    F_K = qr(K_m)
    Xi .= r_m == my ? Matrix{Complex{T}}(F_K.Q) :
          Matrix{Complex{T}}(F_K.Q * Matrix{Complex{T}}(I, Ny, my))
    W_new = zeros(Complex{T}, my, mx * R)
    W_new[1:r_m, :] .= Matrix{Complex{T}}(F_K.R) * adjoint(V_m)
    return W_new
end

function _tucker_vm_ksl_sweep!(basis::CoadjointFourierBasis2D{T},
        Phi::Matrix{Complex{T}}, Xi::Matrix{Complex{T}},
        W::Array{Complex{T}, 3}, τ::T, sop::_SOPInteraction2D{T},
        adjoint_order::Bool) where {T <: Union{Float32, Float64}}
    isempty(sop.σ) && return nothing
    mx = size(Phi, 2)
    my = size(Xi, 2)
    R = size(W, 3)
    norms_1, norms_2 = _tucker_vm_op_norms(basis, sop)
    if !adjoint_order
        W1_new = _tucker_vm_ksl_mode1_forward!(
            basis, Phi, Xi, reshape(W, mx, my * R), τ, sop, norms_1, mx, my, R)
        copyto!(W, reshape(W1_new, mx, my, R))
        W2_new = _tucker_vm_ksl_mode2_forward!(basis, Xi, Phi,
            reshape(permutedims(W, (2, 1, 3)), my, mx * R), τ, sop, norms_2, my, mx, R)
        copyto!(W, permutedims(reshape(W2_new, my, mx, R), (2, 1, 3)))
        H1 = _tucker_vm_project_h1(basis, Phi, sop)
        H2 = _tucker_vm_project_h2(basis, Xi, sop)
        copyto!(W, _tucker_evolve_core_exact(W, τ, basis.hbar, sop.σ, H1, H2))
    else
        H1 = _tucker_vm_project_h1(basis, Phi, sop)
        H2 = _tucker_vm_project_h2(basis, Xi, sop)
        copyto!(W, _tucker_evolve_core_exact(W, τ, basis.hbar, sop.σ, H1, H2))
        W2_new = _tucker_vm_ksl_mode2_adjoint!(basis, Xi, Phi,
            reshape(permutedims(W, (2, 1, 3)), my, mx * R), τ, sop, norms_2, my, mx, R)
        copyto!(W, permutedims(reshape(W2_new, my, mx, R), (2, 1, 3)))
        W1_new = _tucker_vm_ksl_mode1_adjoint!(
            basis, Phi, Xi, reshape(W, mx, my * R), τ, sop, norms_1, mx, my, R)
        copyto!(W, reshape(W1_new, mx, my, R))
    end
    return nothing
end

function _tucker_vm_evolve_passive_slices(basis::CoadjointFourierBasis2D{T},
        Phi_new::Matrix{Complex{T}}, Xi_new::Matrix{Complex{T}},
        Phi_old::Matrix{Complex{T}}, Xi_old::Matrix{Complex{T}},
        C_pass::Array{Complex{T}, 3}, τ::T,
        sop::_SOPInteraction2D{T}) where {T <: Union{Float32, Float64}}
    mx, my, R_pass = size(C_pass)
    P_x = adjoint(Phi_new) * Phi_old
    P_yT = transpose(adjoint(Xi_new) * Xi_old)
    C_proj = Array{Complex{T}, 3}(undef, mx, my, R_pass)
    for k in 1:R_pass
        @views mul!(C_proj[:, :, k], P_x * C_pass[:, :, k], P_yT)
    end
    isempty(sop.σ) && return C_proj
    H1 = _tucker_vm_project_h1(basis, Phi_new, sop)
    H2 = _tucker_vm_project_h2(basis, Xi_new, sop)
    return _tucker_evolve_core_exact(C_proj, τ, basis.hbar, sop.σ, H1, H2)
end

function _tucker_maxwell_step_int_ksl!(st::CoadjointTuckerMaxwellState2D{T},
        method::CoadjointTuckerSplitting, τ::T, ωp2::T, diamagnetic::Bool,
        svd_rtol::T) where {T <: Union{Float32, Float64}}
    basis = st.basis
    mx, my, R = size(st.C)
    half_τ = T(0.5) * τ
    ϕ0, Jx0, Jy0 = _tucker_maxwell_eval_phi_J(st, st.Phi, st.Xi, st.C)
    sop0 = _tucker_vm_build_sop(basis, st.q, ϕ0, st.Ax, st.Ay, svd_rtol)

    if !method.adapt_spf
        Jx_mid, Jy_mid = Jx0, Jy0
        if !isempty(sop0.σ)
            H1 = _tucker_vm_project_h1(basis, st.Phi, sop0)
            H2 = _tucker_vm_project_h2(basis, st.Xi, sop0)
            C_mid = _tucker_evolve_core_exact(st.C, half_τ, basis.hbar, sop0.σ, H1, H2)
            if method.self_consistent
                ϕ_mid, Jx_m, Jy_m = _tucker_maxwell_eval_phi_J(st, st.Phi, st.Xi, C_mid)
                Jx_mid, Jy_mid = Jx_m, Jy_m
                sop_mid = _tucker_vm_build_sop(basis, st.q, ϕ_mid, st.Ax, st.Ay, svd_rtol)
                if !isempty(sop_mid.σ)
                    H1_m = _tucker_vm_project_h1(basis, st.Phi, sop_mid)
                    H2_m = _tucker_vm_project_h2(basis, st.Xi, sop_mid)
                    copyto!(st.C, _tucker_evolve_core_exact(
                        C_mid, half_τ, basis.hbar, sop_mid.σ, H1_m, H2_m))
                else
                    copyto!(st.C, C_mid)
                end
            else
                copyto!(st.C, _tucker_evolve_core_exact(
                    C_mid, half_τ, basis.hbar, sop0.σ, H1, H2))
            end
        end
        _tucker_maxwell_apply_current!(st, Jx_mid, Jy_mid, τ, ωp2, diamagnetic)
        return nothing
    end

    max_Λ = maximum(st.Λ; init = zero(T))
    if iszero(max_Λ)
        if !isempty(sop0.σ)
            H1 = _tucker_vm_project_h1(basis, st.Phi, sop0)
            H2 = _tucker_vm_project_h2(basis, st.Xi, sop0)
            copyto!(st.C, _tucker_evolve_core_exact(st.C, τ, basis.hbar, sop0.σ, H1, H2))
        end
        _tucker_maxwell_apply_current!(st, Jx0, Jy0, τ, ωp2, diamagnetic)
        return nothing
    end

    weight_tol = sqrt(eps(T))
    pos_idx = Int[]
    passive_idx = Int[]
    sqrt_w = T[]
    for a in 1:R
        sa = sqrt(st.Λ[a] / max_Λ)
        if sa > weight_tol
            push!(pos_idx, a)
            push!(sqrt_w, sa)
        else
            push!(passive_idx, a)
        end
    end

    has_passive = !isempty(passive_idx)
    Phi_old = has_passive ? copy(st.Phi) : st.Phi
    Xi_old = has_passive ? copy(st.Xi) : st.Xi
    C_pass = has_passive ? st.C[:, :, passive_idx] : Array{Complex{T}, 3}(undef, 0, 0, 0)

    R_pos = length(pos_idx)
    W = Array{Complex{T}, 3}(undef, mx, my, R_pos)
    @inbounds for (k, a) in enumerate(pos_idx)
        sa = sqrt_w[k]
        for j in 1:my, i in 1:mx

            W[i, j, k] = sa * st.C[i, j, a]
        end
    end

    # First symmetric half-step (forward KSL order)
    _tucker_vm_ksl_sweep!(basis, st.Phi, st.Xi, W, half_τ, sop0, false)
    @inbounds for (k, a) in enumerate(pos_idx)
        inv_sa = inv(sqrt_w[k])
        for j in 1:my, i in 1:mx

            st.C[i, j, a] = inv_sa * W[i, j, k]
        end
    end
    if has_passive
        C_pass = _tucker_vm_evolve_passive_slices(
            basis, st.Phi, st.Xi, Phi_old, Xi_old, C_pass, half_τ, sop0)
        @inbounds for (k, a) in enumerate(passive_idx)
            for j in 1:my, i in 1:mx

                st.C[i, j, a] = C_pass[i, j, k]
            end
        end
    end

    # Midpoint field and current evaluation
    if method.self_consistent
        ϕ_mid, Jx_mid, Jy_mid = _tucker_maxwell_eval_phi_J(st, st.Phi, st.Xi, st.C)
        sop_mid = _tucker_vm_build_sop(basis, st.q, ϕ_mid, st.Ax, st.Ay, svd_rtol)
    else
        Jx_mid, Jy_mid = Jx0, Jy0
        sop_mid = sop0
    end

    # Second symmetric half-step (adjoint KSL order)
    Phi_mid_pass = has_passive ? copy(st.Phi) : st.Phi
    Xi_mid_pass = has_passive ? copy(st.Xi) : st.Xi
    _tucker_vm_ksl_sweep!(basis, st.Phi, st.Xi, W, half_τ, sop_mid, true)
    @inbounds for (k, a) in enumerate(pos_idx)
        inv_sa = inv(sqrt_w[k])
        for j in 1:my, i in 1:mx

            st.C[i, j, a] = inv_sa * W[i, j, k]
        end
    end

    if has_passive
        R_pass = length(passive_idx)
        C_pass_new = _tucker_vm_evolve_passive_slices(
            basis, st.Phi, st.Xi, Phi_mid_pass, Xi_mid_pass, C_pass, half_τ, sop_mid)
        mxy = mx * my
        C_pos_mat = reshape(st.C[:, :, pos_idx], mxy, R_pos)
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

                st.C[i, j, a] = C_pass_orth[i, j, k]
            end
        end
    end

    _tucker_maxwell_apply_current!(st, Jx_mid, Jy_mid, τ, ωp2, diamagnetic)
    return nothing
end

function _tucker_maxwell_strang_substep!(st::CoadjointTuckerMaxwellState2D{T},
        method::CoadjointTuckerSplitting, τ_sub::T, ωp2::T, diamagnetic::Bool,
        reg_eps::T, svd_rtol::T) where {T <: Union{Float32, Float64}}
    isfinite(τ_sub) || throw(ErrorException(
        "coadjoint_maxwell_step!: 2D Tucker Vlasov–Maxwell substep overflowed in $T"))
    half_τ = T(0.5) * τ_sub
    _tucker_maxwell_step_EM!(st, half_τ, ωp2, diamagnetic)
    _tucker_kinetic_axis!(st.Phi, st.basis.Tx, st.basis.hbar, half_τ)
    _tucker_kinetic_axis!(st.Xi, st.basis.Ty, st.basis.hbar, half_τ)
    if method.variant === :df
        _tucker_maxwell_step_int_df!(
            st, method, τ_sub, ωp2, diamagnetic, reg_eps, svd_rtol)
    else
        _tucker_maxwell_step_int_ksl!(st, method, τ_sub, ωp2, diamagnetic, svd_rtol)
    end
    _tucker_kinetic_axis!(st.Phi, st.basis.Tx, st.basis.hbar, half_τ)
    _tucker_kinetic_axis!(st.Xi, st.basis.Ty, st.basis.hbar, half_τ)
    _tucker_maxwell_step_EM!(st, half_τ, ωp2, diamagnetic)
    return nothing
end

@doc raw"""
    coadjoint_maxwell_step!(st::CoadjointTuckerMaxwellState2D{T}, method::CoadjointTuckerSplitting, τ::Real; diamagnetic::Bool = true) -> st

Advance the 2D2V coordinate-tensor Tucker / MCTDH coadjoint-orbit Vlasov–Maxwell state `st` in
place by one step of length `τ` using `method` (`:df` self-consistent Lie-group midpoint
Dirac–Frenkel or `:ksl` rank-robust symmetric Lubich Tucker projector-splitting, at `order = 2`
Strang ``H_{\mathrm{EM}}^{\mathrm{dia}}(\tau/2) \circ H_{T_0}(\tau/2) \circ H_{\mathrm{int}}^{\mathrm{dia}}(\tau) \circ H_{T_0}(\tau/2) \circ H_{\mathrm{EM}}^{\mathrm{dia}}(\tau/2)``
or `order = 4` Yoshida triple jump) and return `st`.

With `diamagnetic = true` (default), groups the Casimir diamagnetic shift
``\omega_p^2 = q^2 \sum \Lambda / (L_x L_y)`` into the exact electromagnetic rotation
``H_{\mathrm{EM}}^{\mathrm{dia}}`` (using full `basis.k2`, including Nyquist modes) and
compensates in the Leray-projected midpoint transverse current update.

Before any write to `st`, validates the shapes and finiteness of `Phi`, `Xi`, `C`, `Λ`, `Ax`,
`Ay`, `Ex_perp`, and `Ey_perp`, non-negativity of `Λ`, that `τ` is not a `Bool` and converts to a
finite `T`, and that `method.reg_eps` and `method.svd_rtol` convert to finite non-negative values
in `T`. A zero step (`τ == 0`) returns `st` unchanged; negative `τ` steps backward in time.

If any electromagnetic rotation, kinetic phase, SOP interaction, Stiefel geodesic, KSL substep, or
current update overflows or fails numerically, restores all seven mutable fields
`(Phi, Xi, C, Ax, Ay, Ex_perp, Ey_perp)` to their exact pre-step values and throws
`ErrorException`. Unscaled operator intermediates (plain-`T` contractions, FFTs, SVDs,
eigendecompositions, and field squares) follow the plain-`T` boundary near `floatmax(T)` or
`floatmin(T)`.
"""
function coadjoint_maxwell_step!(st::CoadjointTuckerMaxwellState2D{T},
        method::CoadjointTuckerSplitting, τ::Real;
        diamagnetic::Bool = true) where {T <: Union{Float32, Float64}}
    _check_tucker_maxwell_shape_2d(st, "coadjoint_maxwell_step!")
    !(τ isa Bool) || throw(ArgumentError(
        "coadjoint_maxwell_step!: step τ must be a real number, got Bool $τ"))
    τ_T = _finite_step(τ, T)
    reg_eps_T = convert(T, method.reg_eps)
    (isfinite(reg_eps_T) && reg_eps_T >= zero(T)) || throw(ArgumentError(
        "coadjoint_maxwell_step!: reg_eps must convert to a finite non-negative $T, " *
        "got $(method.reg_eps) (converted to $reg_eps_T)"))
    svd_rtol_T = convert(T, method.svd_rtol)
    (isfinite(svd_rtol_T) && svd_rtol_T >= zero(T)) || throw(ArgumentError(
        "coadjoint_maxwell_step!: svd_rtol must convert to a finite non-negative $T, " *
        "got $(method.svd_rtol) (converted to $svd_rtol_T)"))
    _check_tucker_maxwell_state_finite(st, "coadjoint_maxwell_step!")
    iszero(τ_T) && return st

    Phi_backup = copy(st.Phi)
    Xi_backup = copy(st.Xi)
    C_backup = copy(st.C)
    Ax_backup = copy(st.Ax)
    Ay_backup = copy(st.Ay)
    Ex_perp_backup = copy(st.Ex_perp)
    Ey_perp_backup = copy(st.Ey_perp)
    try
        ωp2 = diamagnetic ? _tucker_maxwell_plasma_freq2(st) : zero(T)
        if method.order == 2
            _tucker_maxwell_strang_substep!(
                st, method, τ_T, ωp2, diamagnetic, reg_eps_T, svd_rtol_T)
        else
            w1, w0 = _yoshida_weights(T)
            _tucker_maxwell_strang_substep!(
                st, method, w1 * τ_T, ωp2, diamagnetic, reg_eps_T, svd_rtol_T)
            _tucker_maxwell_strang_substep!(
                st, method, w0 * τ_T, ωp2, diamagnetic, reg_eps_T, svd_rtol_T)
            _tucker_maxwell_strang_substep!(
                st, method, w1 * τ_T, ωp2, diamagnetic, reg_eps_T, svd_rtol_T)
        end
        (all(isfinite, st.Phi) && all(isfinite, st.Xi) && all(isfinite, st.C) &&
         all(isfinite, st.Ax) && all(isfinite, st.Ay) &&
         all(isfinite, st.Ex_perp) && all(isfinite, st.Ey_perp)) ||
            throw(ErrorException(
                "coadjoint_maxwell_step!: 2D Tucker Vlasov–Maxwell step produced non-finite state in $T"))
    catch err
        copyto!(st.Phi, Phi_backup)
        copyto!(st.Xi, Xi_backup)
        copyto!(st.C, C_backup)
        copyto!(st.Ax, Ax_backup)
        copyto!(st.Ay, Ay_backup)
        copyto!(st.Ex_perp, Ex_perp_backup)
        copyto!(st.Ey_perp, Ey_perp_backup)
        err isa ErrorException && rethrow()
        throw(ErrorException(
            "coadjoint_maxwell_step!: 2D Tucker Vlasov–Maxwell step failed in $T with $(typeof(err))"))
    end
    return st
end
