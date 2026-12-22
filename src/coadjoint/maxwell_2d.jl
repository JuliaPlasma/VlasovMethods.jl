function _check_maxwell_2d_dims(basis::CoadjointFourierBasis2D,
        U::AbstractArray{<:Any, 3}, Λ::AbstractVector,
        Ax::AbstractMatrix, Ay::AbstractMatrix,
        Ex_perp::AbstractMatrix, Ey_perp::AbstractMatrix,
        context::AbstractString)
    Nx, Ny = basis.Nx, basis.Ny
    (size(U, 1) == Nx && size(U, 2) == Ny) || throw(DimensionMismatch(
        "$context: U has spatial size ($(size(U, 1)), $(size(U, 2))), expected ($Nx, $Ny)"))
    R = size(U, 3)
    length(Λ) == R || throw(DimensionMismatch(
        "$context: Λ has length $(length(Λ)), expected $R"))
    size(Ax) == (Nx, Ny) || throw(DimensionMismatch(
        "$context: Ax has size $(size(Ax)), expected ($Nx, $Ny)"))
    size(Ay) == (Nx, Ny) || throw(DimensionMismatch(
        "$context: Ay has size $(size(Ay)), expected ($Nx, $Ny)"))
    size(Ex_perp) == (Nx, Ny) || throw(DimensionMismatch(
        "$context: Ex_perp has size $(size(Ex_perp)), expected ($Nx, $Ny)"))
    size(Ey_perp) == (Nx, Ny) || throw(DimensionMismatch(
        "$context: Ey_perp has size $(size(Ey_perp)), expected ($Nx, $Ny)"))
    N_tot = length(basis)
    1 <= R <= N_tot || throw(ArgumentError(
        "$context: rank R = $R must lie in 1:$N_tot"))
    return nothing
end

function _validate_maxwell_2d_state(basis::CoadjointFourierBasis2D{T},
        U::AbstractArray{<:Number, 3}, Λ::AbstractVector{<:Real},
        Ax::AbstractMatrix{<:Real}, Ay::AbstractMatrix{<:Real},
        Ex_perp::AbstractMatrix{<:Real}, Ey_perp::AbstractMatrix{<:Real},
        q::Real) where {T <: Union{Float32, Float64}}
    Base.require_one_based_indexing(U, Λ, Ax, Ay, Ex_perp, Ey_perp)
    _check_maxwell_2d_dims(
        basis, U, Λ, Ax, Ay, Ex_perp, Ey_perp, "CoadjointMaxwellState2D")
    q_T = _validate_charge_2d(T, q, "CoadjointMaxwellState2D")
    !_has_bool_numeric_entry(U) || throw(ArgumentError(
        "CoadjointMaxwellState2D: U entries must be numeric, not Bool"))
    !_has_bool_real_entry(Λ) || throw(ArgumentError(
        "CoadjointMaxwellState2D: Λ entries must be real numbers, not Bool"))
    !_has_bool_real_entry(Ax) || throw(ArgumentError(
        "CoadjointMaxwellState2D: Ax entries must be real numbers, not Bool"))
    !_has_bool_real_entry(Ay) || throw(ArgumentError(
        "CoadjointMaxwellState2D: Ay entries must be real numbers, not Bool"))
    !_has_bool_real_entry(Ex_perp) || throw(ArgumentError(
        "CoadjointMaxwellState2D: Ex_perp entries must be real numbers, not Bool"))
    !_has_bool_real_entry(Ey_perp) || throw(ArgumentError(
        "CoadjointMaxwellState2D: Ey_perp entries must be real numbers, not Bool"))
    U_T = Array{Complex{T}, 3}(U)
    Λ_T = Vector{T}(Λ)
    Ax_T = Matrix{T}(Ax)
    Ay_T = Matrix{T}(Ay)
    Ex_T = Matrix{T}(Ex_perp)
    Ey_T = Matrix{T}(Ey_perp)
    all(isfinite, U_T) || throw(ArgumentError(
        "CoadjointMaxwellState2D: U contains non-finite entries in Complex{$T}"))
    all(isfinite, Λ_T) || throw(ArgumentError(
        "CoadjointMaxwellState2D: Λ contains non-finite entries in $T"))
    all(>=(zero(T)), Λ_T) || throw(ArgumentError(
        "CoadjointMaxwellState2D: Λ entries must be non-negative in $T"))
    all(isfinite, Ax_T) || throw(ArgumentError(
        "CoadjointMaxwellState2D: Ax contains non-finite entries in $T"))
    all(isfinite, Ay_T) || throw(ArgumentError(
        "CoadjointMaxwellState2D: Ay contains non-finite entries in $T"))
    all(isfinite, Ex_T) || throw(ArgumentError(
        "CoadjointMaxwellState2D: Ex_perp contains non-finite entries in $T"))
    all(isfinite, Ey_T) || throw(ArgumentError(
        "CoadjointMaxwellState2D: Ey_perp contains non-finite entries in $T"))
    return q_T, U_T, Λ_T, Ax_T, Ay_T, Ex_T, Ey_T
end

@doc raw"""
    CoadjointMaxwellState2D{T <: Union{Float32, Float64}}

Exact full-2D positive phase-space density operator on a rank-``R`` coadjoint orbit of
``\mathrm{U}(N_x N_y)`` coupled to 2D Coulomb-gauge electromagnetic fields
``(A_x, A_y, E_{\perp,x}, E_{\perp,y})`` over a [`CoadjointFourierBasis2D`](@ref) in
floating-point precision `T ∈ {Float32, Float64}`:

```math
\rho = U_{\mathrm{mat}} \Lambda U_{\mathrm{mat}}^\dagger , \qquad
\Lambda = \operatorname{diag}(\Lambda_1, \dots, \Lambda_R) \ge 0 , \qquad
\nabla \cdot A = \nabla \cdot E_\perp = 0 ,
```

with ``-\Delta \phi = q(n - \bar{n})``, ``E = -\nabla\phi + E_\perp``, and
``B_z = \partial_x A_y - \partial_y A_x``.

The type does not subtype `DistributionFunction`, because it provides no pointwise evaluation of
the distribution function.

Fields:

  - `basis::CoadjointFourierBasis2D{T}` (`const`): 2D periodic Fourier spectral basis;
  - `q::T` (`const`): particle charge (finite and nonzero, default `-one(T)`);
  - `B0::T` (`const`): uniform external magnetic field ``\mathbf{B}_0 = B_0 \hat{\mathbf{z}}``
    (finite; default `zero(T)`); nonzero `B0` requires periodic Dirac flux quantisation
    ``q B_0 L_x L_y / (2\pi \hbar) \in \mathbb{Z} \setminus \{0\}`` (see
    [`coadjoint_magnetic_hbar`](@ref));
  - `U::Array{Complex{T}, 3}` (`const`): `Nx × Ny × R` orbital tensor;
  - `Λ::Vector{T}` (`const`): length-`R` vector of non-negative orbital weights;
  - `Ax::Matrix{T}`, `Ay::Matrix{T}` (`const`): `Nx × Ny` Coulomb-gauge vector potential
    components;
  - `Ex_perp::Matrix{T}`, `Ey_perp::Matrix{T}` (`const`): `Nx × Ny` solenoidal transverse electric
    field components.

The array fields cannot be rebound and are updated in place; each holds its own storage.

    CoadjointMaxwellState2D(basis, U, Λ, Ax, Ay, Ex_perp, Ey_perp; q = -one(T), B0 = zero(T))

Direct constructor copying all mutable inputs into fresh typed arrays in `T` / `Complex{T}`.
Throws `DimensionMismatch` on shape mismatches and `ArgumentError` on non-1-based arrays,
`R ∉ 1:length(basis)`, zero, `Bool`, or non-finite `q`, `Bool`, negative, or non-finite `Λ`, or
`Bool` or non-finite entries in `U`, `Ax`, `Ay`, `Ex_perp`, or `Ey_perp`, or a `B0` that is `Bool`,
non-finite, nonzero but zero in `T`, or not verifiably flux-quantised in `T`. It does not check or
enforce orbital orthonormality (``U_{\mathrm{mat}}^\dagger U_{\mathrm{mat}} = I_R``) or
Coulomb-gauge solenoidality (``\nabla \cdot A = \nabla \cdot E_\perp = 0``): supply orthonormal
columns when `Λ` is to hold the spectrum of `ρ`, and supply divergence-free fields without an
x-Nyquist mode in `Ax` and `Ex_perp` or a y-Nyquist mode in `Ay` and `Ey_perp`, or use the
kinetic constructor with `project_coulomb = true`.

    CoadjointMaxwellState2D(basis, f0, Ax_init, Ay_init, Ex_perp_init, Ey_perp_init;
        q = -one(T), rmax = length(basis), rtol = T(1e-10),
        rescale_mass = true, project_coulomb = true)

Construct a positive rank-`R` 2D2V coadjoint-orbit Vlasov–Maxwell state from `f0(x, y, vx, vy)`
and initial fields `Ax_init`, `Ay_init`, `Ex_perp_init`, `Ey_perp_init` (each either an
`AbstractMatrix{<:Real}` of size `(Nx, Ny)` or a callable `g(x, y)` sampled on
`(basis.x[i], basis.y[j])`). When `project_coulomb = true` (default), applies the orthogonal 2D
Leray projection onto ``\nabla \cdot A = \nabla \cdot E_\perp = 0``, which also removes the
x-Nyquist mode of `Ax` and `Ex_perp` and the y-Nyquist mode of `Ay` and `Ey_perp` that the
Nyquist-zeroed first derivative cannot see, before applying the exact
canonical velocity shift ``(v_x, v_y) = (p_x - q A_x, p_y - q A_y)`` during positive square-root
factorisation. Negative values of `f0` are clipped to zero; an identically zero or non-positive
`f0` yields rank `1` with `Λ = [zero(T)]` and a canonical unit orbital. Keeps
`R = min(rmax, r_tol)` modes with ``\Lambda_a \ge \mathrm{rtol} \cdot \Lambda_1`` (at least one
mode) and rescales `Λ` to preserve total projected mass when `rescale_mass && R < length(basis)`.

The constructors evaluate in plain `T` arithmetic without rescaling intermediate quantities
(FFTs, SVDs, orbital squares `abs2(U)`), so values near `floatmin(T)` or `floatmax(T)` can
underflow or overflow.
"""
mutable struct CoadjointMaxwellState2D{T <: Union{Float32, Float64}}
    const basis::CoadjointFourierBasis2D{T}
    const q::T
    const B0::T
    const U::Array{Complex{T}, 3}
    const Λ::Vector{T}
    const Ax::Matrix{T}
    const Ay::Matrix{T}
    const Ex_perp::Matrix{T}
    const Ey_perp::Matrix{T}

    function CoadjointMaxwellState2D(basis::CoadjointFourierBasis2D{T},
            U::AbstractArray{<:Number, 3}, Λ::AbstractVector{<:Real},
            Ax::AbstractMatrix{<:Real}, Ay::AbstractMatrix{<:Real},
            Ex_perp::AbstractMatrix{<:Real}, Ey_perp::AbstractMatrix{<:Real};
            q::Real = -one(T), B0::Real = zero(T)) where {T <: Union{Float32, Float64}}
        q_T, U_T, Λ_T, Ax_T, Ay_T, Ex_T, Ey_T = _validate_maxwell_2d_state(
            basis, U, Λ, Ax, Ay, Ex_perp, Ey_perp, q)
        B0_T = _validate_magnetic_field_2d(
            T, basis.Lx, basis.Ly, basis.hbar, q_T, B0, "CoadjointMaxwellState2D")
        return new{T}(basis, q_T, B0_T, U_T, Λ_T, Ax_T, Ay_T, Ex_T, Ey_T)
    end
end

Base.eltype(::Type{CoadjointMaxwellState2D{T}}) where {T} = T
Base.eltype(::CoadjointMaxwellState2D{T}) where {T} = T
Base.size(st::CoadjointMaxwellState2D) = size(st.U)
Base.size(st::CoadjointMaxwellState2D, dim::Integer) = size(st.U, dim)

function _check_maxwell_2d_shape(
        st::CoadjointMaxwellState2D, context::AbstractString)
    R = size(st.U, 3)
    length(st.Λ) == R || throw(DimensionMismatch(
        "$context: st.Λ has length $(length(st.Λ)), expected $R"))
    return nothing
end

function _init_maxwell_2d_field(basis::CoadjointFourierBasis2D{T},
        vals::AbstractMatrix{<:Real}, name::AbstractString) where {T <:
                                                                   Union{Float32, Float64}}
    Base.require_one_based_indexing(vals)
    size(vals) == (basis.Nx, basis.Ny) || throw(DimensionMismatch(
        "CoadjointMaxwellState2D: $name has size $(size(vals)), expected ($(basis.Nx), $(basis.Ny))"))
    !_has_bool_real_entry(vals) || throw(ArgumentError(
        "CoadjointMaxwellState2D: $name entries must be real numbers, not Bool"))
    out = Matrix{T}(vals)
    all(isfinite, out) || throw(ArgumentError(
        "CoadjointMaxwellState2D: $name contains non-finite entries in $T"))
    return out
end

function _init_maxwell_2d_field(basis::CoadjointFourierBasis2D{T},
        vals::AbstractArray, name::AbstractString) where {T <: Union{Float32, Float64}}
    ndims(vals) == 2 || throw(DimensionMismatch(
        "CoadjointMaxwellState2D: $name must be a 2D matrix of size ($(basis.Nx), $(basis.Ny)), " *
        "got $(ndims(vals))D array of size $(size(vals))"))
    throw(ArgumentError(
        "CoadjointMaxwellState2D: $name must have real entries, got $(typeof(vals))"))
end

function _init_maxwell_2d_field(basis::CoadjointFourierBasis2D{T},
        g, name::AbstractString) where {T <: Union{Float32, Float64}}
    applicable(g, basis.x[1], basis.y[1]) || throw(ArgumentError(
        "CoadjointMaxwellState2D: $name must be an AbstractMatrix{<:Real} or callable g(x, y), " *
        "got $(typeof(g))"))
    Nx, Ny = basis.Nx, basis.Ny
    out = Matrix{T}(undef, Nx, Ny)
    for j in 1:Ny
        yj = basis.y[j]
        for i in 1:Nx
            xi = basis.x[i]
            raw = g(xi, yj)
            !(raw isa Bool) || throw(ArgumentError(
                "CoadjointMaxwellState2D: $name returned Bool $raw at ($xi, $yj)"))
            v = convert(T, raw)
            isfinite(v) || throw(ArgumentError(
                "CoadjointMaxwellState2D: $name returned non-finite value $raw at ($xi, $yj)"))
            out[i, j] = v
        end
    end
    return out
end

# Leray projector of the Maxwell fields at the mode (i, j): the projector `Pxx`, `Pxy`, `Pyy` of
# the basis onto kx_d1 vx + ky_d1 vy = 0, with the x-Nyquist mode of the x component and the
# y-Nyquist mode of the y component removed. The Nyquist-zeroed first derivative cannot see
# these two modes, so they would not couple to the orbitals through the Peierls substeps.
@inline function _maxwell_leray_2d(basis::CoadjointFourierBasis2D{T}, i::Int,
        j::Int) where {T <: Union{Float32, Float64}}
    pxx = i == basis.Nx ÷ 2 + 1 ? zero(T) : basis.Pxx[i, j]
    pyy = j == basis.Ny ÷ 2 + 1 ? zero(T) : basis.Pyy[i, j]
    return pxx, basis.Pxy[i, j], pyy
end

function _leray_project_2d(basis::CoadjointFourierBasis2D{T},
        vx::Matrix{T}, vy::Matrix{T}) where {T <: Union{Float32, Float64}}
    Nx, Ny = basis.Nx, basis.Ny
    vhx = Matrix{Complex{T}}(vx)
    vhy = Matrix{Complex{T}}(vy)
    fft!(vhx)
    fft!(vhy)
    @inbounds for j in 1:Ny, i in 1:Nx

        pxx, pxy, pyy = _maxwell_leray_2d(basis, i, j)
        ax = vhx[i, j]
        ay = vhy[i, j]
        vhx[i, j] = pxx * ax + pxy * ay
        vhy[i, j] = pxy * ax + pyy * ay
    end
    ifft!(vhx)
    ifft!(vhy)
    return real.(vhx), real.(vhy)
end

function _div_2d_max(basis::CoadjointFourierBasis2D{T},
        vx::Matrix{T}, vy::Matrix{T}) where {T <: Union{Float32, Float64}}
    Nx, Ny = basis.Nx, basis.Ny
    vhx = Matrix{Complex{T}}(vx)
    vhy = Matrix{Complex{T}}(vy)
    fft!(vhx)
    fft!(vhy)
    kx_d1, ky_d1 = basis.kx_d1, basis.ky_d1
    @inbounds for j in 1:Ny
        kyj = ky_d1[j]
        for i in 1:Nx
            s = kx_d1[i] * vhx[i, j] + kyj * vhy[i, j]
            vhx[i, j] = Complex{T}(-imag(s), real(s))
        end
    end
    ifft!(vhx)
    dmax = zero(T)
    @inbounds for x in vhx
        dmax = max(dmax, abs(real(x)))
    end
    return dmax
end

function _build_maxwell_positive_factor_2d(basis::CoadjointFourierBasis2D{T}, f0,
        q_T::T, Ax::Matrix{T}, Ay::Matrix{T}) where {T <: Union{Float32, Float64}}
    Nx, Ny = basis.Nx, basis.Ny
    N_tot = Nx * Ny
    x, y = basis.x, basis.y
    px_grid, py_grid = basis.vx, basis.vy

    # Exact index-based DFT phases matching FFTW convention on arbitrarily translated grids.
    cx = Matrix{Complex{T}}(undef, Nx, Nx)
    @inbounds for m in 1:Nx
        m0 = m - 1
        for i in 1:Nx
            r = mod(m0 * (i - 1), Nx)
            cx[i, m] = cispi(T(2 * r) / T(Nx))
        end
    end
    cy = Matrix{Complex{T}}(undef, Ny, Ny)
    @inbounds for n in 1:Ny
        n0 = n - 1
        for j in 1:Ny
            r = mod(n0 * (j - 1), Ny)
            cy[j, n] = cispi(T(2 * r) / T(Ny))
        end
    end

    sqrt_vol = (sqrt(basis.hx) * sqrt(basis.hy)) * (sqrt(basis.hvx) * sqrt(basis.hvy))
    A = zeros(Complex{T}, N_tot, N_tot)
    @inbounds for n in 1:Ny
        pyn = py_grid[n]
        for m in 1:Nx
            pxm = px_grid[m]
            col = m + (n - 1) * Nx
            for j in 1:Ny
                yj = y[j]
                cy_jn = cy[j, n]
                row_off = (j - 1) * Nx
                for i in 1:Nx
                    vx = pxm - q_T * Ax[i, j]
                    vy = pyn - q_T * Ay[i, j]
                    isfinite(vx) && isfinite(vy) || throw(ArgumentError(
                        "CoadjointMaxwellState2D: canonical velocity p - q * A overflowed in $T"))
                    f_raw = f0(x[i], yj, vx, vy)
                    !(f_raw isa Bool) || throw(ArgumentError(
                        "CoadjointMaxwellState2D: f0 must return a real number, got Bool $f_raw"))
                    fv = convert(T, f_raw)
                    isfinite(fv) || throw(ArgumentError(
                        "CoadjointMaxwellState2D: f0 returned non-finite value $f_raw " *
                        "at ($(x[i]), $yj, $vx, $vy)"))
                    if fv > zero(T)
                        A[row_off + i, col] = (sqrt_vol * sqrt(fv)) * (cx[i, m] * cy_jn)
                    end
                end
            end
        end
    end
    return A
end

function CoadjointMaxwellState2D(basis::CoadjointFourierBasis2D{T}, f0,
        Ax_init, Ay_init, Ex_perp_init, Ey_perp_init;
        q::Real = -one(T), rmax::Integer = length(basis), rtol::Real = T(1e-10),
        rescale_mass::Bool = true,
        project_coulomb::Bool = true) where {T <: Union{Float32, Float64}}
    N_tot = length(basis)
    !(rmax isa Bool) && 1 <= rmax <= N_tot || throw(ArgumentError(
        "CoadjointMaxwellState2D: rmax = $rmax must be an integer in 1:$N_tot"))
    !(rtol isa Bool) || throw(ArgumentError(
        "CoadjointMaxwellState2D: rtol must be a real number, got Bool $rtol"))
    rtol_T = convert(T, rtol)
    isfinite(rtol_T) && rtol_T >= zero(T) || throw(ArgumentError(
        "CoadjointMaxwellState2D: rtol must be finite and ≥ 0 in $T, got $rtol"))
    q_T = _validate_charge_2d(T, q, "CoadjointMaxwellState2D")

    Ax = _init_maxwell_2d_field(basis, Ax_init, "Ax_init")
    Ay = _init_maxwell_2d_field(basis, Ay_init, "Ay_init")
    Ex_perp = _init_maxwell_2d_field(basis, Ex_perp_init, "Ex_perp_init")
    Ey_perp = _init_maxwell_2d_field(basis, Ey_perp_init, "Ey_perp_init")

    if project_coulomb
        Ax, Ay = _leray_project_2d(basis, Ax, Ay)
        Ex_perp, Ey_perp = _leray_project_2d(basis, Ex_perp, Ey_perp)
        (all(isfinite, Ax) && all(isfinite, Ay) &&
         all(isfinite, Ex_perp) && all(isfinite, Ey_perp)) ||
            throw(ArgumentError(
                "CoadjointMaxwellState2D: Coulomb-gauge Leray projection produced non-finite entries in $T"))
    end

    A = _build_maxwell_positive_factor_2d(basis, f0, q_T, Ax, Ay)
    F = svd!(A)
    Λ_all = Vector{T}(F.S .^ 2)

    if iszero(Λ_all[1])
        return CoadjointMaxwellState2D(
            basis, _canonical_unit_orbital_2d(basis), zeros(T, 1),
            Ax, Ay, Ex_perp, Ey_perp; q = q_T)
    end

    thresh = rtol_T * Λ_all[1]
    r_tol = max(1, count(>=(thresh), Λ_all))
    R = min(Int(rmax), r_tol)
    U_sel = reshape(Matrix{Complex{T}}(F.U[:, 1:R]), basis.Nx, basis.Ny, R)
    Λ_sel = Vector{T}(Λ_all[1:R])
    if rescale_mass && R < N_tot
        Λ_sel .*= sum(Λ_all) / sum(Λ_sel)
    end
    return CoadjointMaxwellState2D(basis, U_sel, Λ_sel, Ax, Ay, Ex_perp, Ey_perp; q = q_T)
end

@doc raw"""
    coadjoint_landau_maxwell_state(basis::CoadjointFourierBasis2D{T}, g_xy, F_perp,
        Ax_init, Ay_init, Ex_perp_init, Ey_perp_init;
        q = -one(T), B0 = zero(T), drift = (zero(T), zero(T)),
        rmax = length(basis), rtol = T(1e-10), rescale_mass = true,
        project_coulomb = true)

Construct a positive rank-`R` 2D2V [`CoadjointMaxwellState2D`](@ref) in the exact discrete
Landau eigenbasis coupled to initial Coulomb-gauge electromagnetic fields
`(Ax_init, Ay_init, Ex_perp_init, Ey_perp_init)` under a uniform external magnetic field
``\mathbf{B}_0 = B_0 \hat{\mathbf{z}}``.

`F_perp` takes the energy of the kinetic velocity ``\mathbf{v} = \mathbf{p} - q \mathbf{A}``, less
`drift`: it acts on the eigenvalues of the discrete kinetic Hamiltonian with the potential
``\mathbf{A}`` that the state stores, after the projection where `project_coulomb = true`. With a
uniform `g_xy`, `drift = (0, 0)` and no mass rescaling, the weight of an orbital is
``(2\pi\hbar)^2 F_\perp`` of the kinetic energy that [`coadjoint_maxwell_invariants`](@ref) gives
for it. For ``\mathbf{A} = 0`` the orbitals and weights are those of
[`coadjoint_landau_distribution`](@ref). Throws `ArgumentError` where the kinetic energy of
``\mathbf{p} - q \mathbf{A}`` overflows in `T`.
"""
function coadjoint_landau_maxwell_state(basis::CoadjointFourierBasis2D{T},
        g_xy, F_perp, Ax_init, Ay_init, Ex_perp_init, Ey_perp_init;
        q::Real = -one(T), B0::Real = zero(T),
        drift::Tuple{Real, Real} = (zero(T), zero(T)),
        rmax::Integer = length(basis), rtol::Real = T(1e-10),
        rescale_mass::Bool = true,
        project_coulomb::Bool = true) where {T <: Union{Float32, Float64}}
    Ax = _init_maxwell_2d_field(basis, Ax_init, "Ax_init")
    Ay = _init_maxwell_2d_field(basis, Ay_init, "Ay_init")
    Ex_perp = _init_maxwell_2d_field(basis, Ex_perp_init, "Ex_perp_init")
    Ey_perp = _init_maxwell_2d_field(basis, Ey_perp_init, "Ey_perp_init")
    if project_coulomb
        Ax, Ay = _leray_project_2d(basis, Ax, Ay)
        Ex_perp, Ey_perp = _leray_project_2d(basis, Ex_perp, Ey_perp)
        (all(isfinite, Ax) && all(isfinite, Ay) &&
         all(isfinite, Ex_perp) && all(isfinite, Ey_perp)) ||
            throw(ArgumentError(
                "coadjoint_landau_maxwell_state: Coulomb-gauge Leray projection produced non-finite entries in $T"))
    end
    U, Λ, q_T, B0_T = _landau_orbitals_2d(
        basis, g_xy, F_perp, q, B0, drift, rmax, rtol, rescale_mass,
        "coadjoint_landau_maxwell_state", (Ax, Ay))
    return CoadjointMaxwellState2D(
        basis, U, Λ, Ax, Ay, Ex_perp, Ey_perp; q = q_T, B0 = B0_T)
end

# Peierls terms of the kinetic Hamiltonian with the potential (Ax, Ay), in the argument order of
# `_build_landau_hamiltonian_2d`. The decomposition is that of q A.
function _landau_peierls_2d(basis::CoadjointFourierBasis2D{T}, q::T, Ax::Matrix{T},
        Ay::Matrix{T}, caller::AbstractString) where {T <: Union{Float32, Float64}}
    qAx, qAy = q .* Ax, q .* Ay
    _check_kinetic_energy(basis.vx, qAx, caller)
    _check_kinetic_energy(basis.vy, qAy, caller)
    return (_peierls_decompose_2d(basis, one(T), qAx, Val(1))...,
        _peierls_decompose_2d(basis, one(T), qAy, Val(2))...)
end

# Peierls gauge phase q Λ / ħ of the gauge function Λ.
@inline function _peierls_gauge_phase_2d(
        q::T, Λ_val::T, hbar::T) where {T <: Union{Float32, Float64}}
    return (q * Λ_val) / hbar
end

# Time-integrated current im * (q / k) * Δn of one nonzero Fourier mode.
@inline function _current_mode_2d(
        q::T, k::T, dn::Complex{T}) where {T <: Union{Float32, Float64}}
    qk = q / k
    return Complex{T}(-qk * imag(dn), qk * real(dn))
end

# The x substeps and the y substeps share one kernel, which takes the axis as `Val(1)` (x) or
# `Val(2)` (y). Along the axis runs the index `l`, across it the index `t`; `_along` maps the
# pair to the grid index `(i, j)`.
@inline _along(::Val{1}, l::Int, t::Int) = (l, t)
@inline _along(::Val{2}, l::Int, t::Int) = (t, l)
@inline _axis_lengths(basis::CoadjointFourierBasis2D, ::Val{1}) = (basis.Nx, basis.Ny)
@inline _axis_lengths(basis::CoadjointFourierBasis2D, ::Val{2}) = (basis.Ny, basis.Nx)
@inline _axis_k_d1(basis::CoadjointFourierBasis2D, ::Val{1}) = basis.kx_d1
@inline _axis_k_d1(basis::CoadjointFourierBasis2D, ::Val{2}) = basis.ky_d1
@inline _axis_v(basis::CoadjointFourierBasis2D, ::Val{1}) = basis.vx
@inline _axis_v(basis::CoadjointFourierBasis2D, ::Val{2}) = basis.vy
# Area of a strip across the axis, which turns the k = 0 flux into the k = 0 current density.
@inline _axis_strip(basis::CoadjointFourierBasis2D, ::Val{1}) = basis.Lx * basis.hy
@inline _axis_strip(basis::CoadjointFourierBasis2D, ::Val{2}) = basis.hx * basis.Ly
@inline _axis_field(st::CoadjointMaxwellState2D, ::Val{1}) = st.Ax
@inline _axis_field(st::CoadjointMaxwellState2D, ::Val{2}) = st.Ay
@inline _axis_name(::Val{1}) = "x"
@inline _axis_name(::Val{2}) = "y"

# Peierls gauge decomposition of A along the axis, A = A_bar + ∂ λ: writes the mean `A_bar` of A
# along the axis (one value per index across it) and λ, from the Nyquist-zeroed first-derivative
# wavenumbers `k_d1`, into the real part of `λ`. `A_c`, `hat_a` and `hat_b` are scratch, and may
# be `λ` itself when `plan_f` and `plan_b` are in-place 1D FFTs along the axis.
function _peierls_lambda_2d!(A_bar::Vector{T}, λ::Matrix{Complex{T}},
        A_c::Matrix{Complex{T}}, hat_a::Matrix{Complex{T}}, hat_b::Matrix{Complex{T}},
        plan_f, plan_b, k_d1::Vector{T}, A::Matrix{T},
        axis::Val) where {T <: Union{Float32, Float64}}
    N_along = length(k_d1)
    invN = inv(T(N_along))
    @inbounds for j in axes(A, 2), i in axes(A, 1)

        A_c[i, j] = Complex{T}(A[i, j])
    end
    mul!(hat_a, plan_f, A_c)
    @inbounds for t in eachindex(A_bar)
        i1, j1 = _along(axis, 1, t)
        A_bar[t] = real(hat_a[i1, j1]) * invN
        hat_b[i1, j1] = zero(Complex{T})
        for l in 2:N_along
            i, j = _along(axis, l, t)
            k = k_d1[l]
            if iszero(k)
                hat_b[i, j] = zero(Complex{T})
            else
                val = hat_a[i, j]
                # val / (im * k) = (imag(val) - im * real(val)) / k
                hat_b[i, j] = Complex{T}(imag(val) / k, -real(val) / k)
            end
        end
    end
    mul!(λ, plan_b, hat_b)
    return nothing
end

# Mean of A along the axis and the Peierls gauge factor cis(q λ / ħ) of the remainder.
function _peierls_decompose_2d(basis::CoadjointFourierBasis2D{T}, q::T, A::Matrix{T},
        axis::Val{d}) where {T <: Union{Float32, Float64}, d}
    A_bar = Vector{T}(undef, _axis_lengths(basis, axis)[2])
    G = Matrix{Complex{T}}(undef, basis.Nx, basis.Ny)
    _peierls_lambda_2d!(A_bar, G, G, G, G, plan_fft!(G, d), plan_ifft!(G, d),
        _axis_k_d1(basis, axis), A, axis)
    hbar = basis.hbar
    @inbounds for j in 1:(basis.Ny), i in 1:(basis.Nx)

        G[i, j] = cis(_peierls_gauge_phase_2d(q, real(G[i, j]), hbar))
    end
    return A_bar, G
end

function _maxwell_2d_density_poisson(st::CoadjointMaxwellState2D{T}) where {T <:
                                                                            Union{Float32,
        Float64}}
    basis = st.basis
    U = st.U
    Λ = st.Λ
    q = st.q
    Nx, Ny, R = size(U)
    inv_hxhy = inv(basis.hx * basis.hy)

    n = Matrix{T}(undef, Nx, Ny)
    n_c = Matrix{Complex{T}}(undef, Nx, Ny)
    @inbounds for j in 1:Ny, i in 1:Nx

        s = zero(T)
        for a in 1:R
            s += Λ[a] * abs2(U[i, j, a])
        end
        nij = s * inv_hxhy
        n[i, j] = nij
        n_c[i, j] = Complex{T}(nij)
    end
    fft!(n_c)
    ϕ_hat = Matrix{Complex{T}}(undef, Nx, Ny)
    @inbounds for j in 1:Ny, i in 1:Nx

        ph = (q * basis.G_hat[i, j]) * n_c[i, j]
        ϕ_hat[i, j] = ph
        n_c[i, j] = ph
    end
    ifft!(n_c)
    ϕ = real.(n_c)
    return n, ϕ, ϕ_hat
end

@doc raw"""
    coadjoint_maxwell_fields(st::CoadjointMaxwellState2D{T})

Evaluate the 2D2V Coulomb-gauge electromagnetic fields and spatial density of `st` in precision
`T`, returning `(; n, ϕ, Ex, Ey, Bz, Ax, Ay, Ex_perp, Ey_perp)` where every field is a fresh
`Matrix{T}` of size `(Nx, Ny)`:

  - `n`: spatial density ``n(x_i, y_j) = (h_x h_y)^{-1} \sum_a \Lambda_a |U_{i,j,a}|^2``;
  - `ϕ`: zero-mean 2D periodic Poisson potential solving ``-\Delta \phi = q(n - \bar{n})`` on the
    modes without a Nyquist index; a charge mode at a Nyquist index has no potential;
  - `Ex`, `Ey`: total electric field ``E = -\nabla \phi + E_\perp`` (using `basis.kx_d1`,
    `basis.ky_d1`);
  - `Bz`: total scalar magnetic field ``B_z = \partial_x A_y - \partial_y A_x + B_0`` (using
    `basis.kx_d1`, `basis.ky_d1`);
  - `Ax`, `Ay`, `Ex_perp`, `Ey_perp`: independent copies of the state's Coulomb-gauge fields.

Throws `DimensionMismatch` if `st.Λ` has been resized away from the rank of `st.U`. Every field
evaluates in plain `T` arithmetic without rescaling intermediates
(density sums, FFTs, the Poisson product `q * G_hat`, derivative products), so a state or basis
whose values approach `floatmin(T)` or `floatmax(T)` can underflow or overflow.
"""
function coadjoint_maxwell_fields(
        st::CoadjointMaxwellState2D{T}) where {T <: Union{Float32, Float64}}
    _check_maxwell_2d_shape(st, "coadjoint_maxwell_fields")
    basis = st.basis
    Nx, Ny = basis.Nx, basis.Ny
    n, ϕ, ϕ_hat = _maxwell_2d_density_poisson(st)

    Ex_l_hat = Matrix{Complex{T}}(undef, Nx, Ny)
    Ey_l_hat = Matrix{Complex{T}}(undef, Nx, Ny)
    kx_d1, ky_d1 = basis.kx_d1, basis.ky_d1
    @inbounds for j in 1:Ny
        kyj = ky_d1[j]
        for i in 1:Nx
            ph = ϕ_hat[i, j]
            # -im * k * ph = (k * imag(ph), -k * real(ph))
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
    Bz = iszero(st.B0) ? real.(Ahx) : real.(Ahx) .+ st.B0

    return (; n, ϕ, Ex, Ey, Bz, Ax = copy(st.Ax), Ay = copy(st.Ay),
        Ex_perp = copy(st.Ex_perp), Ey_perp = copy(st.Ey_perp))
end

@doc raw"""
    coadjoint_maxwell_invariants(st::CoadjointMaxwellState2D{T})

Compute the exact 2D2V operator and electromagnetic invariants of `st` in precision `T`, returning
a `NamedTuple` with fields `mass`, `energy_kinetic_x`, `energy_kinetic_y`, `energy_E_long`,
`energy_E_perp`, `energy_B`, `energy`, `purity_casimir`, `cubic_casimir`, `div_A_error`,
`div_E_perp_error`, and `max_orthonormality_error`, each of type `T`:

  - exact Peierls gauge-covariant kinetic energies `energy_kinetic_x`, `energy_kinetic_y`;
  - exact 2D periodic Poisson electrostatic energy
    `energy_E_long = T(0.5) * q * hx * hy * dot(n, ϕ)` and transverse electric energy
    `energy_E_perp = T(0.5) * hx * hy * (sum(abs2, Ex_perp) + sum(abs2, Ey_perp))`;
  - Nyquist-consistent magnetic energy
    ``E_B = \frac{h_x h_y}{2 N_x N_y} \sum_{i,j} k_{i,j}^2 (|\hat{A}_{x,i,j}|^2 + |\hat{A}_{y,i,j}|^2)``
    using the full `basis.k2`, matching the exact quadratic form conserved by the electromagnetic
    rotation substep;
  - exact additivity `energy == energy_kinetic_x + energy_kinetic_y + energy_E_long + energy_E_perp + energy_B`;
  - `purity_casimir = Tr((G_ov Λ)^2) / (8π^2 ħ^2)` and
    `cubic_casimir = Tr((G_ov Λ)^3) / (48π^4 ħ^4)`;
  - Coulomb-gauge divergence residuals `div_A_error`, `div_E_perp_error`, and orbital overlap
    residual `max_orthonormality_error = max_{a,b} |(U_mat' * U_mat - I_R)[a, b]|`.

A charge mode at a Nyquist index has no potential, no longitudinal field and no share of
`energy_E_long`.

Throws `DimensionMismatch` if `st.Λ` has been resized away from the rank of `st.U`. Every
quantity evaluates in plain `T` arithmetic without rescaling intermediates (density sums, FFTs,
field squares, Peierls gauge phases, `Λ^2`, `Λ^3`, `ħ^2`, `ħ^4`), so a state or basis whose
values approach `floatmin(T)` or `floatmax(T)` can underflow or overflow.
"""
function coadjoint_maxwell_invariants(
        st::CoadjointMaxwellState2D{T}) where {T <: Union{Float32, Float64}}
    _check_maxwell_2d_shape(st, "coadjoint_maxwell_invariants")
    basis = st.basis
    U = st.U
    Λ = st.Λ
    q = st.q
    Nx, Ny, R = size(U)
    hxy = basis.hx * basis.hy
    invN = inv(T(Nx) * T(Ny))

    n, ϕ, _ = _maxwell_2d_density_poisson(st)

    mass = hxy * sum(n)

    # Exact Peierls gauge-covariant kinetic energies along x and y
    Ax_bar, Gx = _peierls_decompose_2d(basis, q, st.Ax, Val(1))
    Ay_bar, Gy = _peierls_decompose_2d(basis, q, st.Ay, Val(2))
    has_B0 = !iszero(st.B0)
    ax_dom = first(basis.x_domain)
    ay_dom = first(basis.y_domain)
    qB0 = q * st.B0
    Vmax_x = (T(π) * basis.hbar) / basis.hx
    Vmax_y = (T(π) * basis.hbar) / basis.hy
    G_xy = has_B0 ?
           _build_landau_gauge_xy(
        T, basis.x, basis.y, ax_dom, ay_dom, q, st.B0, basis.hbar) :
           Matrix{Complex{T}}(undef, 0, 0)
    invNx = inv(T(Nx))
    invNy = inv(T(Ny))
    energy_kinetic_x = zero(T)
    energy_kinetic_y = zero(T)
    Ux_tilde = Matrix{Complex{T}}(undef, Nx, Ny)
    Uy_tilde = Matrix{Complex{T}}(undef, Nx, Ny)
    plan_fx = plan_fft!(Ux_tilde, 1)
    plan_fy = plan_fft!(Uy_tilde, 2)
    vx_grid, vy_grid = basis.vx, basis.vy
    for a in 1:R
        la = Λ[a]
        iszero(la) && continue
        if has_B0
            @inbounds for j in 1:Ny, i in 1:Nx

                u_ija = U[i, j, a]
                Ux_tilde[i, j] = (conj(Gx[i, j]) * G_xy[i, j]) * u_ija
                Uy_tilde[i, j] = conj(Gy[i, j]) * u_ija
            end
        else
            @inbounds for j in 1:Ny, i in 1:Nx

                u_ija = U[i, j, a]
                Ux_tilde[i, j] = conj(Gx[i, j]) * u_ija
                Uy_tilde[i, j] = conj(Gy[i, j]) * u_ija
            end
        end
        mul!(Ux_tilde, plan_fx, Ux_tilde)
        mul!(Uy_tilde, plan_fy, Uy_tilde)
        wx = (T(0.5) * la) * invNx
        wy = (T(0.5) * la) * invNy
        if has_B0
            @inbounds for j in 1:Ny
                qAxb = q * Ax_bar[j] - qB0 * (basis.y[j] - ay_dom)
                vyj = vy_grid[j]
                for i in 1:Nx
                    vx = _wrap_brillouin(vx_grid[i] - qAxb, Vmax_x)
                    vy = _wrap_brillouin(
                        vyj - (q * Ay_bar[i] + qB0 * (basis.x[i] - ax_dom)), Vmax_y)
                    energy_kinetic_x += wx * (vx * vx) * abs2(Ux_tilde[i, j])
                    energy_kinetic_y += wy * (vy * vy) * abs2(Uy_tilde[i, j])
                end
            end
        else
            @inbounds for j in 1:Ny
                qAxb = q * Ax_bar[j]
                vyj = vy_grid[j]
                for i in 1:Nx
                    vx = vx_grid[i] - qAxb
                    vy = vyj - q * Ay_bar[i]
                    energy_kinetic_x += wx * (vx * vx) * abs2(Ux_tilde[i, j])
                    energy_kinetic_y += wy * (vy * vy) * abs2(Uy_tilde[i, j])
                end
            end
        end
    end

    # Field energies (energy_B includes Nyquist modes via full basis.k2)
    energy_E_long = (T(0.5) * q) * hxy * dot(n, ϕ)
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
    energy = energy_kinetic_x + energy_kinetic_y + energy_E_long + energy_E_perp + energy_B

    U_mat = reshape(U, Nx * Ny, R)
    G_ov = Matrix{Complex{T}}(adjoint(U_mat) * U_mat)
    purity_casimir, cubic_casimir = _casimirs_2d(G_ov, Λ, basis.hbar)
    max_orthonormality_error = _max_gram_error(G_ov)
    div_A_error = _div_2d_max(basis, st.Ax, st.Ay)
    div_E_perp_error = _div_2d_max(basis, st.Ex_perp, st.Ey_perp)

    return (; mass, energy_kinetic_x, energy_kinetic_y, energy_E_long, energy_E_perp,
        energy_B, energy, purity_casimir, cubic_casimir, div_A_error, div_E_perp_error,
        max_orthonormality_error)
end

struct _MaxwellFourier2DWorkspaceData{
    T <: Union{Float32, Float64}, PFX, PBX, PFY, PBY, PF2, PB2, PFX2, PBX2, PFY2, PBY2
}
    B0::T
    G_xy::Matrix{Complex{T}}
    U_tmp::Array{Complex{T}, 3}
    n0::Matrix{T}
    ϕ::Matrix{T}
    Ax_bar::Vector{T}
    Ay_bar::Vector{T}
    Jx0::Vector{T}
    Jy0::Vector{T}
    G_phase::Matrix{Complex{T}}
    Gx_phase::Matrix{Complex{T}}
    Gy_phase::Matrix{Complex{T}}
    ΔQx::Matrix{T}
    ΔQy::Matrix{T}
    buf1::Matrix{Complex{T}}
    buf2::Matrix{Complex{T}}
    buf3::Matrix{Complex{T}}
    buf4::Matrix{Complex{T}}
    hat1::Matrix{Complex{T}}
    hat2::Matrix{Complex{T}}
    hat3::Matrix{Complex{T}}
    hat4::Matrix{Complex{T}}
    U_backup::Array{Complex{T}, 3}
    Ax_backup::Matrix{T}
    Ay_backup::Matrix{T}
    Ex_perp_backup::Matrix{T}
    Ey_perp_backup::Matrix{T}
    plan_fx_U::PFX
    plan_bx_U::PBX
    plan_fy_U::PFY
    plan_by_U::PBY
    plan_f2::PF2
    plan_b2::PB2
    plan_fx_2d::PFX2
    plan_bx_2d::PBX2
    plan_fy_2d::PFY2
    plan_by_2d::PBY2
end

function _build_maxwell_2d_workspace_data(
        basis::CoadjointFourierBasis2D{T}, R::Int,
        q::T, B0::T) where {T <: Union{Float32, Float64}}
    Nx, Ny = basis.Nx, basis.Ny
    G_xy = _build_landau_gauge_xy(
        T, basis.x, basis.y, first(basis.x_domain), first(basis.y_domain),
        q, B0, basis.hbar)
    U_tmp = zeros(Complex{T}, Nx, Ny, R)
    n0 = Matrix{T}(undef, Nx, Ny)
    ϕ = zeros(T, Nx, Ny)
    Ax_bar = zeros(T, Ny)
    Ay_bar = zeros(T, Nx)
    Jx0 = Vector{T}(undef, Ny)
    Jy0 = Vector{T}(undef, Nx)
    G_phase = zeros(Complex{T}, Nx, Ny)
    Gx_phase = zeros(Complex{T}, Nx, Ny)
    Gy_phase = zeros(Complex{T}, Nx, Ny)
    ΔQx = zeros(T, Nx, Ny)
    ΔQy = zeros(T, Nx, Ny)
    buf1 = zeros(Complex{T}, Nx, Ny)
    buf2 = zeros(Complex{T}, Nx, Ny)
    buf3 = zeros(Complex{T}, Nx, Ny)
    buf4 = zeros(Complex{T}, Nx, Ny)
    hat1 = zeros(Complex{T}, Nx, Ny)
    hat2 = zeros(Complex{T}, Nx, Ny)
    hat3 = zeros(Complex{T}, Nx, Ny)
    hat4 = zeros(Complex{T}, Nx, Ny)
    U_backup = Array{Complex{T}, 3}(undef, Nx, Ny, R)
    Ax_backup = Matrix{T}(undef, Nx, Ny)
    Ay_backup = Matrix{T}(undef, Nx, Ny)
    Ex_perp_backup = Matrix{T}(undef, Nx, Ny)
    Ey_perp_backup = Matrix{T}(undef, Nx, Ny)

    plan_fx_U = plan_fft!(U_tmp, 1)
    plan_bx_U = plan_ifft!(U_tmp, 1)
    plan_fy_U = plan_fft!(U_tmp, 2)
    plan_by_U = plan_ifft!(U_tmp, 2)
    plan_f2 = plan_fft(buf1)
    plan_b2 = plan_ifft(hat1)
    plan_fx_2d = plan_fft(buf1, 1)
    plan_bx_2d = plan_ifft(hat1, 1)
    plan_fy_2d = plan_fft(buf1, 2)
    plan_by_2d = plan_ifft(hat1, 2)

    return _MaxwellFourier2DWorkspaceData(
        B0, G_xy, U_tmp, n0, ϕ, Ax_bar, Ay_bar, Jx0, Jy0, G_phase, Gx_phase, Gy_phase,
        ΔQx, ΔQy,
        buf1, buf2, buf3, buf4, hat1, hat2, hat3, hat4,
        U_backup, Ax_backup, Ay_backup, Ex_perp_backup, Ey_perp_backup,
        plan_fx_U, plan_bx_U, plan_fy_U, plan_by_U,
        plan_f2, plan_b2, plan_fx_2d, plan_bx_2d, plan_fy_2d, plan_by_2d)
end

function CoadjointMaxwellWorkspace(
        st::CoadjointMaxwellState2D{T}) where {T <: Union{Float32, Float64}}
    _check_maxwell_2d_shape(st, "CoadjointMaxwellWorkspace")
    R = size(st.U, 3)
    data = _build_maxwell_2d_workspace_data(st.basis, R, st.q, st.B0)
    return CoadjointMaxwellWorkspace(st.basis, st.q, R, data)
end

function _check_maxwell_workspace_2d(st::CoadjointMaxwellState2D{TS},
        ws::CoadjointMaxwellWorkspace{TW},
        context::AbstractString = "coadjoint_maxwell_step!") where {TS, TW}
    _check_maxwell_2d_shape(st, context)
    if !(ws.basis isa CoadjointFourierBasis2D) ||
       !(ws.data isa _MaxwellFourier2DWorkspaceData)
        throw(ArgumentError(
            "$context: workspace basis kind ($(nameof(typeof(ws.basis)))) does not match " *
            "state basis kind (CoadjointFourierBasis2D)"))
    end
    TS === TW || throw(ArgumentError(
        "$context: workspace element type $TW does not match state element type $TS"))
    (ws.basis.Nx == st.basis.Nx && ws.basis.Ny == st.basis.Ny) || throw(ArgumentError(
        "$context: workspace grid size ($(ws.basis.Nx), $(ws.basis.Ny)) does not match " *
        "state grid size ($(st.basis.Nx), $(st.basis.Ny))"))
    ws.basis.x_domain == st.basis.x_domain || throw(ArgumentError(
        "$context: workspace x_domain $(ws.basis.x_domain) does not match " *
        "state x_domain $(st.basis.x_domain)"))
    ws.basis.y_domain == st.basis.y_domain || throw(ArgumentError(
        "$context: workspace y_domain $(ws.basis.y_domain) does not match " *
        "state y_domain $(st.basis.y_domain)"))
    ws.basis.hbar == st.basis.hbar || throw(ArgumentError(
        "$context: workspace hbar $(ws.basis.hbar) does not match " *
        "state hbar $(st.basis.hbar)"))
    ws.q == st.q || throw(ArgumentError(
        "$context: workspace charge q = $(ws.q) does not match state charge q = $(st.q)"))
    ws.data.B0 == st.B0 || throw(ArgumentError(
        "$context: workspace magnetic field B0 = $(ws.data.B0) does not match state magnetic field B0 = $(st.B0)"))
    R = size(st.U, 3)
    ws.n_cols == R || throw(ArgumentError(
        "$context: workspace rank $(ws.n_cols) does not match state rank $R"))
    return nothing
end

function _check_maxwell_2d_state_finite(
        st::CoadjointMaxwellState2D{T}, context::AbstractString) where {T}
    all(isfinite, st.U) || throw(ArgumentError(
        "$context: st.U contains non-finite entries"))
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

function _maxwell_2d_plasma_freq2(
        st::CoadjointMaxwellState2D{T}) where {T <: Union{Float32, Float64}}
    mass_Λ = zero(T)
    @inbounds for lc in st.Λ
        mass_Λ += lc
    end
    iszero(mass_Λ) && return zero(T)
    ωp2 = ((st.q * st.q) * mass_Λ) / (st.basis.Lx * st.basis.Ly)
    isfinite(ωp2) || _throw_maxwell_overflow("2D plasma frequency squared", T)
    return ωp2
end

# Exact 2D electromagnetic + diamagnetic plasma rotation Φ_EM(τ) using full basis.k2.
function _maxwell_2d_step_EM!(st::CoadjointMaxwellState2D{T},
        data::_MaxwellFourier2DWorkspaceData{T},
        τ_sub::T, ωp2::T, diamagnetic::Bool) where {T <: Union{Float32, Float64}}
    basis = st.basis
    Nx, Ny = basis.Nx, basis.Ny
    Ax, Ay = st.Ax, st.Ay
    Ex_perp, Ey_perp = st.Ex_perp, st.Ey_perp
    buf1, buf2, buf3, buf4 = data.buf1, data.buf2, data.buf3, data.buf4
    hat1, hat2, hat3, hat4 = data.hat1, data.hat2, data.hat3, data.hat4

    @inbounds for j in 1:Ny, i in 1:Nx

        buf1[i, j] = Complex{T}(Ax[i, j])
        buf2[i, j] = Complex{T}(Ay[i, j])
        buf3[i, j] = Complex{T}(Ex_perp[i, j])
        buf4[i, j] = Complex{T}(Ey_perp[i, j])
    end
    mul!(hat1, data.plan_f2, buf1)
    mul!(hat2, data.plan_f2, buf2)
    mul!(hat3, data.plan_f2, buf3)
    mul!(hat4, data.plan_f2, buf4)

    ωp2_use = diamagnetic ? ωp2 : zero(T)
    ωp_use = sqrt(ωp2_use)
    k2 = basis.k2
    @inbounds for j in 1:Ny, i in 1:Nx

        k2_ij = k2[i, j]
        ω2 = k2_ij + ωp2_use
        ax0 = hat1[i, j]
        ay0 = hat2[i, j]
        ex0 = hat3[i, j]
        ey0 = hat4[i, j]
        if iszero(ω2)
            hat1[i, j] = ax0 - τ_sub * ex0
            hat2[i, j] = ay0 - τ_sub * ey0
        else
            ω = isfinite(ω2) ? sqrt(ω2) : hypot(sqrt(k2_ij), ωp_use)
            θ = ω * τ_sub
            isfinite(θ) || _throw_maxwell_phase_overflow("2D EM", T)
            s, c = sincos(θ)
            s_div_ω = s / ω
            ω_s = ω * s
            hat1[i, j] = c * ax0 - s_div_ω * ex0
            hat3[i, j] = ω_s * ax0 + c * ex0
            hat2[i, j] = c * ay0 - s_div_ω * ey0
            hat4[i, j] = ω_s * ay0 + c * ey0
        end
    end

    mul!(buf1, data.plan_b2, hat1)
    mul!(buf2, data.plan_b2, hat2)
    mul!(buf3, data.plan_b2, hat3)
    mul!(buf4, data.plan_b2, hat4)
    @inbounds for j in 1:Ny, i in 1:Nx

        ax_new = real(buf1[i, j])
        ay_new = real(buf2[i, j])
        ex_new = real(buf3[i, j])
        ey_new = real(buf4[i, j])
        (isfinite(ax_new) && isfinite(ay_new) && isfinite(ex_new) && isfinite(ey_new)) ||
            _throw_maxwell_overflow("2D EM update", T)
        Ax[i, j] = ax_new
        Ay[i, j] = ay_new
        Ex_perp[i, j] = ex_new
        Ey_perp[i, j] = ey_new
    end
    return nothing
end

# Exact 2D electrostatic potential kick Φ_phi(τ). When `reuse_potential` is true, reuses
# `data.ϕ` from the preceding phase kick without recomputing the density or solving Poisson.
function _maxwell_2d_step_phi!(st::CoadjointMaxwellState2D{T},
        data::_MaxwellFourier2DWorkspaceData{T},
        τ_sub::T, reuse_potential::Bool = false) where {T <: Union{Float32, Float64}}
    basis = st.basis
    U = st.U
    Λ = st.Λ
    q = st.q
    hbar = basis.hbar
    Nx, Ny, R = size(U)
    ϕ = data.ϕ
    G_phase = data.G_phase

    if !reuse_potential
        inv_hxhy = inv(basis.hx * basis.hy)
        buf1 = data.buf1
        hat1 = data.hat1
        hat2 = data.hat2
        @inbounds for j in 1:Ny, i in 1:Nx

            s = zero(T)
            for a in 1:R
                s += Λ[a] * abs2(U[i, j, a])
            end
            buf1[i, j] = Complex{T}(s * inv_hxhy)
        end
        mul!(hat1, data.plan_f2, buf1)
        G_hat = basis.G_hat
        @inbounds for j in 1:Ny, i in 1:Nx

            hat2[i, j] = (q * G_hat[i, j]) * hat1[i, j]
        end
        mul!(buf1, data.plan_b2, hat2)
        @inbounds for j in 1:Ny, i in 1:Nx

            ϕ[i, j] = real(buf1[i, j])
        end
    end

    @inbounds for j in 1:Ny, i in 1:Nx

        ϕij = ϕ[i, j]
        θ = -(τ_sub * (q * ϕij)) / hbar
        isfinite(θ) || _throw_maxwell_phase_overflow("2D Fourier potential kick", T)
        G_phase[i, j] = cis(θ)
    end
    @inbounds for a in 1:R, j in 1:Ny, i in 1:Nx
        U[i, j, a] *= G_phase[i, j]
    end
    return nothing
end

@inline _axis_bar(data::_MaxwellFourier2DWorkspaceData, ::Val{1}) = (data.Ax_bar, data.Jx0)
@inline _axis_bar(data::_MaxwellFourier2DWorkspaceData, ::Val{2}) = (data.Ay_bar, data.Jy0)
@inline _axis_peierls_phase(data::_MaxwellFourier2DWorkspaceData, ::Val{1}) = data.Gx_phase
@inline _axis_peierls_phase(data::_MaxwellFourier2DWorkspaceData, ::Val{2}) = data.Gy_phase
@inline _axis_current(data::_MaxwellFourier2DWorkspaceData, ::Val{1}) = data.ΔQx
@inline _axis_current(data::_MaxwellFourier2DWorkspaceData, ::Val{2}) = data.ΔQy
@inline _axis_plans(data::_MaxwellFourier2DWorkspaceData, ::Val{1}) = (
    data.plan_fx_2d, data.plan_bx_2d, data.plan_fx_U, data.plan_bx_U)
@inline _axis_plans(data::_MaxwellFourier2DWorkspaceData, ::Val{2}) = (
    data.plan_fy_2d, data.plan_by_2d, data.plan_fy_U, data.plan_by_U)

# Peierls gauge decomposition along one axis for the substep: A = A_bar + ∂ λ, storing A_bar
# and cis(q λ / ħ) in that axis's workspace buffer. k_d1 = 0 drops the Nyquist mode of A along
# the axis, which the Leray projection removes.
function _maxwell_2d_prepare_peierls!(st::CoadjointMaxwellState2D{T},
        data::_MaxwellFourier2DWorkspaceData{T},
        axis::Val) where {T <: Union{Float32, Float64}}
    basis = st.basis
    q = st.q
    hbar = basis.hbar
    Nx, Ny = basis.Nx, basis.Ny
    A = _axis_field(st, axis)
    A_bar, _ = _axis_bar(data, axis)
    G_axis = _axis_peierls_phase(data, axis)
    buf1, buf2 = data.buf1, data.buf2
    hat1, hat2 = data.hat1, data.hat2
    plan_f, plan_b, _, _ = _axis_plans(data, axis)
    k_d1 = _axis_k_d1(basis, axis)
    name = _axis_name(axis)

    _peierls_lambda_2d!(A_bar, buf2, buf1, hat1, hat2, plan_f, plan_b, k_d1, A, axis)
    @inbounds for j in 1:Ny, i in 1:Nx

        θ_g = _peierls_gauge_phase_2d(q, real(buf2[i, j]), hbar)
        isfinite(θ_g) || _throw_maxwell_phase_overflow("2D Peierls gauge $name", T)
        G_axis[i, j] = cis(θ_g)
    end
    return nothing
end

# Apply the exact 2D Leray projection to the summed substep currents (data.ΔQx, data.ΔQy)
# and subtract the projected vector from (st.Ex_perp, st.Ey_perp).
function _maxwell_2d_apply_leray!(st::CoadjointMaxwellState2D{T},
        data::_MaxwellFourier2DWorkspaceData{T}) where {T <: Union{Float32, Float64}}
    basis = st.basis
    Nx, Ny = basis.Nx, basis.Ny
    ΔQx, ΔQy = data.ΔQx, data.ΔQy
    buf1, buf2 = data.buf1, data.buf2
    hat1, hat2, hat3, hat4 = data.hat1, data.hat2, data.hat3, data.hat4

    @inbounds for j in 1:Ny, i in 1:Nx

        buf1[i, j] = Complex{T}(ΔQx[i, j])
        buf2[i, j] = Complex{T}(ΔQy[i, j])
    end
    mul!(hat1, data.plan_f2, buf1)
    mul!(hat2, data.plan_f2, buf2)
    @inbounds for j in 1:Ny, i in 1:Nx

        pxx, pxy, pyy = _maxwell_leray_2d(basis, i, j)
        hx = hat1[i, j]
        hy = hat2[i, j]
        hat3[i, j] = pxx * hx + pxy * hy
        hat4[i, j] = pxy * hx + pyy * hy
    end
    mul!(buf1, data.plan_b2, hat3)
    mul!(buf2, data.plan_b2, hat4)
    Ex_perp, Ey_perp = st.Ex_perp, st.Ey_perp
    @inbounds for j in 1:Ny, i in 1:Nx

        ex_new = Ex_perp[i, j] - real(buf1[i, j])
        ey_new = Ey_perp[i, j] - real(buf2[i, j])
        (isfinite(ex_new) && isfinite(ey_new)) ||
            _throw_maxwell_overflow("2D Fourier E_perp update", T)
        Ex_perp[i, j] = ex_new
        Ey_perp[i, j] = ey_new
    end
    return nothing
end

# Exact 1D Peierls gauge-covariant kinetic flow along the axis, accumulating its continuity
# current into the axis's current buffer: Φ_x(τ) for `axis = Val(1)`, Φ_y(τ) for `axis = Val(2)`.
# Reads the Peierls decomposition prepared for `axis` by `_maxwell_2d_prepare_peierls!`.
function _maxwell_2d_step_axis!(st::CoadjointMaxwellState2D{T},
        data::_MaxwellFourier2DWorkspaceData{T},
        τ_sub::T, ωp2::T, diamagnetic::Bool, axis::Val) where {T <: Union{Float32, Float64}}
    basis = st.basis
    U = st.U
    Λ = st.Λ
    A = _axis_field(st, axis)
    q = st.q
    hbar = basis.hbar
    Nx, Ny, R = size(U)
    N_along, N_across = _axis_lengths(basis, axis)
    inv_hxhy = inv(basis.hx * basis.hy)
    name = _axis_name(axis)

    U_tmp = data.U_tmp
    n0 = data.n0
    A_bar, J0 = _axis_bar(data, axis)
    G_phase = _axis_peierls_phase(data, axis)
    ΔQ = _axis_current(data, axis)
    buf1, buf2 = data.buf1, data.buf2
    hat1, hat2 = data.hat1, data.hat2
    plan_f, plan_b, plan_f_U, plan_b_U = _axis_plans(data, axis)
    k_d1 = _axis_k_d1(basis, axis)

    # 1. Pre-step density n0 and gauge-transformed orbitals U_tmp = conj(G) * U
    #    (with Landau-x gauge factor G_xy along x when B0 != 0)
    has_B0 = !iszero(data.B0)
    G_xy = data.G_xy
    if has_B0 && axis === Val(1)
        @inbounds for j in 1:Ny, i in 1:Nx

            g_conj = conj(G_phase[i, j]) * G_xy[i, j]
            s = zero(T)
            for a in 1:R
                u = U[i, j, a]
                s += Λ[a] * abs2(u)
                U_tmp[i, j, a] = g_conj * u
            end
            n0[i, j] = s * inv_hxhy
        end
    else
        @inbounds for j in 1:Ny, i in 1:Nx

            g_conj = conj(G_phase[i, j])
            s = zero(T)
            for a in 1:R
                u = U[i, j, a]
                s += Λ[a] * abs2(u)
                U_tmp[i, j, a] = g_conj * u
            end
            n0[i, j] = s * inv_hxhy
        end
    end

    # 2. 1D FFT along the axis, exact k = 0 current J0 across it, and kinetic phase advance
    mul!(U_tmp, plan_f_U, U_tmp)
    v_grid = _axis_v(basis, axis)
    fac_J0 = q / _axis_strip(basis, axis)
    qB0 = q * data.B0
    Vmax_axis = (T(π) * hbar) / (axis === Val(1) ? basis.hx : basis.hy)
    across_grid = axis === Val(1) ? basis.y : basis.x
    across_a = axis === Val(1) ? first(basis.y_domain) : first(basis.x_domain)

    @inbounds for t in 1:N_across
        qAb = if has_B0
            if axis === Val(1)
                q * A_bar[t] - qB0 * (across_grid[t] - across_a)
            else
                q * A_bar[t] + qB0 * (across_grid[t] - across_a)
            end
        else
            q * A_bar[t]
        end
        s_t = zero(T)
        for l in 1:N_along
            i, j = _along(axis, l, t)
            v_raw = v_grid[l] - qAb
            v1 = has_B0 ? _wrap_brillouin(v_raw, Vmax_axis) : v_raw
            isfinite(v1) || _throw_maxwell_phase_overflow("2D Fourier kinetic $name", T)
            iszero(v1) && continue
            θ = -(τ_sub * ((v1 * T(0.5)) * v1)) / hbar
            isfinite(θ) || _throw_maxwell_phase_overflow("2D Fourier kinetic $name", T)
            p = cis(θ)
            s_ij = zero(T)
            for a in 1:R
                u = U_tmp[i, j, a]
                s_ij += Λ[a] * abs2(u)
                U_tmp[i, j, a] = u * p
            end
            s_t += v1 * s_ij
        end
        J0[t] = fac_J0 * s_t
    end

    # 3. Inverse 1D FFT along the axis, post-step density n1, and restore gauge U = G * U_tmp
    mul!(U_tmp, plan_b_U, U_tmp)
    if has_B0 && axis === Val(1)
        @inbounds for j in 1:Ny, i in 1:Nx

            g_ij = G_phase[i, j] * conj(G_xy[i, j])
            s = zero(T)
            for a in 1:R
                u = U_tmp[i, j, a]
                s += Λ[a] * abs2(u)
                U[i, j, a] = g_ij * u
            end
            n1_ij = s * inv_hxhy
            isfinite(n1_ij) ||
                _throw_maxwell_overflow("2D Fourier post-step density $name", T)
            buf1[i, j] = Complex{T}(n1_ij - n0[i, j])
        end
    else
        @inbounds for j in 1:Ny, i in 1:Nx

            g_ij = G_phase[i, j]
            s = zero(T)
            for a in 1:R
                u = U_tmp[i, j, a]
                s += Λ[a] * abs2(u)
                U[i, j, a] = g_ij * u
            end
            n1_ij = s * inv_hxhy
            isfinite(n1_ij) ||
                _throw_maxwell_overflow("2D Fourier post-step density $name", T)
            buf1[i, j] = Complex{T}(n1_ij - n0[i, j])
        end
    end

    # 4. Exact closed-form time-integrated current ΔQ from ∂ ΔQ + q(n1 - n0) = 0 along the axis
    mul!(hat1, plan_f, buf1)
    @inbounds for t in 1:N_across
        dc_val = τ_sub * J0[t]
        isfinite(dc_val) || _throw_maxwell_overflow("2D Fourier current $name DC", T)
        i1, j1 = _along(axis, 1, t)
        hat2[i1, j1] = Complex{T}(dc_val)
        for l in 2:N_along
            i, j = _along(axis, l, t)
            k = k_d1[l]
            if iszero(k)
                hat2[i, j] = zero(Complex{T})
            else
                hat2[i, j] = _current_mode_2d(q, k, hat1[i, j])
            end
        end
    end
    mul!(buf2, plan_b, hat2)

    τ_ωp2 = diamagnetic ? τ_sub * ωp2 : zero(T)
    isfinite(τ_ωp2) || _throw_maxwell_overflow("2D Fourier diamagnetic $name", T)
    @inbounds for j in 1:Ny, i in 1:Nx

        dq = real(buf2[i, j])
        if diamagnetic
            dq += τ_ωp2 * A[i, j]
        end
        q_sum = ΔQ[i, j] + dq
        isfinite(q_sum) || _throw_maxwell_overflow("2D Fourier current $name", T)
        ΔQ[i, j] = q_sum
    end
    return nothing
end

# Peierls–Coulomb kinetic sweeps Φ_x(τ/2) ∘ Φ_y(τ) ∘ Φ_x(τ/2) with summed Leray projection.
# With B0 ≠ 0, runs n = max(1, ⌈2 |q B0 τ|⌉) cyclotron subcycles with interior adjacent
# Φ_x(δ/2) ∘ Φ_x(δ/2) merged into Φ_x(δ), where δ = τ / n.
function _maxwell_2d_kinetic_sweeps!(st::CoadjointMaxwellState2D{T},
        data::_MaxwellFourier2DWorkspaceData{T},
        τ_sub::T, ωp2::T, diamagnetic::Bool) where {T <: Union{Float32, Float64}}
    half_τ = T(0.5) * τ_sub
    _maxwell_2d_prepare_peierls!(st, data, Val(1))
    _maxwell_2d_prepare_peierls!(st, data, Val(2))
    fill!(data.ΔQx, zero(T))
    fill!(data.ΔQy, zero(T))
    if iszero(data.B0)
        _maxwell_2d_step_axis!(st, data, half_τ, ωp2, diamagnetic, Val(1))
        _maxwell_2d_step_axis!(st, data, τ_sub, ωp2, diamagnetic, Val(2))
        _maxwell_2d_step_axis!(st, data, half_τ, ωp2, diamagnetic, Val(1))
    else
        θ_cyc = abs((st.q * data.B0) * τ_sub)
        isfinite(θ_cyc) || _throw_maxwell_phase_overflow("2D cyclotron subcycle", T)
        n_cyc_f = ceil(θ_cyc / T(0.5))
        (isfinite(n_cyc_f) && n_cyc_f < T(typemax(Int))) ||
            _throw_maxwell_phase_overflow("2D cyclotron subcycle", T)
        n_cyc = max(1, Int(n_cyc_f))
        δ = τ_sub / T(n_cyc)
        half_δ = T(0.5) * δ
        _maxwell_2d_step_axis!(st, data, half_δ, ωp2, diamagnetic, Val(1))
        _maxwell_2d_step_axis!(st, data, δ, ωp2, diamagnetic, Val(2))
        for _ in 2:n_cyc
            _maxwell_2d_step_axis!(st, data, δ, ωp2, diamagnetic, Val(1))
            _maxwell_2d_step_axis!(st, data, δ, ωp2, diamagnetic, Val(2))
        end
        _maxwell_2d_step_axis!(st, data, half_δ, ωp2, diamagnetic, Val(1))
    end
    _maxwell_2d_apply_leray!(st, data)
    return nothing
end

# Symmetric 4-piece Peierls–Coulomb Strang substep:
# Φ_EM(τ/2) ∘ Φ_phi(τ/2) ∘ Φ_x(τ/2) ∘ Φ_y(τ) ∘ Φ_x(τ/2) ∘ Φ_phi(τ/2) ∘ Φ_EM(τ/2).
function _maxwell_2d_strang_substep!(st::CoadjointMaxwellState2D{T},
        data::_MaxwellFourier2DWorkspaceData{T},
        τ_sub::T, ωp2::T, diamagnetic::Bool,
        reuse_potential::Bool = false) where {T <: Union{Float32, Float64}}
    isfinite(τ_sub) || _throw_maxwell_overflow("2D substep", T)
    half_τ = T(0.5) * τ_sub
    _maxwell_2d_step_EM!(st, data, half_τ, ωp2, diamagnetic)
    _maxwell_2d_step_phi!(st, data, half_τ, reuse_potential)
    _maxwell_2d_kinetic_sweeps!(st, data, τ_sub, ωp2, diamagnetic)
    _maxwell_2d_step_phi!(st, data, half_τ, false)
    _maxwell_2d_step_EM!(st, data, half_τ, ωp2, diamagnetic)
    return nothing
end

function _coadjoint_maxwell_step_2d_impl!(st::CoadjointMaxwellState2D{T},
        method::CoadjointMaxwellSplitting,
        ws::CoadjointMaxwellWorkspace{T, CoadjointFourierBasis2D{T}},
        τ_T::T) where {T <: Union{Float32, Float64}}
    data = ws.data
    dia = method.diamagnetic
    copyto!(data.U_backup, st.U)
    copyto!(data.Ax_backup, st.Ax)
    copyto!(data.Ay_backup, st.Ay)
    copyto!(data.Ex_perp_backup, st.Ex_perp)
    copyto!(data.Ey_perp_backup, st.Ey_perp)
    try
        ωp2 = dia ? _maxwell_2d_plasma_freq2(st) : zero(T)
        if method.order == 2
            _maxwell_2d_strang_substep!(st, data, τ_T, ωp2, dia, false)
        else
            # Φ_phi and Φ_EM act on disjoint arrays (U vs A, E_perp) and commute identically,
            # so each Yoshida junction collapses to one Φ_phi and one Φ_EM of (w1 + w0) τ / 2.
            w1, w0 = _yoshida_weights(T)
            τ1 = w1 * τ_T
            τ0 = w0 * τ_T
            (isfinite(τ1) && isfinite(τ0)) || _throw_maxwell_overflow("2D substep", T)
            half_τ1 = T(0.5) * τ1
            τ_mid = T(0.5) * ((w1 + w0) * τ_T)
            _maxwell_2d_step_EM!(st, data, half_τ1, ωp2, dia)
            _maxwell_2d_step_phi!(st, data, half_τ1, false)
            _maxwell_2d_kinetic_sweeps!(st, data, τ1, ωp2, dia)
            _maxwell_2d_step_phi!(st, data, τ_mid, false)
            _maxwell_2d_step_EM!(st, data, τ_mid, ωp2, dia)
            _maxwell_2d_kinetic_sweeps!(st, data, τ0, ωp2, dia)
            _maxwell_2d_step_phi!(st, data, τ_mid, false)
            _maxwell_2d_step_EM!(st, data, τ_mid, ωp2, dia)
            _maxwell_2d_kinetic_sweeps!(st, data, τ1, ωp2, dia)
            _maxwell_2d_step_phi!(st, data, half_τ1, false)
            _maxwell_2d_step_EM!(st, data, half_τ1, ωp2, dia)
        end
        all(isfinite, st.U) || _throw_maxwell_overflow("2D Fourier orbital update", T)
    catch
        copyto!(st.U, data.U_backup)
        copyto!(st.Ax, data.Ax_backup)
        copyto!(st.Ay, data.Ay_backup)
        copyto!(st.Ex_perp, data.Ex_perp_backup)
        copyto!(st.Ey_perp, data.Ey_perp_backup)
        rethrow()
    end
    return st
end

@doc raw"""
    coadjoint_maxwell_step!(st::CoadjointMaxwellState2D, method::CoadjointMaxwellSplitting, ws::CoadjointMaxwellWorkspace, τ::Real) -> st
    coadjoint_maxwell_step!(st::CoadjointMaxwellState2D, method::CoadjointMaxwellSplitting, τ::Real) -> st

Advance the 2D2V coadjoint-orbit Vlasov–Maxwell state `st` in place by one step of length `τ`
using the 4-piece exact-Lie–Poisson Peierls–Coulomb splitting
``\mathcal{H} = \mathcal{H}_{\mathrm{EM}}^{\mathrm{dia}} + \mathcal{H}_\phi + \mathcal{H}_x^{\mathrm{dia}} + \mathcal{H}_y^{\mathrm{dia}}``
(`method.order ∈ (2, 4)`, `method.diamagnetic ∈ (true, false)`) and preallocated workspace `ws`,
returning `st`. The three-argument convenience form allocates a temporary
[`CoadjointMaxwellWorkspace`](@ref).

Before any write, validates the length of `st.Λ`, workspace compatibility (basis kind, element
type, grid size, domains, `hbar`, charge `q`, external magnetic field `B0`, and rank), finiteness
and non-`Bool` type of `τ`, finiteness of `method.tol` in `T = eltype(st)`, finiteness of `st.U`,
`st.Λ`, `st.Ax`, `st.Ay`, `st.Ex_perp`, `st.Ey_perp`, and non-negativity of `st.Λ`. Throws
`DimensionMismatch` if `st.Λ` has been resized and `ArgumentError` on all other invalid inputs.
A zero step (`τ == 0`) returns `st` unchanged; negative `τ` steps backward in time.

Recomputes ``\omega_p^2 = q^2 \sum \Lambda / (L_x L_y)`` dynamically from `st.Λ` on each step,
uses the full `basis.k2` (including Nyquist modes) in ``\Phi_{\mathrm{EM}}``, and Leray-projects
the summed substep discrete continuity current ``(\Delta Q_x, \Delta Q_y)`` onto
``\nabla \cdot E_\perp = 0`` with the projection of the kinetic constructor, which keeps the
x-Nyquist mode of `Ex_perp` and the y-Nyquist mode of `Ey_perp` out of the currents; a state
without these modes and without the x-Nyquist mode of `Ax` and the y-Nyquist mode of `Ay` keeps
none of them. If any phase evaluation, field update, or orbital transform
overflows, rolls back all five mutable fields (`U`, `Ax`, `Ay`, `Ex_perp`, `Ey_perp`) to their
exact pre-step values and throws `ErrorException`.

With `B0 ≠ 0`, each Strang substep of length `τ_s` runs its x and y sweeps as
`max(1, ⌈2 |q B0| τ_s⌉)` cyclotron subcycles, so the cost of a step grows linearly with
`|q B0| τ`, without a bound.

Every substep evaluates in plain `T` arithmetic without rescaling intermediate quantities: each
phase is `θ = -(τ * value) / ħ` with the Yoshida weight folded into `τ`, and ``\omega_p^2``,
the Poisson product `q * G_hat`, the currents, FFTs and density sums are plain `T` products. A
step, state, or basis whose values approach `floatmin(T)` or `floatmax(T)` can therefore
underflow or overflow; an overflow throws and rolls back as above.
"""
function coadjoint_maxwell_step!(st::CoadjointMaxwellState2D{T},
        method::CoadjointMaxwellSplitting, ws::CoadjointMaxwellWorkspace,
        τ::Real) where {T <: Union{Float32, Float64}}
    _check_maxwell_workspace_2d(st, ws, "coadjoint_maxwell_step!")
    !(τ isa Bool) || throw(ArgumentError(
        "coadjoint_maxwell_step!: step τ must be a real number, got Bool $τ"))
    τ_T = _finite_step(τ, T)
    _resolve_coadjoint_tol(method.tol, T, "coadjoint_maxwell_step!")
    _check_maxwell_2d_state_finite(st, "coadjoint_maxwell_step!")
    iszero(τ_T) && return st
    return _coadjoint_maxwell_step_2d_impl!(st, method, ws, τ_T)
end

function coadjoint_maxwell_step!(
        st::CoadjointMaxwellState2D, method::CoadjointMaxwellSplitting, τ::Real)
    return coadjoint_maxwell_step!(st, method, CoadjointMaxwellWorkspace(st), τ)
end

# Whether an array holds a `Bool` entry (or a `Complex` with a `Bool` part), which the state
# constructors refuse; a concrete non-`Bool` element type answers without a scan.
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
