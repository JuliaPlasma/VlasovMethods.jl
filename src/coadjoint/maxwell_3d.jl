function _check_maxwell_3d_dims(basis::CoadjointFourierBasis3D,
        U::AbstractArray{<:Any, 4}, Λ::AbstractVector,
        Ax::AbstractArray{<:Any, 3}, Ay::AbstractArray{<:Any, 3},
        Az::AbstractArray{<:Any, 3}, Ex_perp::AbstractArray{<:Any, 3},
        Ey_perp::AbstractArray{<:Any, 3}, Ez_perp::AbstractArray{<:Any, 3},
        context::AbstractString, prefix::AbstractString)
    Nx, Ny, Nz = basis.Nx, basis.Ny, basis.Nz
    (size(U, 1) == Nx && size(U, 2) == Ny && size(U, 3) == Nz) || throw(DimensionMismatch(
        "$context: $(prefix)U has spatial size " *
        "($(size(U, 1)), $(size(U, 2)), $(size(U, 3))), expected ($Nx, $Ny, $Nz)"))
    R = size(U, 4)
    length(Λ) == R || throw(DimensionMismatch(
        "$context: $(prefix)Λ has length $(length(Λ)), expected $R"))
    size(Ax) == (Nx, Ny, Nz) || throw(DimensionMismatch(
        "$context: $(prefix)Ax has size $(size(Ax)), expected ($Nx, $Ny, $Nz)"))
    size(Ay) == (Nx, Ny, Nz) || throw(DimensionMismatch(
        "$context: $(prefix)Ay has size $(size(Ay)), expected ($Nx, $Ny, $Nz)"))
    size(Az) == (Nx, Ny, Nz) || throw(DimensionMismatch(
        "$context: $(prefix)Az has size $(size(Az)), expected ($Nx, $Ny, $Nz)"))
    size(Ex_perp) == (Nx, Ny, Nz) || throw(DimensionMismatch(
        "$context: $(prefix)Ex_perp has size $(size(Ex_perp)), expected ($Nx, $Ny, $Nz)"))
    size(Ey_perp) == (Nx, Ny, Nz) || throw(DimensionMismatch(
        "$context: $(prefix)Ey_perp has size $(size(Ey_perp)), expected ($Nx, $Ny, $Nz)"))
    size(Ez_perp) == (Nx, Ny, Nz) || throw(DimensionMismatch(
        "$context: $(prefix)Ez_perp has size $(size(Ez_perp)), expected ($Nx, $Ny, $Nz)"))
    N_tot = length(basis)
    1 <= R <= N_tot || throw(ArgumentError(
        "$context: rank R = $R must lie in 1:$N_tot"))
    return nothing
end

function _leray_project_3d!(vx::Array{T, 3}, vy::Array{T, 3}, vz::Array{T, 3},
        vhx::Array{Complex{T}, 3}, vhy::Array{Complex{T}, 3}, vhz::Array{Complex{T}, 3},
        plan_f3, plan_b3,
        basis::CoadjointFourierBasis3D{T}) where {T <: Union{Float32, Float64}}
    Nx, Ny, Nz = basis.Nx, basis.Ny, basis.Nz
    @inbounds for l in 1:Nz, j in 1:Ny, i in 1:Nx
        vhx[i, j, l] = Complex{T}(vx[i, j, l])
        vhy[i, j, l] = Complex{T}(vy[i, j, l])
        vhz[i, j, l] = Complex{T}(vz[i, j, l])
    end
    mul!(vhx, plan_f3, vhx)
    mul!(vhy, plan_f3, vhy)
    mul!(vhz, plan_f3, vhz)
    kx_d1, ky_d1, kz_d1 = basis.kx_d1, basis.ky_d1, basis.kz_d1
    k2_d1 = basis.k2_d1
    nx_nyq, ny_nyq, nz_nyq = Nx ÷ 2 + 1, Ny ÷ 2 + 1, Nz ÷ 2 + 1
    @inbounds for l in 1:Nz
        kzl = kz_d1[l]
        for j in 1:Ny
            kyj = ky_d1[j]
            for i in 1:Nx
                kd2 = k2_d1[i, j, l]
                if kd2 > zero(T)
                    kxi = kx_d1[i]
                    kn = sqrt(kd2)
                    ux = kxi / kn
                    uy = kyj / kn
                    uz = kzl / kn
                    dot_u = ux * vhx[i, j, l] + uy * vhy[i, j, l] + uz * vhz[i, j, l]
                    vhx[i, j, l] -= ux * dot_u
                    vhy[i, j, l] -= uy * dot_u
                    vhz[i, j, l] -= uz * dot_u
                end
                # The Nyquist-zeroed first derivative cannot see the Nyquist mode of a component
                # along its own axis, so the Peierls substeps would not couple it to the orbitals
                i == nx_nyq && (vhx[i, j, l] = zero(Complex{T}))
                j == ny_nyq && (vhy[i, j, l] = zero(Complex{T}))
                l == nz_nyq && (vhz[i, j, l] = zero(Complex{T}))
            end
        end
    end
    mul!(vhx, plan_b3, vhx)
    mul!(vhy, plan_b3, vhy)
    mul!(vhz, plan_b3, vhz)
    @inbounds for l in 1:Nz, j in 1:Ny, i in 1:Nx
        vx[i, j, l] = real(vhx[i, j, l])
        vy[i, j, l] = real(vhy[i, j, l])
        vz[i, j, l] = real(vhz[i, j, l])
    end
    return nothing
end

function _leray_project_3d_pair!(basis::CoadjointFourierBasis3D{T},
        Ax::Array{T, 3}, Ay::Array{T, 3}, Az::Array{T, 3},
        Ex::Array{T, 3}, Ey::Array{T, 3}, Ez::Array{T, 3}) where {T <:
                                                                  Union{Float32, Float64}}
    Nx, Ny, Nz = basis.Nx, basis.Ny, basis.Nz
    buf1 = Array{Complex{T}, 3}(undef, Nx, Ny, Nz)
    buf2 = Array{Complex{T}, 3}(undef, Nx, Ny, Nz)
    buf3 = Array{Complex{T}, 3}(undef, Nx, Ny, Nz)
    plan_f3 = plan_fft!(buf1)
    plan_b3 = plan_ifft!(buf1)
    _leray_project_3d!(Ax, Ay, Az, buf1, buf2, buf3, plan_f3, plan_b3, basis)
    _leray_project_3d!(Ex, Ey, Ez, buf1, buf2, buf3, plan_f3, plan_b3, basis)
    return nothing
end

function _div_3d_hat_max!(div_buf::Array{Complex{T}, 3},
        vhx::Array{Complex{T}, 3}, vhy::Array{Complex{T}, 3}, vhz::Array{Complex{T}, 3},
        plan_b3, basis::CoadjointFourierBasis3D{T}) where {T <: Union{Float32, Float64}}
    Nx, Ny, Nz = basis.Nx, basis.Ny, basis.Nz
    kx_d1, ky_d1, kz_d1 = basis.kx_d1, basis.ky_d1, basis.kz_d1
    @inbounds for l in 1:Nz
        kzl = kz_d1[l]
        for j in 1:Ny
            kyj = ky_d1[j]
            for i in 1:Nx
                s = kx_d1[i] * vhx[i, j, l] + kyj * vhy[i, j, l] + kzl * vhz[i, j, l]
                div_buf[i, j, l] = Complex{T}(-imag(s), real(s))
            end
        end
    end
    mul!(div_buf, plan_b3, div_buf)
    dmax = zero(T)
    @inbounds for val in div_buf
        dmax = max(dmax, abs(real(val)))
    end
    return dmax
end

function _curl_3d_hat!(Ahx::Array{Complex{T}, 3}, Ahy::Array{Complex{T}, 3},
        Ahz::Array{Complex{T}, 3},
        basis::CoadjointFourierBasis3D{T}) where {T <: Union{Float32, Float64}}
    Nx, Ny, Nz = basis.Nx, basis.Ny, basis.Nz
    kx_d1, ky_d1, kz_d1 = basis.kx_d1, basis.ky_d1, basis.kz_d1
    @inbounds for l in 1:Nz
        kzl = kz_d1[l]
        for j in 1:Ny
            kyj = ky_d1[j]
            for i in 1:Nx
                kxi = kx_d1[i]
                ax = Ahx[i, j, l]
                ay = Ahy[i, j, l]
                az = Ahz[i, j, l]
                sx = kyj * az - kzl * ay
                sy = kzl * ax - kxi * az
                sz = kxi * ay - kyj * ax
                Ahx[i, j, l] = Complex{T}(-imag(sx), real(sx))
                Ahy[i, j, l] = Complex{T}(-imag(sy), real(sy))
                Ahz[i, j, l] = Complex{T}(-imag(sz), real(sz))
            end
        end
    end
    return nothing
end

function _validate_maxwell_3d_state(basis::CoadjointFourierBasis3D{T},
        @nospecialize(U::AbstractArray{<:Number, 4}), @nospecialize(Λ::AbstractVector{<:Real}),
        @nospecialize(Ax::AbstractArray{<:Real, 3}), @nospecialize(Ay::AbstractArray{
            <:Real, 3}),
        @nospecialize(Az::AbstractArray{<:Real, 3}), @nospecialize(Ex_perp::AbstractArray{
            <:Real, 3}),
        @nospecialize(Ey_perp::AbstractArray{<:Real, 3}), @nospecialize(Ez_perp::AbstractArray{
            <:Real, 3}),
        @nospecialize(q::Real), project_coulomb::Bool)::Tuple{
        T, Array{Complex{T}, 4}, Vector{T}, Array{T, 3}, Array{T, 3}, Array{T, 3},
        Array{T, 3}, Array{T, 3}, Array{T, 3}} where {T <: Union{Float32, Float64}}
    Base.require_one_based_indexing(U, Λ, Ax, Ay, Az, Ex_perp, Ey_perp, Ez_perp)
    _check_maxwell_3d_dims(basis, U, Λ, Ax, Ay, Az, Ex_perp, Ey_perp, Ez_perp,
        "CoadjointMaxwellState3D", "")
    q_T = _validate_charge_2d(T, q, "CoadjointMaxwellState3D")
    !_has_bool_numeric_entry(U) || throw(ArgumentError(
        "CoadjointMaxwellState3D: U entries must be numeric, not Bool"))
    !_has_bool_real_entry(Λ) || throw(ArgumentError(
        "CoadjointMaxwellState3D: Λ entries must be real numbers, not Bool"))
    !_has_bool_real_entry(Ax) || throw(ArgumentError(
        "CoadjointMaxwellState3D: Ax entries must be real numbers, not Bool"))
    !_has_bool_real_entry(Ay) || throw(ArgumentError(
        "CoadjointMaxwellState3D: Ay entries must be real numbers, not Bool"))
    !_has_bool_real_entry(Az) || throw(ArgumentError(
        "CoadjointMaxwellState3D: Az entries must be real numbers, not Bool"))
    !_has_bool_real_entry(Ex_perp) || throw(ArgumentError(
        "CoadjointMaxwellState3D: Ex_perp entries must be real numbers, not Bool"))
    !_has_bool_real_entry(Ey_perp) || throw(ArgumentError(
        "CoadjointMaxwellState3D: Ey_perp entries must be real numbers, not Bool"))
    !_has_bool_real_entry(Ez_perp) || throw(ArgumentError(
        "CoadjointMaxwellState3D: Ez_perp entries must be real numbers, not Bool"))
    U_T = Array{Complex{T}, 4}(U)
    Λ_T = Vector{T}(Λ)
    Ax_T = Array{T, 3}(Ax)
    Ay_T = Array{T, 3}(Ay)
    Az_T = Array{T, 3}(Az)
    Ex_T = Array{T, 3}(Ex_perp)
    Ey_T = Array{T, 3}(Ey_perp)
    Ez_T = Array{T, 3}(Ez_perp)
    all(isfinite, U_T) || throw(ArgumentError(
        "CoadjointMaxwellState3D: U contains non-finite entries in Complex{$T}"))
    all(isfinite, Λ_T) || throw(ArgumentError(
        "CoadjointMaxwellState3D: Λ contains non-finite entries in $T"))
    all(>=(zero(T)), Λ_T) || throw(ArgumentError(
        "CoadjointMaxwellState3D: Λ entries must be non-negative in $T"))
    all(isfinite, Ax_T) || throw(ArgumentError(
        "CoadjointMaxwellState3D: Ax contains non-finite entries in $T"))
    all(isfinite, Ay_T) || throw(ArgumentError(
        "CoadjointMaxwellState3D: Ay contains non-finite entries in $T"))
    all(isfinite, Az_T) || throw(ArgumentError(
        "CoadjointMaxwellState3D: Az contains non-finite entries in $T"))
    all(isfinite, Ex_T) || throw(ArgumentError(
        "CoadjointMaxwellState3D: Ex_perp contains non-finite entries in $T"))
    all(isfinite, Ey_T) || throw(ArgumentError(
        "CoadjointMaxwellState3D: Ey_perp contains non-finite entries in $T"))
    all(isfinite, Ez_T) || throw(ArgumentError(
        "CoadjointMaxwellState3D: Ez_perp contains non-finite entries in $T"))
    if project_coulomb
        _leray_project_3d_pair!(basis, Ax_T, Ay_T, Az_T, Ex_T, Ey_T, Ez_T)
        (all(isfinite, Ax_T) && all(isfinite, Ay_T) && all(isfinite, Az_T) &&
         all(isfinite, Ex_T) && all(isfinite, Ey_T) && all(isfinite, Ez_T)) ||
            throw(ArgumentError(
                "CoadjointMaxwellState3D: Coulomb-gauge Leray projection produced non-finite entries in $T"))
    end
    return q_T, U_T, Λ_T, Ax_T, Ay_T, Az_T, Ex_T, Ey_T, Ez_T
end

@doc raw"""
    CoadjointMaxwellState3D{T <: Union{Float32, Float64}}

Exact full-3D positive phase-space density operator on a rank-``R`` coadjoint orbit of
``\mathrm{U}(N_x N_y N_z)`` coupled to 3D Coulomb-gauge electromagnetic fields
``(A_x, A_y, A_z, E_{\perp,x}, E_{\perp,y}, E_{\perp,z})`` over a
[`CoadjointFourierBasis3D`](@ref) in floating-point precision `T ∈ {Float32, Float64}`:

```math
\rho = U_{\mathrm{mat}} \Lambda U_{\mathrm{mat}}^\dagger , \qquad
\Lambda = \operatorname{diag}(\Lambda_1, \dots, \Lambda_R) \ge 0 , \qquad
\nabla \cdot A = \nabla \cdot E_\perp = 0 ,
```

with ``-\Delta \phi = q(n - \bar{n})``, ``E = -\nabla\phi + E_\perp``, and
``B = \nabla \times A`` (``\nabla \cdot B = 0``).

The type does not subtype `DistributionFunction`, because it provides no pointwise evaluation of
the distribution function.

Fields:

  - `basis::CoadjointFourierBasis3D{T}` (`const`): 3D periodic Fourier spectral basis;
  - `q::T` (`const`): particle charge (finite and nonzero, default `-one(T)`);
  - `B0::T` (`const`): uniform external magnetic field ``\mathbf{B}_0 = B_0 \hat{\mathbf{z}}``
    (finite; default `zero(T)`); nonzero `B0` requires periodic Dirac flux quantisation
    ``q B_0 L_x L_y / (2\pi \hbar) \in \mathbb{Z} \setminus \{0\}`` (see
    [`coadjoint_magnetic_hbar`](@ref));
  - `U::Array{Complex{T}, 4}`: `Nx × Ny × Nz × R` orbital tensor;
  - `Λ::Vector{T}`: length-`R` vector of non-negative orbital weights;
  - `Ax::Array{T, 3}`, `Ay::Array{T, 3}`, `Az::Array{T, 3}`: `Nx × Ny × Nz` Coulomb-gauge vector
    potential components;
  - `Ex_perp::Array{T, 3}`, `Ey_perp::Array{T, 3}`, `Ez_perp::Array{T, 3}`: `Nx × Ny × Nz`
    solenoidal transverse electric field components.

    CoadjointMaxwellState3D(basis, U, Λ, Ax, Ay, Az, Ex_perp, Ey_perp, Ez_perp;
        q = -one(T), B0 = zero(T), project_coulomb = false)

Direct constructor copying all mutable inputs into fresh typed arrays in `T` / `Complex{T}`.
Throws `DimensionMismatch` on shape mismatches and `ArgumentError` on non-1-based arrays,
`R ∉ 1:length(basis)`, zero, `Bool`, or non-finite `q`, `Bool`, negative, or non-finite `Λ`, or
`Bool` or non-finite entries in `U`, `Ax`, `Ay`, `Az`, `Ex_perp`, `Ey_perp`, or `Ez_perp`, or a
`B0` that is `Bool`, non-finite, nonzero but zero in `T`, or not verifiably flux-quantised in
`T`. When
`project_coulomb = true`, applies the exact 3D Leray projection onto
``\nabla \cdot A = \nabla \cdot E_\perp = 0``, which also removes the x-Nyquist mode of `Ax` and
`Ex_perp`, the y-Nyquist mode of `Ay` and `Ey_perp`, and the z-Nyquist mode of `Az` and `Ez_perp`
that the Nyquist-zeroed first derivative cannot see; when `project_coulomb = false` (default),
keeps the supplied fields unchanged, so supply divergence-free fields without these modes. It does
not check or enforce orbital orthonormality (``U_{\mathrm{mat}}^\dagger U_{\mathrm{mat}} = I_R``):
supply orthonormal columns when `Λ` is to hold the spectrum of `ρ`.

    CoadjointMaxwellState3D(basis, fx, fy, fz, Ax, Ay, Az, Ex_perp, Ey_perp, Ez_perp;
        q = -one(T), rmax = length(basis), rtol = T(1e-10),
        rescale_mass = true, project_coulomb = true)

Separable positive-factorisation constructor for
``f_0(x, y, z, p_x, p_y, p_z) = f_x(x, p_x) f_y(y, p_y) f_z(z, p_z)`` and initial fields `Ax`,
`Ay`, `Az`, `Ex_perp`, `Ey_perp`, `Ez_perp` (each either an `AbstractArray{<:Real, 3}` of size
`(Nx, Ny, Nz)` or a callable `g(x, y, z)` sampled on `(basis.x[i], basis.y[j], basis.z[l])`).
Builds 1D positive square-root factorisations along each axis in ``O(N_x^3 + N_y^3 + N_z^3)`` time
and selects the top `R ≤ rmax` Kronecker product orbitals
``U_{i, j, l, r} = U_{x, i, a} U_{y, j, b} U_{z, l, c}`` with
``\lambda_{x,a} \lambda_{y,b} \lambda_{z,c} \ge \mathrm{rtol} \cdot \Lambda_1`` (at least one
mode), rescaling `Λ` to preserve total projected mass when `rescale_mass && R < length(basis)`.
Negative values of `fx`, `fy`, `fz` are clipped to zero independently per axis; non-real, `Bool`,
or non-finite values throw `ArgumentError`. An identically zero or non-positive factor or
underflowing weight product yields rank `1` with `Λ = [zero(T)]` and a canonical unit orbital.
When `project_coulomb = true` (default), applies the exact 3D Leray projection to `A` and `E_perp`,
which also removes the Nyquist mode of each component along its own axis. The factors are sampled
at the canonical momenta ``p`` of the basis, with no shift ``v = p - q A``: `A` depends on all
three coordinates, so the shifted distribution is not separable. `f_0` is therefore the
distribution in canonical momentum, unlike the kinetic constructor of
[`CoadjointMaxwellState2D`](@ref), which samples at ``v = p - q A``.

The constructors evaluate in plain `T` arithmetic without rescaling intermediate quantities
(FFTs, SVDs, orbital squares `abs2(U)`), so values near `floatmin(T)` or `floatmax(T)` can
underflow or overflow (K203).
"""
mutable struct CoadjointMaxwellState3D{T <: Union{Float32, Float64}}
    const basis::CoadjointFourierBasis3D{T}
    const q::T
    const B0::T
    U::Array{Complex{T}, 4}
    Λ::Vector{T}
    Ax::Array{T, 3}
    Ay::Array{T, 3}
    Az::Array{T, 3}
    Ex_perp::Array{T, 3}
    Ey_perp::Array{T, 3}
    Ez_perp::Array{T, 3}

    function CoadjointMaxwellState3D(basis::CoadjointFourierBasis3D{T},
            @nospecialize(U::AbstractArray{<:Number, 4}),
            @nospecialize(Λ::AbstractVector{<:Real}),
            @nospecialize(Ax::AbstractArray{<:Real, 3}),
            @nospecialize(Ay::AbstractArray{<:Real, 3}),
            @nospecialize(Az::AbstractArray{<:Real, 3}),
            @nospecialize(Ex_perp::AbstractArray{<:Real, 3}),
            @nospecialize(Ey_perp::AbstractArray{<:Real, 3}),
            @nospecialize(Ez_perp::AbstractArray{<:Real, 3});
            @nospecialize(q::Real = -one(T)),
            @nospecialize(B0::Real = zero(T)),
            project_coulomb::Bool = false) where {T <: Union{Float32, Float64}}
        q_T, U_T, Λ_T, Ax_T, Ay_T, Az_T, Ex_T, Ey_T, Ez_T = _validate_maxwell_3d_state(
            basis, U, Λ, Ax, Ay, Az, Ex_perp, Ey_perp, Ez_perp, q, project_coulomb)
        B0_T = _validate_magnetic_field_2d(
            T, basis.Lx, basis.Ly, basis.hbar, q_T, B0, "CoadjointMaxwellState3D")
        return new{T}(basis, q_T, B0_T, U_T, Λ_T, Ax_T, Ay_T, Az_T, Ex_T, Ey_T, Ez_T)
    end
end

Base.eltype(::Type{CoadjointMaxwellState3D{T}}) where {T} = T
Base.eltype(::CoadjointMaxwellState3D{T}) where {T} = T
Base.size(st::CoadjointMaxwellState3D) = size(st.U)
Base.size(st::CoadjointMaxwellState3D, dim::Integer) = size(st.U, dim)

function _check_maxwell_3d_shape(
        st::CoadjointMaxwellState3D, context::AbstractString)
    return _check_maxwell_3d_dims(
        st.basis, st.U, st.Λ, st.Ax, st.Ay, st.Az,
        st.Ex_perp, st.Ey_perp, st.Ez_perp, context, "st.")
end

function _init_maxwell_3d_field(basis::CoadjointFourierBasis3D{T},
        @nospecialize(vals::AbstractArray{<:Real, 3}),
        name::AbstractString) where {T <: Union{Float32, Float64}}
    Base.require_one_based_indexing(vals)
    size(vals) == (basis.Nx, basis.Ny, basis.Nz) || throw(DimensionMismatch(
        "CoadjointMaxwellState3D: $name has size $(size(vals)), " *
        "expected ($(basis.Nx), $(basis.Ny), $(basis.Nz))"))
    !_has_bool_real_entry(vals) || throw(ArgumentError(
        "CoadjointMaxwellState3D: $name entries must be real numbers, not Bool"))
    out = Array{T, 3}(vals)
    all(isfinite, out) || throw(ArgumentError(
        "CoadjointMaxwellState3D: $name contains non-finite entries in $T"))
    return out
end

function _init_maxwell_3d_field(basis::CoadjointFourierBasis3D{T},
        @nospecialize(vals::AbstractArray),
        name::AbstractString) where {T <: Union{Float32, Float64}}
    ndims(vals) == 3 || throw(DimensionMismatch(
        "CoadjointMaxwellState3D: $name must be a 3D array of size " *
        "($(basis.Nx), $(basis.Ny), $(basis.Nz)), got $(ndims(vals))D array of size $(size(vals))"))
    throw(ArgumentError(
        "CoadjointMaxwellState3D: $name must have real entries, got $(typeof(vals))"))
end

function _init_maxwell_3d_field(basis::CoadjointFourierBasis3D{T},
        @nospecialize(g), name::AbstractString) where {T <: Union{Float32, Float64}}
    applicable(g, basis.x[1], basis.y[1], basis.z[1]) || throw(ArgumentError(
        "CoadjointMaxwellState3D: $name must be an AbstractArray{<:Real, 3} or callable g(x, y, z), " *
        "got $(typeof(g))"))
    Nx, Ny, Nz = basis.Nx, basis.Ny, basis.Nz
    out = Array{T, 3}(undef, Nx, Ny, Nz)
    for l in 1:Nz
        zl = basis.z[l]
        for j in 1:Ny
            yj = basis.y[j]
            for i in 1:Nx
                xi = basis.x[i]
                raw = g(xi, yj, zl)
                (raw isa Real && !(raw isa Bool)) || throw(ArgumentError(
                    "CoadjointMaxwellState3D: $name returned non-real or Bool value $raw at ($xi, $yj, $zl)"))
                v = convert(T, raw)
                isfinite(v) || throw(ArgumentError(
                    "CoadjointMaxwellState3D: $name returned non-finite value $raw at ($xi, $yj, $zl)"))
                out[i, j, l] = v
            end
        end
    end
    return out
end

function _build_maxwell_positive_factor_1d_3d(::Type{T}, grid::Vector{T},
        v::Vector{T}, h::T, hv::T, @nospecialize(f1d),
        axis_name::AbstractString) where {T <: Union{Float32, Float64}}
    applicable(f1d, grid[1], v[1]) || throw(ArgumentError(
        "CoadjointMaxwellState3D: f$axis_name must be callable as f(coord, vel), got $(typeof(f1d))"))
    N = length(grid)
    sqrt_hhv = sqrt(h) * sqrt(hv)
    A = zeros(Complex{T}, N, N)
    @inbounds for m in 1:N
        vm = v[m]
        for i in 1:N
            f_raw = f1d(grid[i], vm)
            (f_raw isa Real && !(f_raw isa Bool)) || throw(ArgumentError(
                "CoadjointMaxwellState3D: f$axis_name must return a real number, got $(typeof(f_raw)) $f_raw"))
            fv = convert(T, f_raw)
            isfinite(fv) || throw(ArgumentError(
                "CoadjointMaxwellState3D: f$axis_name returned non-finite value $f_raw " *
                "at ($(grid[i]), $vm)"))
            if fv > zero(T)
                phase = cispi(T(2 * mod((i - 1) * (m - 1), N)) / T(N))
                A[i, m] = (sqrt_hhv * sqrt(fv)) * phase
            end
        end
    end
    return A
end

function CoadjointMaxwellState3D(basis::CoadjointFourierBasis3D{T},
        @nospecialize(fx), @nospecialize(fy), @nospecialize(fz),
        @nospecialize(Ax_init), @nospecialize(Ay_init), @nospecialize(Az_init),
        @nospecialize(Ex_perp_init), @nospecialize(Ey_perp_init),
        @nospecialize(Ez_perp_init);
        @nospecialize(q::Real = -one(T)),
        @nospecialize(rmax::Integer = length(basis)),
        @nospecialize(rtol::Real = T(1e-10)),
        rescale_mass::Bool = true,
        project_coulomb::Bool = true) where {T <: Union{Float32, Float64}}
    N_tot = length(basis)
    !(rmax isa Bool) && 1 <= rmax <= N_tot || throw(ArgumentError(
        "CoadjointMaxwellState3D: rmax = $rmax must be an integer in 1:$N_tot"))
    !(rtol isa Bool) || throw(ArgumentError(
        "CoadjointMaxwellState3D: rtol must be a real number, got Bool $rtol"))
    rtol_T = convert(T, rtol)
    isfinite(rtol_T) && rtol_T >= zero(T) || throw(ArgumentError(
        "CoadjointMaxwellState3D: rtol must be finite and ≥ 0 in $T, got $rtol"))
    q_T = _validate_charge_2d(T, q, "CoadjointMaxwellState3D")

    Ax = _init_maxwell_3d_field(basis, Ax_init, "Ax_init")
    Ay = _init_maxwell_3d_field(basis, Ay_init, "Ay_init")
    Az = _init_maxwell_3d_field(basis, Az_init, "Az_init")
    Ex_perp = _init_maxwell_3d_field(basis, Ex_perp_init, "Ex_perp_init")
    Ey_perp = _init_maxwell_3d_field(basis, Ey_perp_init, "Ey_perp_init")
    Ez_perp = _init_maxwell_3d_field(basis, Ez_perp_init, "Ez_perp_init")

    if project_coulomb
        _leray_project_3d_pair!(basis, Ax, Ay, Az, Ex_perp, Ey_perp, Ez_perp)
        (all(isfinite, Ax) && all(isfinite, Ay) && all(isfinite, Az) &&
         all(isfinite, Ex_perp) && all(isfinite, Ey_perp) && all(isfinite, Ez_perp)) ||
            throw(ArgumentError(
                "CoadjointMaxwellState3D: Coulomb-gauge Leray projection produced non-finite entries in $T"))
    end

    Ax_f = _build_maxwell_positive_factor_1d_3d(
        T, basis.x, basis.vx, basis.hx, basis.hvx, fx, "x")
    Ay_f = _build_maxwell_positive_factor_1d_3d(
        T, basis.y, basis.vy, basis.hy, basis.hvy, fy, "y")
    Az_f = _build_maxwell_positive_factor_1d_3d(
        T, basis.z, basis.vz, basis.hz, basis.hvz, fz, "z")

    Fx = svd!(Ax_f)
    Fy = svd!(Ay_f)
    Fz = svd!(Az_f)
    Λx_all = Fx.S .^ 2
    Λy_all = Fy.S .^ 2
    Λz_all = Fz.S .^ 2

    if iszero(Λx_all[1]) || iszero(Λy_all[1]) || iszero(Λz_all[1])
        return CoadjointMaxwellState3D(
            basis, _canonical_unit_orbital_3d(basis), zeros(T, 1),
            Ax, Ay, Az, Ex_perp, Ey_perp, Ez_perp; q = q_T, project_coulomb = false)
    end

    r_x = max(1, count(>=(rtol_T * Λx_all[1]), Λx_all))
    r_y = max(1, count(>=(rtol_T * Λy_all[1]), Λy_all))
    r_z = max(1, count(>=(rtol_T * Λz_all[1]), Λz_all))

    triples = Vector{Tuple{T, Int, Int, Int}}(undef, r_x * r_y * r_z)
    idx = 0
    @inbounds for c in 1:r_z
        lz = Λz_all[c]
        for b in 1:r_y
            lyz = Λy_all[b] * lz
            for a in 1:r_x
                idx += 1
                triples[idx] = (Λx_all[a] * lyz, a, b, c)
            end
        end
    end
    sort!(triples; by = p -> (-p[1], p[2], p[3], p[4]))

    if iszero(triples[1][1])
        return CoadjointMaxwellState3D(
            basis, _canonical_unit_orbital_3d(basis), zeros(T, 1),
            Ax, Ay, Az, Ex_perp, Ey_perp, Ez_perp; q = q_T, project_coulomb = false)
    end

    thresh = rtol_T * triples[1][1]
    r_tol = max(1, count(p -> p[1] >= thresh, triples))
    R = min(Int(rmax), r_tol)

    Nx, Ny, Nz = basis.Nx, basis.Ny, basis.Nz
    Ux = Fx.U
    Uy = Fy.U
    Uz = Fz.U
    U_sel = Array{Complex{T}, 4}(undef, Nx, Ny, Nz, R)
    Λ_sel = Vector{T}(undef, R)
    @inbounds for r in 1:R
        w, a, b, c = triples[r]
        Λ_sel[r] = w
        for l in 1:Nz
            uz_lc = Uz[l, c]
            for j in 1:Ny
                uyz = Uy[j, b] * uz_lc
                for i in 1:Nx
                    U_sel[i, j, l, r] = Ux[i, a] * uyz
                end
            end
        end
    end
    if rescale_mass && R < N_tot
        Λ_sel .*= ((sum(Λx_all) * sum(Λy_all)) * sum(Λz_all)) / sum(Λ_sel)
    end
    return CoadjointMaxwellState3D(
        basis, U_sel, Λ_sel, Ax, Ay, Az, Ex_perp, Ey_perp, Ez_perp;
        q = q_T, project_coulomb = false)
end

@doc raw"""
    coadjoint_landau_maxwell_state(basis::CoadjointFourierBasis3D{T}, g_xyz, F_perp, F_vz,
        Ax_init, Ay_init, Az_init, Ex_perp_init, Ey_perp_init, Ez_perp_init;
        q = -one(T), B0 = zero(T), drift = (zero(T), zero(T)),
        rmax = length(basis), rtol = T(1e-10), rescale_mass = true,
        project_coulomb = true)

Construct a positive rank-`R` 3D3V [`CoadjointMaxwellState3D`](@ref) in the exact discrete
Landau–Fourier eigenbasis (via [`coadjoint_landau_distribution`](@ref)) coupled to initial
3D Coulomb-gauge electromagnetic fields under a uniform external magnetic field
``\mathbf{B}_0 = B_0 \hat{\mathbf{z}}``.
"""
function coadjoint_landau_maxwell_state(basis::CoadjointFourierBasis3D{T},
        @nospecialize(g_xyz), @nospecialize(F_perp), @nospecialize(F_vz),
        @nospecialize(Ax_init), @nospecialize(Ay_init), @nospecialize(Az_init),
        @nospecialize(Ex_perp_init), @nospecialize(Ey_perp_init),
        @nospecialize(Ez_perp_init);
        @nospecialize(q::Real = -one(T)),
        @nospecialize(B0::Real = zero(T)),
        drift::Tuple{Real, Real} = (zero(T), zero(T)),
        @nospecialize(rmax::Integer = length(basis)),
        @nospecialize(rtol::Real = T(1e-10)),
        rescale_mass::Bool = true,
        project_coulomb::Bool = true) where {T <: Union{Float32, Float64}}
    d = coadjoint_landau_distribution(basis, g_xyz, F_perp, F_vz;
        q, B0, drift, rmax, rtol, rescale_mass)
    Ax = _init_maxwell_3d_field(basis, Ax_init, "Ax_init")
    Ay = _init_maxwell_3d_field(basis, Ay_init, "Ay_init")
    Az = _init_maxwell_3d_field(basis, Az_init, "Az_init")
    Ex_perp = _init_maxwell_3d_field(basis, Ex_perp_init, "Ex_perp_init")
    Ey_perp = _init_maxwell_3d_field(basis, Ey_perp_init, "Ey_perp_init")
    Ez_perp = _init_maxwell_3d_field(basis, Ez_perp_init, "Ez_perp_init")
    if project_coulomb
        _leray_project_3d_pair!(basis, Ax, Ay, Az, Ex_perp, Ey_perp, Ez_perp)
        (all(isfinite, Ax) && all(isfinite, Ay) && all(isfinite, Az) &&
         all(isfinite, Ex_perp) && all(isfinite, Ey_perp) && all(isfinite, Ez_perp)) ||
            throw(ArgumentError(
                "coadjoint_landau_maxwell_state: Coulomb-gauge Leray projection produced non-finite entries in $T"))
    end
    return CoadjointMaxwellState3D(
        basis, d.U, d.Λ, Ax, Ay, Az, Ex_perp, Ey_perp, Ez_perp;
        q = d.q, B0 = d.B0, project_coulomb = false)
end

function _peierls_decompose_x_3d!(G_phase::Array{Complex{T}, 3},
        Ax_bar::Matrix{T}, plan_fx, plan_bx,
        basis::CoadjointFourierBasis3D{T}, q::T,
        Ax::Array{T, 3}) where {T <: Union{Float32, Float64}}
    Nx, Ny, Nz = basis.Nx, basis.Ny, basis.Nz
    @inbounds for l in 1:Nz, j in 1:Ny, i in 1:Nx
        G_phase[i, j, l] = Complex{T}(Ax[i, j, l])
    end
    mul!(G_phase, plan_fx, G_phase)
    invNx = inv(T(Nx))
    kx_d1 = basis.kx_d1
    @inbounds for l in 1:Nz, j in 1:Ny

        Ax_bar[j, l] = real(G_phase[1, j, l]) * invNx
        G_phase[1, j, l] = zero(Complex{T})
        for i in 2:Nx
            ki = kx_d1[i]
            if iszero(ki)
                G_phase[i, j, l] = zero(Complex{T})
            else
                val = G_phase[i, j, l]
                G_phase[i, j, l] = Complex{T}(imag(val) / ki, -real(val) / ki)
            end
        end
    end
    mul!(G_phase, plan_bx, G_phase)
    hbar = basis.hbar
    @inbounds for l in 1:Nz, j in 1:Ny, i in 1:Nx
        G_phase[i, j, l] = cis((q * real(G_phase[i, j, l])) / hbar)
    end
    return nothing
end

function _peierls_decompose_y_3d!(G_phase::Array{Complex{T}, 3},
        Ay_bar::Matrix{T}, plan_fy, plan_by,
        basis::CoadjointFourierBasis3D{T}, q::T,
        Ay::Array{T, 3}) where {T <: Union{Float32, Float64}}
    Nx, Ny, Nz = basis.Nx, basis.Ny, basis.Nz
    @inbounds for l in 1:Nz, j in 1:Ny, i in 1:Nx
        G_phase[i, j, l] = Complex{T}(Ay[i, j, l])
    end
    mul!(G_phase, plan_fy, G_phase)
    invNy = inv(T(Ny))
    ky_d1 = basis.ky_d1
    @inbounds for l in 1:Nz, i in 1:Nx

        Ay_bar[i, l] = real(G_phase[i, 1, l]) * invNy
        G_phase[i, 1, l] = zero(Complex{T})
        for j in 2:Ny
            kj = ky_d1[j]
            if iszero(kj)
                G_phase[i, j, l] = zero(Complex{T})
            else
                val = G_phase[i, j, l]
                G_phase[i, j, l] = Complex{T}(imag(val) / kj, -real(val) / kj)
            end
        end
    end
    mul!(G_phase, plan_by, G_phase)
    hbar = basis.hbar
    @inbounds for l in 1:Nz, j in 1:Ny, i in 1:Nx
        G_phase[i, j, l] = cis((q * real(G_phase[i, j, l])) / hbar)
    end
    return nothing
end

function _peierls_decompose_z_3d!(G_phase::Array{Complex{T}, 3},
        Az_bar::Matrix{T}, plan_fz, plan_bz,
        basis::CoadjointFourierBasis3D{T}, q::T,
        Az::Array{T, 3}) where {T <: Union{Float32, Float64}}
    Nx, Ny, Nz = basis.Nx, basis.Ny, basis.Nz
    @inbounds for l in 1:Nz, j in 1:Ny, i in 1:Nx
        G_phase[i, j, l] = Complex{T}(Az[i, j, l])
    end
    mul!(G_phase, plan_fz, G_phase)
    invNz = inv(T(Nz))
    kz_d1 = basis.kz_d1
    @inbounds for j in 1:Ny, i in 1:Nx

        Az_bar[i, j] = real(G_phase[i, j, 1]) * invNz
        G_phase[i, j, 1] = zero(Complex{T})
        for l in 2:Nz
            kl = kz_d1[l]
            if iszero(kl)
                G_phase[i, j, l] = zero(Complex{T})
            else
                val = G_phase[i, j, l]
                G_phase[i, j, l] = Complex{T}(imag(val) / kl, -real(val) / kl)
            end
        end
    end
    mul!(G_phase, plan_bz, G_phase)
    hbar = basis.hbar
    @inbounds for l in 1:Nz, j in 1:Ny, i in 1:Nx
        G_phase[i, j, l] = cis((q * real(G_phase[i, j, l])) / hbar)
    end
    return nothing
end

function _maxwell_3d_density_poisson!(n::Array{T, 3}, ϕ_buf::Array{Complex{T}, 3},
        ϕ_hat::Array{Complex{T}, 3}, plan_f3, plan_b3,
        st::CoadjointMaxwellState3D{T}) where {T <: Union{Float32, Float64}}
    basis = st.basis
    U = st.U
    Λ = st.Λ
    q = st.q
    Nx, Ny, Nz, R = size(U)
    inv_dV = inv(basis.dV)

    @inbounds for l in 1:Nz, j in 1:Ny, i in 1:Nx
        s = zero(T)
        for a in 1:R
            s += Λ[a] * abs2(U[i, j, l, a])
        end
        nijl = s * inv_dV
        n[i, j, l] = nijl
        ϕ_buf[i, j, l] = Complex{T}(nijl)
    end
    mul!(ϕ_buf, plan_f3, ϕ_buf)
    G_hat = basis.G_hat
    @inbounds for l in 1:Nz, j in 1:Ny, i in 1:Nx
        ph = (q * G_hat[i, j, l]) * ϕ_buf[i, j, l]
        ϕ_hat[i, j, l] = ph
        ϕ_buf[i, j, l] = ph
    end
    mul!(ϕ_buf, plan_b3, ϕ_buf)
    return nothing
end

function _maxwell_3d_weyl_currents(st::CoadjointMaxwellState3D{T},
        n::Array{T, 3}, u_buf::Array{Complex{T}, 3}) where {T <: Union{Float32, Float64}}
    basis = st.basis
    U = st.U
    Λ = st.Λ
    q = st.q
    Nx, Ny, Nz, R = size(U)
    inv_dV = inv(basis.dV)
    vx, vy, vz = basis.vx, basis.vy, basis.vz

    Jx = zeros(T, Nx, Ny, Nz)
    Jy = zeros(T, Nx, Ny, Nz)
    Jz = zeros(T, Nx, Ny, Nz)
    plan_fx = plan_fft!(u_buf, 1)
    plan_bx = plan_ifft!(u_buf, 1)
    plan_fy = plan_fft!(u_buf, 2)
    plan_by = plan_ifft!(u_buf, 2)
    plan_fz = plan_fft!(u_buf, 3)
    plan_bz = plan_ifft!(u_buf, 3)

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
    # With B0 != 0 the kinetic velocity is periodic in the Brillouin zone, so the x and y currents
    # wrap the external and the dynamical shift together after the Peierls transform, as the
    # kinetic substeps and coadjoint_maxwell_invariants do; the wrapped velocity then holds the
    # -q² A n term that the B0 == 0 path subtracts.
    Gx_phase = similar(u_buf, has_B0 ? size(u_buf) : (0, 0, 0))
    Gy_phase = similar(Gx_phase)
    Ax_bar = Matrix{T}(undef, has_B0 ? (Ny, Nz) : (0, 0))
    Ay_bar = Matrix{T}(undef, has_B0 ? (Nx, Nz) : (0, 0))
    if has_B0
        _peierls_decompose_x_3d!(Gx_phase, Ax_bar, plan_fx, plan_bx, basis, q, st.Ax)
        _peierls_decompose_y_3d!(Gy_phase, Ay_bar, plan_fy, plan_by, basis, q, st.Ay)
    end

    for a in 1:R
        la = Λ[a]
        iszero(la) && continue
        fac = (q * la) * inv_dV

        # x kinetic current (Peierls and Landau-x gauge when B0 != 0)
        if has_B0
            @inbounds for l in 1:Nz, j in 1:Ny, i in 1:Nx
                u_buf[i, j, l] = (conj(Gx_phase[i, j, l]) * G_xy[i, j]) * U[i, j, l, a]
            end
            mul!(u_buf, plan_fx, u_buf)
            @inbounds for l in 1:Nz, j in 1:Ny

                qAxb = q * Ax_bar[j, l] - qB0 * (basis.y[j] - ay_dom)
                for i in 1:Nx
                    u_buf[i, j, l] *= _wrap_brillouin(vx[i] - qAxb, Vmax_x)
                end
            end
            mul!(u_buf, plan_bx, u_buf)
            @inbounds for l in 1:Nz, j in 1:Ny, i in 1:Nx
                u_t = (conj(Gx_phase[i, j, l]) * G_xy[i, j]) * U[i, j, l, a]
                Jx[i, j, l] += fac * real(conj(u_t) * u_buf[i, j, l])
            end
        else
            @inbounds for l in 1:Nz, j in 1:Ny, i in 1:Nx
                u_buf[i, j, l] = U[i, j, l, a]
            end
            mul!(u_buf, plan_fx, u_buf)
            @inbounds for l in 1:Nz, j in 1:Ny, i in 1:Nx
                u_buf[i, j, l] *= vx[i]
            end
            mul!(u_buf, plan_bx, u_buf)
            @inbounds for l in 1:Nz, j in 1:Ny, i in 1:Nx
                Jx[i, j, l] += fac * real(conj(U[i, j, l, a]) * u_buf[i, j, l])
            end
        end

        # y kinetic current (Peierls and Landau-y gauge when B0 != 0)
        if has_B0
            @inbounds for l in 1:Nz, j in 1:Ny, i in 1:Nx
                u_buf[i, j, l] = conj(Gy_phase[i, j, l]) * U[i, j, l, a]
            end
            mul!(u_buf, plan_fy, u_buf)
            @inbounds for l in 1:Nz, j in 1:Ny

                vyj = vy[j]
                for i in 1:Nx
                    u_buf[i, j, l] *= _wrap_brillouin(
                        vyj - (q * Ay_bar[i, l] + qB0 * (basis.x[i] - ax_dom)), Vmax_y)
                end
            end
            mul!(u_buf, plan_by, u_buf)
            @inbounds for l in 1:Nz, j in 1:Ny, i in 1:Nx
                u_t = conj(Gy_phase[i, j, l]) * U[i, j, l, a]
                Jy[i, j, l] += fac * real(conj(u_t) * u_buf[i, j, l])
            end
        else
            @inbounds for l in 1:Nz, j in 1:Ny, i in 1:Nx
                u_buf[i, j, l] = U[i, j, l, a]
            end
            mul!(u_buf, plan_fy, u_buf)
            @inbounds for l in 1:Nz, j in 1:Ny

                vyj = vy[j]
                for i in 1:Nx
                    u_buf[i, j, l] *= vyj
                end
            end
            mul!(u_buf, plan_by, u_buf)
            @inbounds for l in 1:Nz, j in 1:Ny, i in 1:Nx
                Jy[i, j, l] += fac * real(conj(U[i, j, l, a]) * u_buf[i, j, l])
            end
        end

        # z canonical momentum current
        @inbounds for l in 1:Nz, j in 1:Ny, i in 1:Nx
            u_buf[i, j, l] = U[i, j, l, a]
        end
        mul!(u_buf, plan_fz, u_buf)
        @inbounds for l in 1:Nz
            vzl = vz[l]
            for j in 1:Ny, i in 1:Nx

                u_buf[i, j, l] *= vzl
            end
        end
        mul!(u_buf, plan_bz, u_buf)
        @inbounds for l in 1:Nz, j in 1:Ny, i in 1:Nx
            Jz[i, j, l] += fac * real(conj(U[i, j, l, a]) * u_buf[i, j, l])
        end
    end

    q2 = q * q
    Ax, Ay, Az = st.Ax, st.Ay, st.Az
    @inbounds for l in 1:Nz, j in 1:Ny, i in 1:Nx
        nijl = n[i, j, l]
        iszero(nijl) && continue
        ax = Ax[i, j, l]
        ay = Ay[i, j, l]
        az = Az[i, j, l]
        has_B0 || iszero(ax) || (Jx[i, j, l] -= q2 * (ax * nijl))
        has_B0 || iszero(ay) || (Jy[i, j, l] -= q2 * (ay * nijl))
        iszero(az) || (Jz[i, j, l] -= q2 * (az * nijl))
    end
    return Jx, Jy, Jz
end

@doc raw"""
    coadjoint_maxwell_fields(st::CoadjointMaxwellState3D{T})

Evaluate the 3D3V Coulomb-gauge electromagnetic fields, spatial density, and Weyl minimal-coupling
currents of `st` in precision `T`, returning
`(; n, ϕ, Ex_long, Ey_long, Ez_long, Ex, Ey, Ez, Bx, By, Bz, Ax, Ay, Az, Ex_perp, Ey_perp, Ez_perp, Jx, Jy, Jz)`
where every field is a fresh `Array{T, 3}` of size `(Nx, Ny, Nz)`:

  - `n`: spatial density ``n(x_i, y_j, z_l) = dV^{-1} \sum_a \Lambda_a |U_{i,j,l,a}|^2``;
  - `ϕ`: zero-mean 3D periodic Poisson potential solving ``-\Delta \phi = q(n - \bar{n})`` on the
    modes without a Nyquist index; a charge mode at a Nyquist index has no potential;
  - `Ex_long`, `Ey_long`, `Ez_long`: longitudinal electric field ``-\nabla \phi`` (using
    `basis.kx_d1`, `basis.ky_d1`, `basis.kz_d1`);
  - `Ex`, `Ey`, `Ez`: total electric field ``E = -\nabla \phi + E_\perp``;
  - `Bx`, `By`, `Bz`: total magnetic field ``B = \nabla \times A + B_0 \hat{\mathbf{z}}`` (using
    `basis.kx_d1`, `basis.ky_d1`, `basis.kz_d1`, so ``\nabla \cdot B = 0`` holds by construction);
  - `Ax`, `Ay`, `Az`, `Ex_perp`, `Ey_perp`, `Ez_perp`: independent copies of the state's
    Coulomb-gauge fields;
  - `Jx`, `Jy`, `Jz`: exact Weyl minimal-coupling currents
    ``J = q \operatorname{Re}\sum_a \Lambda_a U_a^* (v U_a) / dV - q^2 A n``; when `st.B0 ≠ 0`,
    `Jx` and `Jy` instead use the kinetic velocity of the magnetic substeps along `x` and `y`:
    after the Peierls and Landau gauge transforms, ``v_x - q \bar{A}_x + q B_0 (y - a_y)`` and
    ``v_y - q \bar{A}_y - q B_0 (x - a_x)``, each wrapped into the Brillouin zone as a whole, with
    ``\bar{A}_x`` and ``\bar{A}_y`` the means of `Ax` along `x` and of `Ay` along `y`.

Throws `DimensionMismatch` or `ArgumentError` if any mutable field of `st` has been rebound to an
incompatible shape. Every field evaluates in plain `T` arithmetic without rescaling intermediates
(density sums, FFTs, the Poisson product `q * G_hat`, derivative and current products), so a state
or basis whose values approach `floatmin(T)` or `floatmax(T)` can underflow or overflow (K203).
"""
function coadjoint_maxwell_fields(
        st::CoadjointMaxwellState3D{T}) where {T <: Union{Float32, Float64}}
    _check_maxwell_3d_shape(st, "coadjoint_maxwell_fields")
    basis = st.basis
    Nx, Ny, Nz = basis.Nx, basis.Ny, basis.Nz

    n = Array{T, 3}(undef, Nx, Ny, Nz)
    buf1 = Array{Complex{T}, 3}(undef, Nx, Ny, Nz)
    buf2 = Array{Complex{T}, 3}(undef, Nx, Ny, Nz)
    buf3 = Array{Complex{T}, 3}(undef, Nx, Ny, Nz)
    plan_f3 = plan_fft!(buf1)
    plan_b3 = plan_ifft!(buf1)

    _maxwell_3d_density_poisson!(n, buf1, buf2, plan_f3, plan_b3, st)
    ϕ = Array{T, 3}(undef, Nx, Ny, Nz)
    @inbounds for l in 1:Nz, j in 1:Ny, i in 1:Nx
        ϕ[i, j, l] = real(buf1[i, j, l])
    end

    kx_d1, ky_d1, kz_d1 = basis.kx_d1, basis.ky_d1, basis.kz_d1
    Ex_long = Array{T, 3}(undef, Nx, Ny, Nz)
    Ey_long = Array{T, 3}(undef, Nx, Ny, Nz)
    Ez_long = Array{T, 3}(undef, Nx, Ny, Nz)
    Ex = Array{T, 3}(undef, Nx, Ny, Nz)
    Ey = Array{T, 3}(undef, Nx, Ny, Nz)
    Ez = Array{T, 3}(undef, Nx, Ny, Nz)

    @inbounds for l in 1:Nz, j in 1:Ny, i in 1:Nx
        ph = buf2[i, j, l]
        kxi = kx_d1[i]
        buf1[i, j, l] = Complex{T}(kxi * imag(ph), -kxi * real(ph))
    end
    mul!(buf1, plan_b3, buf1)
    @inbounds for l in 1:Nz, j in 1:Ny, i in 1:Nx
        exl = real(buf1[i, j, l])
        Ex_long[i, j, l] = exl
        Ex[i, j, l] = exl + st.Ex_perp[i, j, l]
    end

    @inbounds for l in 1:Nz, j in 1:Ny

        kyj = ky_d1[j]
        for i in 1:Nx
            ph = buf2[i, j, l]
            buf1[i, j, l] = Complex{T}(kyj * imag(ph), -kyj * real(ph))
        end
    end
    mul!(buf1, plan_b3, buf1)
    @inbounds for l in 1:Nz, j in 1:Ny, i in 1:Nx
        eyl = real(buf1[i, j, l])
        Ey_long[i, j, l] = eyl
        Ey[i, j, l] = eyl + st.Ey_perp[i, j, l]
    end

    @inbounds for l in 1:Nz
        kzl = kz_d1[l]
        for j in 1:Ny, i in 1:Nx

            ph = buf2[i, j, l]
            buf1[i, j, l] = Complex{T}(kzl * imag(ph), -kzl * real(ph))
        end
    end
    mul!(buf1, plan_b3, buf1)
    @inbounds for l in 1:Nz, j in 1:Ny, i in 1:Nx
        ezl = real(buf1[i, j, l])
        Ez_long[i, j, l] = ezl
        Ez[i, j, l] = ezl + st.Ez_perp[i, j, l]
    end

    @inbounds for l in 1:Nz, j in 1:Ny, i in 1:Nx
        buf1[i, j, l] = Complex{T}(st.Ax[i, j, l])
        buf2[i, j, l] = Complex{T}(st.Ay[i, j, l])
        buf3[i, j, l] = Complex{T}(st.Az[i, j, l])
    end
    mul!(buf1, plan_f3, buf1)
    mul!(buf2, plan_f3, buf2)
    mul!(buf3, plan_f3, buf3)
    _curl_3d_hat!(buf1, buf2, buf3, basis)
    mul!(buf1, plan_b3, buf1)
    mul!(buf2, plan_b3, buf2)
    mul!(buf3, plan_b3, buf3)
    Bx = Array{T, 3}(undef, Nx, Ny, Nz)
    By = Array{T, 3}(undef, Nx, Ny, Nz)
    Bz = Array{T, 3}(undef, Nx, Ny, Nz)
    @inbounds for l in 1:Nz, j in 1:Ny, i in 1:Nx
        Bx[i, j, l] = real(buf1[i, j, l])
        By[i, j, l] = real(buf2[i, j, l])
        Bz[i, j, l] = real(buf3[i, j, l]) + st.B0
    end

    Jx, Jy, Jz = _maxwell_3d_weyl_currents(st, n, buf1)

    return (; n, ϕ, Ex_long, Ey_long, Ez_long, Ex, Ey, Ez, Bx, By, Bz,
        Ax = copy(st.Ax), Ay = copy(st.Ay), Az = copy(st.Az),
        Ex_perp = copy(st.Ex_perp), Ey_perp = copy(st.Ey_perp),
        Ez_perp = copy(st.Ez_perp), Jx, Jy, Jz)
end

@doc raw"""
    coadjoint_maxwell_invariants(st::CoadjointMaxwellState3D{T})

Compute the exact 3D3V operator and electromagnetic invariants of `st` in precision `T`, returning
a `NamedTuple` with fields `mass`, `energy_kinetic_x`, `energy_kinetic_y`, `energy_kinetic_z`,
`energy_kinetic`, `energy_E_long`, `energy_E_perp`, `energy_B`, `energy`, `purity_casimir`,
`cubic_casimir`, `gauss_error`, `div_B_error`, `div_A_error`, `div_E_perp_error`, and
`max_orthonormality_error`, each of type `T`:

  - exact Peierls gauge-covariant kinetic energies `energy_kinetic_x`, `energy_kinetic_y`,
    `energy_kinetic_z`, with exact sum
    `energy_kinetic == (energy_kinetic_x + energy_kinetic_y) + energy_kinetic_z`;
  - exact 3D periodic Poisson electrostatic energy
    `energy_E_long = T(0.5) * q * dV * sum((n - n_bar) * ϕ)` and transverse electric energy
    `energy_E_perp = T(0.5) * dV * (sum(abs2, Ex_perp) + sum(abs2, Ey_perp) + sum(abs2, Ez_perp))`;
  - Nyquist-consistent magnetic energy
    ``E_B = \frac{dV}{2 N_x N_y N_z} \sum_{i,j,l} k_{i,j,l}^2 (|\hat{A}_{x,i,j,l}|^2 + |\hat{A}_{y,i,j,l}|^2 + |\hat{A}_{z,i,j,l}|^2)``
    using the full `basis.k2`, matching the exact quadratic form conserved by the electromagnetic
    rotation substep;
  - exact additivity `energy == ((energy_kinetic + energy_E_long) + energy_E_perp) + energy_B`;
  - `purity_casimir = Tr((G_ov Λ)^2) / (16π^3 ħ^3)` and
    `cubic_casimir = Tr((G_ov Λ)^3) / (192π^6 ħ^6)`;
  - discrete Gauss residual `gauss_error = max|-Δ ϕ - q n_G|`, where `n_G` is `n` without its
    mean and its Nyquist modes, which `basis.G_hat` gives no potential, solenoidal magnetic
    divergence residual `div_B_error = max|∇ · (∇ × A)|`, Coulomb-gauge divergence residuals
    `div_A_error` and `div_E_perp_error`, and orbital overlap residual
    `max_orthonormality_error = max_{a,b} |(U_mat' * U_mat - I_R)[a, b]|`.

`gauss_error` and `div_B_error` are structural identities. `ϕ` is the Poisson solve of `q n_G`,
and the Gauss residual applies the same `k2` whose inverse gives `ϕ`; `B` is the spectral curl of
`A`, and its divergence applies the same `kx_d1`, `ky_d1`, `kz_d1` to the same array. Both
residuals therefore measure the round-off of an algebraic zero for every state, and detect no
Gauss-law violation and no magnetic monopole. A charge mode at a Nyquist index has no potential,
no longitudinal field and no share of `energy_E_long`.

Throws `DimensionMismatch` or `ArgumentError` if any mutable field of `st` has been rebound to an
incompatible shape. Every quantity evaluates in plain `T` arithmetic without rescaling
intermediates (density sums, FFTs, field squares, Peierls gauge phases, `Λ^2`, `Λ^3`, `ħ^3`,
`ħ^6`), so a state or basis whose values approach `floatmin(T)` or `floatmax(T)` can underflow or
overflow (K203).
"""
function coadjoint_maxwell_invariants(
        st::CoadjointMaxwellState3D{T}) where {T <: Union{Float32, Float64}}
    _check_maxwell_3d_shape(st, "coadjoint_maxwell_invariants")
    basis = st.basis
    U = st.U
    Λ = st.Λ
    q = st.q
    Nx, Ny, Nz, R = size(U)
    dV = basis.dV
    invN = inv((T(Nx) * T(Ny)) * T(Nz))

    n = Array{T, 3}(undef, Nx, Ny, Nz)
    buf1 = Array{Complex{T}, 3}(undef, Nx, Ny, Nz)
    buf2 = Array{Complex{T}, 3}(undef, Nx, Ny, Nz)
    buf3 = Array{Complex{T}, 3}(undef, Nx, Ny, Nz)
    buf4 = Array{Complex{T}, 3}(undef, Nx, Ny, Nz)
    plan_f3 = plan_fft!(buf1)
    plan_b3 = plan_ifft!(buf1)

    _maxwell_3d_density_poisson!(n, buf1, buf2, plan_f3, plan_b3, st)
    k2 = basis.k2
    G_hat = basis.G_hat
    @inbounds for l in 1:Nz, j in 1:Ny, i in 1:Nx
        buf3[i, j, l] = Complex{T}(n[i, j, l])
    end
    mul!(buf3, plan_f3, buf3)
    @inbounds for l in 1:Nz, j in 1:Ny, i in 1:Nx
        buf2[i, j, l] = iszero(G_hat[i, j, l]) ? zero(Complex{T}) :
                        k2[i, j, l] * buf2[i, j, l] - q * buf3[i, j, l]
    end
    mul!(buf2, plan_b3, buf2)

    mass = dV * sum(n)
    n_bar = ((mass / basis.Lx) / basis.Ly) / basis.Lz
    s_ep = zero(T)
    gauss_error = zero(T)
    @inbounds for l in 1:Nz, j in 1:Ny, i in 1:Nx
        s_ep += (n[i, j, l] - n_bar) * real(buf1[i, j, l])
        gauss_error = max(gauss_error, abs(real(buf2[i, j, l])))
    end
    energy_E_long = (T(0.5) * q) * dV * s_ep

    # Exact Peierls gauge-covariant kinetic energies along x, y, and z (reusing buf1 and buf2)
    invNx = inv(T(Nx))
    invNy = inv(T(Ny))
    invNz = inv(T(Nz))
    vx_grid, vy_grid, vz_grid = basis.vx, basis.vy, basis.vz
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

    plan_fx = plan_fft!(buf1, 1)
    plan_bx = plan_ifft!(buf1, 1)
    Ax_bar = Matrix{T}(undef, Ny, Nz)
    _peierls_decompose_x_3d!(buf1, Ax_bar, plan_fx, plan_bx, basis, q, st.Ax)
    energy_kinetic_x = zero(T)
    for a in 1:R
        la = Λ[a]
        iszero(la) && continue
        if has_B0
            @inbounds for l in 1:Nz, j in 1:Ny, i in 1:Nx
                buf2[i, j, l] = (conj(buf1[i, j, l]) * G_xy[i, j]) * U[i, j, l, a]
            end
        else
            @inbounds for l in 1:Nz, j in 1:Ny, i in 1:Nx
                buf2[i, j, l] = conj(buf1[i, j, l]) * U[i, j, l, a]
            end
        end
        mul!(buf2, plan_fx, buf2)
        wx = (T(0.5) * la) * invNx
        if has_B0
            @inbounds for l in 1:Nz, j in 1:Ny

                qAxb = q * Ax_bar[j, l] - qB0 * (basis.y[j] - ay_dom)
                for i in 1:Nx
                    vx = _wrap_brillouin(vx_grid[i] - qAxb, Vmax_x)
                    energy_kinetic_x += wx * (vx * vx) * abs2(buf2[i, j, l])
                end
            end
        else
            @inbounds for l in 1:Nz, j in 1:Ny

                qAxb = q * Ax_bar[j, l]
                for i in 1:Nx
                    vx = vx_grid[i] - qAxb
                    energy_kinetic_x += wx * (vx * vx) * abs2(buf2[i, j, l])
                end
            end
        end
    end

    plan_fy = plan_fft!(buf1, 2)
    plan_by = plan_ifft!(buf1, 2)
    Ay_bar = Matrix{T}(undef, Nx, Nz)
    _peierls_decompose_y_3d!(buf1, Ay_bar, plan_fy, plan_by, basis, q, st.Ay)
    energy_kinetic_y = zero(T)
    for a in 1:R
        la = Λ[a]
        iszero(la) && continue
        @inbounds for l in 1:Nz, j in 1:Ny, i in 1:Nx
            buf2[i, j, l] = conj(buf1[i, j, l]) * U[i, j, l, a]
        end
        mul!(buf2, plan_fy, buf2)
        wy = (T(0.5) * la) * invNy
        if has_B0
            @inbounds for l in 1:Nz, j in 1:Ny

                vyj = vy_grid[j]
                for i in 1:Nx
                    vy = _wrap_brillouin(
                        vyj - (q * Ay_bar[i, l] + qB0 * (basis.x[i] - ax_dom)), Vmax_y)
                    energy_kinetic_y += wy * (vy * vy) * abs2(buf2[i, j, l])
                end
            end
        else
            @inbounds for l in 1:Nz, j in 1:Ny

                vyj = vy_grid[j]
                for i in 1:Nx
                    vy = vyj - q * Ay_bar[i, l]
                    energy_kinetic_y += wy * (vy * vy) * abs2(buf2[i, j, l])
                end
            end
        end
    end

    plan_fz = plan_fft!(buf1, 3)
    plan_bz = plan_ifft!(buf1, 3)
    Az_bar = Matrix{T}(undef, Nx, Ny)
    _peierls_decompose_z_3d!(buf1, Az_bar, plan_fz, plan_bz, basis, q, st.Az)
    energy_kinetic_z = zero(T)
    for a in 1:R
        la = Λ[a]
        iszero(la) && continue
        @inbounds for l in 1:Nz, j in 1:Ny, i in 1:Nx
            buf2[i, j, l] = conj(buf1[i, j, l]) * U[i, j, l, a]
        end
        mul!(buf2, plan_fz, buf2)
        wz = (T(0.5) * la) * invNz
        @inbounds for l in 1:Nz
            vzl = vz_grid[l]
            for j in 1:Ny, i in 1:Nx

                vz = vzl - q * Az_bar[i, j]
                energy_kinetic_z += wz * (vz * vz) * abs2(buf2[i, j, l])
            end
        end
    end
    energy_kinetic = (energy_kinetic_x + energy_kinetic_y) + energy_kinetic_z

    # Electromagnetic field energies (energy_B uses full basis.k2 including Nyquist modes)
    energy_E_perp = T(0.5) * dV *
                    (sum(abs2, st.Ex_perp) + sum(abs2, st.Ey_perp) + sum(abs2, st.Ez_perp))
    @inbounds for l in 1:Nz, j in 1:Ny, i in 1:Nx
        buf1[i, j, l] = Complex{T}(st.Ax[i, j, l])
        buf2[i, j, l] = Complex{T}(st.Ay[i, j, l])
        buf3[i, j, l] = Complex{T}(st.Az[i, j, l])
    end
    mul!(buf1, plan_f3, buf1)
    mul!(buf2, plan_f3, buf2)
    mul!(buf3, plan_f3, buf3)
    eb_sum = zero(T)
    @inbounds for l in 1:Nz, j in 1:Ny, i in 1:Nx
        eb_sum += k2[i, j, l] *
                  (abs2(buf1[i, j, l]) + abs2(buf2[i, j, l]) + abs2(buf3[i, j, l]))
    end
    energy_B = (T(0.5) * (dV * invN)) * eb_sum
    energy = ((energy_kinetic + energy_E_long) + energy_E_perp) + energy_B

    div_A_error = _div_3d_hat_max!(buf4, buf1, buf2, buf3, plan_b3, basis)
    _curl_3d_hat!(buf1, buf2, buf3, basis)
    div_B_error = _div_3d_hat_max!(buf4, buf1, buf2, buf3, plan_b3, basis)

    @inbounds for l in 1:Nz, j in 1:Ny, i in 1:Nx
        buf1[i, j, l] = Complex{T}(st.Ex_perp[i, j, l])
        buf2[i, j, l] = Complex{T}(st.Ey_perp[i, j, l])
        buf3[i, j, l] = Complex{T}(st.Ez_perp[i, j, l])
    end
    mul!(buf1, plan_f3, buf1)
    mul!(buf2, plan_f3, buf2)
    mul!(buf3, plan_f3, buf3)
    div_E_perp_error = _div_3d_hat_max!(buf4, buf1, buf2, buf3, plan_b3, basis)

    U_mat = reshape(U, Nx * Ny * Nz, R)
    G_ov = adjoint(U_mat) * U_mat
    purity_casimir, cubic_casimir = _casimirs_3d(G_ov, Λ, basis.hbar)
    max_orthonormality_error = _max_gram_error(G_ov)

    return (; mass, energy_kinetic_x, energy_kinetic_y, energy_kinetic_z, energy_kinetic,
        energy_E_long, energy_E_perp, energy_B, energy,
        purity_casimir, cubic_casimir, gauss_error,
        div_B_error, div_A_error, div_E_perp_error, max_orthonormality_error)
end

struct _Fourier3DMaxwellWorkspaceData{
    T <: Union{Float32, Float64},
    PFX, PBX, PFY, PBY, PFZ, PBZ, PF3, PB3, PFX3, PBX3, PFY3, PBY3, PFZ3, PBZ3
}
    B0::T
    G_xy::Matrix{Complex{T}}
    U_tmp::Array{Complex{T}, 4}
    n0::Array{T, 3}
    Ax_bar::Matrix{T}
    Ay_bar::Matrix{T}
    Az_bar::Matrix{T}
    Jx0::Matrix{T}
    Jy0::Matrix{T}
    Jz0::Matrix{T}
    G_phase::Array{Complex{T}, 3}
    buf1::Array{Complex{T}, 3}
    buf2::Array{Complex{T}, 3}
    buf3::Array{Complex{T}, 3}
    buf4::Array{Complex{T}, 3}
    hat1::Array{Complex{T}, 3}
    hat2::Array{Complex{T}, 3}
    hat3::Array{Complex{T}, 3}
    hat4::Array{Complex{T}, 3}
    U_backup::Array{Complex{T}, 4}
    Ax_backup::Array{T, 3}
    Ay_backup::Array{T, 3}
    Az_backup::Array{T, 3}
    Ex_perp_backup::Array{T, 3}
    Ey_perp_backup::Array{T, 3}
    Ez_perp_backup::Array{T, 3}
    plan_fx_U::PFX
    plan_bx_U::PBX
    plan_fy_U::PFY
    plan_by_U::PBY
    plan_fz_U::PFZ
    plan_bz_U::PBZ
    plan_f3::PF3
    plan_b3::PB3
    plan_fx_3d::PFX3
    plan_bx_3d::PBX3
    plan_fy_3d::PFY3
    plan_by_3d::PBY3
    plan_fz_3d::PFZ3
    plan_bz_3d::PBZ3
end

function _build_maxwell_3d_workspace_data(
        basis::CoadjointFourierBasis3D{T}, R::Int,
        q::T, B0::T) where {T <: Union{Float32, Float64}}
    Nx, Ny, Nz = basis.Nx, basis.Ny, basis.Nz
    G_xy = _build_landau_gauge_xy(
        T, basis.x, basis.y, first(basis.x_domain), first(basis.y_domain),
        q, B0, basis.hbar)
    U_tmp = zeros(Complex{T}, Nx, Ny, Nz, R)
    n0 = Array{T, 3}(undef, Nx, Ny, Nz)
    Ax_bar = Matrix{T}(undef, Ny, Nz)
    Ay_bar = Matrix{T}(undef, Nx, Nz)
    Az_bar = Matrix{T}(undef, Nx, Ny)
    Jx0 = Matrix{T}(undef, Ny, Nz)
    Jy0 = Matrix{T}(undef, Nx, Nz)
    Jz0 = Matrix{T}(undef, Nx, Ny)
    G_phase = zeros(Complex{T}, Nx, Ny, Nz)
    buf1 = zeros(Complex{T}, Nx, Ny, Nz)
    buf2 = zeros(Complex{T}, Nx, Ny, Nz)
    buf3 = zeros(Complex{T}, Nx, Ny, Nz)
    buf4 = zeros(Complex{T}, Nx, Ny, Nz)
    hat1 = zeros(Complex{T}, Nx, Ny, Nz)
    hat2 = zeros(Complex{T}, Nx, Ny, Nz)
    hat3 = zeros(Complex{T}, Nx, Ny, Nz)
    hat4 = zeros(Complex{T}, Nx, Ny, Nz)
    U_backup = Array{Complex{T}, 4}(undef, Nx, Ny, Nz, R)
    Ax_backup = Array{T, 3}(undef, Nx, Ny, Nz)
    Ay_backup = Array{T, 3}(undef, Nx, Ny, Nz)
    Az_backup = Array{T, 3}(undef, Nx, Ny, Nz)
    Ex_perp_backup = Array{T, 3}(undef, Nx, Ny, Nz)
    Ey_perp_backup = Array{T, 3}(undef, Nx, Ny, Nz)
    Ez_perp_backup = Array{T, 3}(undef, Nx, Ny, Nz)

    plan_fx_U = plan_fft!(U_tmp, 1)
    plan_bx_U = plan_ifft!(U_tmp, 1)
    plan_fy_U = plan_fft!(U_tmp, 2)
    plan_by_U = plan_ifft!(U_tmp, 2)
    plan_fz_U = plan_fft!(U_tmp, 3)
    plan_bz_U = plan_ifft!(U_tmp, 3)
    plan_f3 = plan_fft(buf1)
    plan_b3 = plan_ifft(hat1)
    plan_fx_3d = plan_fft(buf1, 1)
    plan_bx_3d = plan_ifft(hat1, 1)
    plan_fy_3d = plan_fft(buf1, 2)
    plan_by_3d = plan_ifft(hat1, 2)
    plan_fz_3d = plan_fft(buf1, 3)
    plan_bz_3d = plan_ifft(hat1, 3)

    return _Fourier3DMaxwellWorkspaceData(
        B0, G_xy, U_tmp, n0, Ax_bar, Ay_bar, Az_bar, Jx0, Jy0, Jz0, G_phase,
        buf1, buf2, buf3, buf4, hat1, hat2, hat3, hat4,
        U_backup, Ax_backup, Ay_backup, Az_backup,
        Ex_perp_backup, Ey_perp_backup, Ez_perp_backup,
        plan_fx_U, plan_bx_U, plan_fy_U, plan_by_U, plan_fz_U, plan_bz_U,
        plan_f3, plan_b3,
        plan_fx_3d, plan_bx_3d, plan_fy_3d, plan_by_3d, plan_fz_3d, plan_bz_3d)
end

function CoadjointMaxwellWorkspace(basis::CoadjointFourierBasis3D{T}, rank::Integer;
        q::Real = -one(T), B0::Real = zero(T)) where {T <: Union{Float32, Float64}}
    N_tot = length(basis)
    !(rank isa Bool) && 1 <= rank <= N_tot || throw(ArgumentError(
        "CoadjointMaxwellWorkspace: rank must lie in 1:$N_tot, got $rank"))
    r = Int(rank)
    q_T = _validate_charge_2d(T, q, "CoadjointMaxwellWorkspace")
    B0_T = _validate_magnetic_field_2d(
        T, basis.Lx, basis.Ly, basis.hbar, q_T, B0, "CoadjointMaxwellWorkspace")
    data = _build_maxwell_3d_workspace_data(basis, r, q_T, B0_T)
    return CoadjointMaxwellWorkspace(basis, q_T, r, data)
end

function CoadjointMaxwellWorkspace(
        st::CoadjointMaxwellState3D{T}) where {T <: Union{Float32, Float64}}
    _check_maxwell_3d_shape(st, "CoadjointMaxwellWorkspace")
    return CoadjointMaxwellWorkspace(st.basis, size(st.U, 4); q = st.q, B0 = st.B0)
end

function _check_maxwell_workspace_3d(st::CoadjointMaxwellState3D{TS},
        ws::CoadjointMaxwellWorkspace{TW},
        context::AbstractString = "coadjoint_maxwell_step!") where {TS, TW}
    _check_maxwell_3d_shape(st, context)
    if !(ws.basis isa CoadjointFourierBasis3D)
        throw(ArgumentError(
            "$context: workspace basis kind ($(nameof(typeof(ws.basis)))) does not match " *
            "state basis kind (CoadjointFourierBasis3D)"))
    end
    TS === TW || throw(ArgumentError(
        "$context: workspace element type $TW does not match state element type $TS"))
    ws.data isa _Fourier3DMaxwellWorkspaceData{TS} || throw(ArgumentError(
        "$context: workspace data type ($(typeof(ws.data))) is incompatible with " *
        "CoadjointFourierBasis3D{$TS}"))
    (ws.basis.Nx == st.basis.Nx && ws.basis.Ny == st.basis.Ny &&
     ws.basis.Nz == st.basis.Nz) || throw(ArgumentError(
        "$context: workspace grid size ($(ws.basis.Nx), $(ws.basis.Ny), $(ws.basis.Nz)) " *
        "does not match state grid size ($(st.basis.Nx), $(st.basis.Ny), $(st.basis.Nz))"))
    ws.basis.x_domain == st.basis.x_domain || throw(ArgumentError(
        "$context: workspace x_domain $(ws.basis.x_domain) does not match " *
        "state x_domain $(st.basis.x_domain)"))
    ws.basis.y_domain == st.basis.y_domain || throw(ArgumentError(
        "$context: workspace y_domain $(ws.basis.y_domain) does not match " *
        "state y_domain $(st.basis.y_domain)"))
    ws.basis.z_domain == st.basis.z_domain || throw(ArgumentError(
        "$context: workspace z_domain $(ws.basis.z_domain) does not match " *
        "state z_domain $(st.basis.z_domain)"))
    ws.basis.hbar == st.basis.hbar || throw(ArgumentError(
        "$context: workspace hbar $(ws.basis.hbar) does not match " *
        "state hbar $(st.basis.hbar)"))
    ws.q == st.q || throw(ArgumentError(
        "$context: workspace charge q = $(ws.q) does not match state charge q = $(st.q)"))
    ws.data.B0 == st.B0 || throw(ArgumentError(
        "$context: workspace magnetic field B0 = $(ws.data.B0) does not match state magnetic field B0 = $(st.B0)"))
    R = size(st.U, 4)
    ws.n_cols == R || throw(ArgumentError(
        "$context: workspace rank $(ws.n_cols) does not match state rank $R"))
    return nothing
end

function _check_maxwell_3d_state_finite(
        st::CoadjointMaxwellState3D{T}, context::AbstractString) where {T}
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
    all(isfinite, st.Az) || throw(ArgumentError(
        "$context: st.Az contains non-finite entries"))
    all(isfinite, st.Ex_perp) || throw(ArgumentError(
        "$context: st.Ex_perp contains non-finite entries"))
    all(isfinite, st.Ey_perp) || throw(ArgumentError(
        "$context: st.Ey_perp contains non-finite entries"))
    all(isfinite, st.Ez_perp) || throw(ArgumentError(
        "$context: st.Ez_perp contains non-finite entries"))
    return nothing
end

function _maxwell_3d_plasma_freq2(
        st::CoadjointMaxwellState3D{T}) where {T <: Union{Float32, Float64}}
    mass_Λ = zero(T)
    @inbounds for lc in st.Λ
        mass_Λ += lc
    end
    iszero(mass_Λ) && return zero(T)
    vol = (st.basis.Lx * st.basis.Ly) * st.basis.Lz
    ωp2 = ((st.q * st.q) * mass_Λ) / vol
    isfinite(ωp2) || _throw_maxwell_overflow("3D plasma frequency squared", T)
    return ωp2
end

function _maxwell_3d_rotate_pair!(A_arr::Array{T, 3}, E_arr::Array{T, 3},
        basis::CoadjointFourierBasis3D{T}, data::_Fourier3DMaxwellWorkspaceData{T},
        τ_sub::T, ωp2_use::T, ωp_use::T) where {T <: Union{Float32, Float64}}
    Nx, Ny, Nz = basis.Nx, basis.Ny, basis.Nz
    buf1, buf2 = data.buf1, data.buf2
    hat1, hat2 = data.hat1, data.hat2
    @inbounds for l in 1:Nz, j in 1:Ny, i in 1:Nx
        buf1[i, j, l] = Complex{T}(A_arr[i, j, l])
        buf2[i, j, l] = Complex{T}(E_arr[i, j, l])
    end
    mul!(hat1, data.plan_f3, buf1)
    mul!(hat2, data.plan_f3, buf2)

    k2 = basis.k2
    @inbounds for l in 1:Nz, j in 1:Ny, i in 1:Nx
        k2_ijl = k2[i, j, l]
        ω2 = k2_ijl + ωp2_use
        a0 = hat1[i, j, l]
        e0 = hat2[i, j, l]
        if iszero(ω2)
            hat1[i, j, l] = a0 - τ_sub * e0
        else
            ω = isfinite(ω2) ? sqrt(ω2) : hypot(sqrt(k2_ijl), ωp_use)
            θ = ω * τ_sub
            isfinite(θ) || _throw_maxwell_phase_overflow("3D EM", T)
            s, c = sincos(θ)
            hat1[i, j, l] = c * a0 - (s / ω) * e0
            hat2[i, j, l] = (ω * s) * a0 + c * e0
        end
    end

    mul!(buf1, data.plan_b3, hat1)
    mul!(buf2, data.plan_b3, hat2)
    @inbounds for l in 1:Nz, j in 1:Ny, i in 1:Nx
        a_new = real(buf1[i, j, l])
        e_new = real(buf2[i, j, l])
        (isfinite(a_new) && isfinite(e_new)) ||
            _throw_maxwell_overflow("3D EM update", T)
        A_arr[i, j, l] = a_new
        E_arr[i, j, l] = e_new
    end
    return nothing
end

# Exact 3D electromagnetic + diamagnetic plasma rotation Φ_EM(τ) using full basis.k2.
function _maxwell_3d_step_EM!(st::CoadjointMaxwellState3D{T},
        data::_Fourier3DMaxwellWorkspaceData{T},
        τ_sub::T, ωp2::T, diamagnetic::Bool) where {T <: Union{Float32, Float64}}
    basis = st.basis
    ωp2_use = diamagnetic ? ωp2 : zero(T)
    ωp_use = sqrt(ωp2_use)
    _maxwell_3d_rotate_pair!(st.Ax, st.Ex_perp, basis, data, τ_sub, ωp2_use, ωp_use)
    _maxwell_3d_rotate_pair!(st.Ay, st.Ey_perp, basis, data, τ_sub, ωp2_use, ωp_use)
    _maxwell_3d_rotate_pair!(st.Az, st.Ez_perp, basis, data, τ_sub, ωp2_use, ωp_use)
    return nothing
end

# Exact 3D electrostatic potential kick Φ_phi(τ).
function _maxwell_3d_step_phi!(st::CoadjointMaxwellState3D{T},
        data::_Fourier3DMaxwellWorkspaceData{T},
        τ_sub::T) where {T <: Union{Float32, Float64}}
    basis = st.basis
    U = st.U
    Λ = st.Λ
    q = st.q
    hbar = basis.hbar
    Nx, Ny, Nz, R = size(U)
    inv_dV = inv(basis.dV)

    buf1 = data.buf1
    hat1 = data.hat1
    hat2 = data.hat2
    G_phase = data.G_phase
    @inbounds for l in 1:Nz, j in 1:Ny, i in 1:Nx
        s = zero(T)
        for a in 1:R
            s += Λ[a] * abs2(U[i, j, l, a])
        end
        buf1[i, j, l] = Complex{T}(s * inv_dV)
    end
    mul!(hat1, data.plan_f3, buf1)
    G_hat = basis.G_hat
    @inbounds for l in 1:Nz, j in 1:Ny, i in 1:Nx
        hat2[i, j, l] = (q * G_hat[i, j, l]) * hat1[i, j, l]
    end
    mul!(buf1, data.plan_b3, hat2)

    @inbounds for l in 1:Nz, j in 1:Ny, i in 1:Nx
        ϕijl = real(buf1[i, j, l])
        θ = -(τ_sub * (q * ϕijl)) / hbar
        isfinite(θ) || _throw_maxwell_phase_overflow("3D Fourier potential kick", T)
        G_phase[i, j, l] = cis(θ)
    end
    @inbounds for a in 1:R, l in 1:Nz, j in 1:Ny, i in 1:Nx
        U[i, j, l, a] *= G_phase[i, j, l]
    end
    return nothing
end

# Apply exact 3D Leray projection to a single-axis current stored in data.buf1
# and subtract the projected vector from (st.Ex_perp, st.Ey_perp, st.Ez_perp). As in
# _leray_project_3d!, the projection also removes the Nyquist mode of each component along its
# own axis.
function _maxwell_3d_apply_leray_axis!(st::CoadjointMaxwellState3D{T},
        data::_Fourier3DMaxwellWorkspaceData{T},
        axis::Int, label::AbstractString) where {T <: Union{Float32, Float64}}
    basis = st.basis
    Nx, Ny, Nz = basis.Nx, basis.Ny, basis.Nz
    kx_d1, ky_d1, kz_d1 = basis.kx_d1, basis.ky_d1, basis.kz_d1
    k2_d1 = basis.k2_d1
    nx_nyq, ny_nyq, nz_nyq = Nx ÷ 2 + 1, Ny ÷ 2 + 1, Nz ÷ 2 + 1
    buf1, buf2, buf3, buf4 = data.buf1, data.buf2, data.buf3, data.buf4
    hat1, hat2, hat3, hat4 = data.hat1, data.hat2, data.hat3, data.hat4

    mul!(hat1, data.plan_f3, buf1)
    @inbounds for l in 1:Nz
        kzl = kz_d1[l]
        for j in 1:Ny
            kyj = ky_d1[j]
            for i in 1:Nx
                h = hat1[i, j, l]
                kd2 = k2_d1[i, j, l]
                if kd2 > zero(T)
                    kxi = kx_d1[i]
                    kn = sqrt(kd2)
                    ux = kxi / kn
                    uy = kyj / kn
                    uz = kzl / kn
                    if axis == 1
                        s = ux * h
                        hat2[i, j, l] = h - ux * s
                        hat3[i, j, l] = -(uy * s)
                        hat4[i, j, l] = -(uz * s)
                    elseif axis == 2
                        s = uy * h
                        hat2[i, j, l] = -(ux * s)
                        hat3[i, j, l] = h - uy * s
                        hat4[i, j, l] = -(uz * s)
                    else
                        s = uz * h
                        hat2[i, j, l] = -(ux * s)
                        hat3[i, j, l] = -(uy * s)
                        hat4[i, j, l] = h - uz * s
                    end
                else
                    hat2[i, j, l] = axis == 1 ? h : zero(Complex{T})
                    hat3[i, j, l] = axis == 2 ? h : zero(Complex{T})
                    hat4[i, j, l] = axis == 3 ? h : zero(Complex{T})
                end
                i == nx_nyq && (hat2[i, j, l] = zero(Complex{T}))
                j == ny_nyq && (hat3[i, j, l] = zero(Complex{T}))
                l == nz_nyq && (hat4[i, j, l] = zero(Complex{T}))
            end
        end
    end

    mul!(buf2, data.plan_b3, hat2)
    mul!(buf3, data.plan_b3, hat3)
    mul!(buf4, data.plan_b3, hat4)
    Ex_perp, Ey_perp, Ez_perp = st.Ex_perp, st.Ey_perp, st.Ez_perp
    @inbounds for l in 1:Nz, j in 1:Ny, i in 1:Nx
        ex_new = Ex_perp[i, j, l] - real(buf2[i, j, l])
        ey_new = Ey_perp[i, j, l] - real(buf3[i, j, l])
        ez_new = Ez_perp[i, j, l] - real(buf4[i, j, l])
        (isfinite(ex_new) && isfinite(ey_new) && isfinite(ez_new)) ||
            _throw_maxwell_overflow(label, T)
        Ex_perp[i, j, l] = ex_new
        Ey_perp[i, j, l] = ey_new
        Ez_perp[i, j, l] = ez_new
    end
    return nothing
end

# Exact 1D Peierls gauge-covariant x-kinetic flow + Leray-projected exact continuity current Φ_x(τ).
function _maxwell_3d_step_x!(st::CoadjointMaxwellState3D{T},
        data::_Fourier3DMaxwellWorkspaceData{T},
        τ_sub::T, ωp2::T, diamagnetic::Bool) where {T <: Union{Float32, Float64}}
    basis = st.basis
    U = st.U
    Λ = st.Λ
    Ax = st.Ax
    q = st.q
    hbar = basis.hbar
    Nx, Ny, Nz, R = size(U)
    inv_dV = inv(basis.dV)
    invNx = inv(T(Nx))

    U_tmp = data.U_tmp
    n0 = data.n0
    Ax_bar = data.Ax_bar
    Jx0 = data.Jx0
    G_phase = data.G_phase
    buf1, buf2 = data.buf1, data.buf2
    hat1, hat2 = data.hat1, data.hat2

    # 1. Peierls gauge decomposition along x: Ax(x, y, z) = Ax_bar(y, z) + ∂_x Λ_x(x, y, z);
    #    kx_d1 = 0 drops the x-Nyquist mode of Ax, which the Leray projection removes
    @inbounds for l in 1:Nz, j in 1:Ny, i in 1:Nx
        buf1[i, j, l] = Complex{T}(Ax[i, j, l])
    end
    mul!(hat1, data.plan_fx_3d, buf1)
    kx_d1 = basis.kx_d1
    @inbounds for l in 1:Nz, j in 1:Ny

        Ax_bar[j, l] = real(hat1[1, j, l]) * invNx
        hat2[1, j, l] = zero(Complex{T})
        for i in 2:Nx
            ki = kx_d1[i]
            if iszero(ki)
                hat2[i, j, l] = zero(Complex{T})
            else
                val = hat1[i, j, l]
                hat2[i, j, l] = Complex{T}(imag(val) / ki, -real(val) / ki)
            end
        end
    end
    mul!(buf2, data.plan_bx_3d, hat2)
    @inbounds for l in 1:Nz, j in 1:Ny, i in 1:Nx
        θ_g = (q * real(buf2[i, j, l])) / hbar
        isfinite(θ_g) || _throw_maxwell_phase_overflow("3D Peierls gauge x", T)
        G_phase[i, j, l] = cis(θ_g)
    end

    # 2. Pre-step density n0 and gauge-transformed orbitals U_tmp = conj(Gx) * (G_xy) * U
    has_B0 = !iszero(data.B0)
    G_xy = data.G_xy
    if has_B0
        @inbounds for l in 1:Nz, j in 1:Ny, i in 1:Nx
            g_conj = conj(G_phase[i, j, l]) * G_xy[i, j]
            s = zero(T)
            for a in 1:R
                u = U[i, j, l, a]
                s += Λ[a] * abs2(u)
                U_tmp[i, j, l, a] = g_conj * u
            end
            n0[i, j, l] = s * inv_dV
        end
    else
        @inbounds for l in 1:Nz, j in 1:Ny, i in 1:Nx
            g_conj = conj(G_phase[i, j, l])
            s = zero(T)
            for a in 1:R
                u = U[i, j, l, a]
                s += Λ[a] * abs2(u)
                U_tmp[i, j, l, a] = g_conj * u
            end
            n0[i, j, l] = s * inv_dV
        end
    end

    # 3. 1D FFT along x, exact k_x = 0 current Jx0(y, z), and kinetic phase advance
    mul!(U_tmp, data.plan_fx_U, U_tmp)
    vx_grid = basis.vx
    fac_J0 = q / ((basis.Lx * basis.hy) * basis.hz)
    qB0 = q * data.B0
    ay_dom = first(basis.y_domain)
    Vmax_x = (T(π) * hbar) / basis.hx
    @inbounds for l in 1:Nz, j in 1:Ny

        qAxb = has_B0 ? (q * Ax_bar[j, l] - qB0 * (basis.y[j] - ay_dom)) : q * Ax_bar[j, l]
        sj = zero(T)
        for i in 1:Nx
            v_raw = vx_grid[i] - qAxb
            v1 = has_B0 ? _wrap_brillouin(v_raw, Vmax_x) : v_raw
            isfinite(v1) || _throw_maxwell_phase_overflow("3D Fourier kinetic x", T)
            iszero(v1) && continue
            θ = -(τ_sub * ((v1 * T(0.5)) * v1)) / hbar
            isfinite(θ) || _throw_maxwell_phase_overflow("3D Fourier kinetic x", T)
            p = cis(θ)
            s_ijl = zero(T)
            for a in 1:R
                u = U_tmp[i, j, l, a]
                s_ijl += Λ[a] * abs2(u)
                U_tmp[i, j, l, a] = u * p
            end
            sj += v1 * s_ijl
        end
        Jx0[j, l] = fac_J0 * sj
    end

    # 4. Inverse 1D FFT along x, post-step density n1, and restore gauge U = Gx * conj(G_xy) * U_tmp
    mul!(U_tmp, data.plan_bx_U, U_tmp)
    if has_B0
        @inbounds for l in 1:Nz, j in 1:Ny, i in 1:Nx
            g_ijl = G_phase[i, j, l] * conj(G_xy[i, j])
            s = zero(T)
            for a in 1:R
                u = U_tmp[i, j, l, a]
                s += Λ[a] * abs2(u)
                U[i, j, l, a] = g_ijl * u
            end
            n1_ijl = s * inv_dV
            isfinite(n1_ijl) || _throw_maxwell_overflow("3D Fourier post-step density x", T)
            buf1[i, j, l] = Complex{T}(n1_ijl - n0[i, j, l])
        end
    else
        @inbounds for l in 1:Nz, j in 1:Ny, i in 1:Nx
            g_ijl = G_phase[i, j, l]
            s = zero(T)
            for a in 1:R
                u = U_tmp[i, j, l, a]
                s += Λ[a] * abs2(u)
                U[i, j, l, a] = g_ijl * u
            end
            n1_ijl = s * inv_dV
            isfinite(n1_ijl) || _throw_maxwell_overflow("3D Fourier post-step density x", T)
            buf1[i, j, l] = Complex{T}(n1_ijl - n0[i, j, l])
        end
    end

    # 5. Exact closed-form time-integrated current ΔQx from ∂_x ΔQx + q(n1 - n0) = 0
    mul!(hat1, data.plan_fx_3d, buf1)
    @inbounds for l in 1:Nz, j in 1:Ny

        dc_val = τ_sub * Jx0[j, l]
        isfinite(dc_val) || _throw_maxwell_overflow("3D Fourier current x DC", T)
        hat2[1, j, l] = Complex{T}(dc_val)
        for i in 2:Nx
            ki = kx_d1[i]
            if iszero(ki)
                hat2[i, j, l] = zero(Complex{T})
            else
                hat2[i, j, l] = _current_mode_2d(q, ki, hat1[i, j, l])
            end
        end
    end
    mul!(buf2, data.plan_bx_3d, hat2)

    τ_ωp2 = diamagnetic ? τ_sub * ωp2 : zero(T)
    isfinite(τ_ωp2) || _throw_maxwell_overflow("3D Fourier diamagnetic x", T)
    @inbounds for l in 1:Nz, j in 1:Ny, i in 1:Nx
        dqx = real(buf2[i, j, l])
        if diamagnetic
            dqx += τ_ωp2 * Ax[i, j, l]
        end
        isfinite(dqx) || _throw_maxwell_overflow("3D Fourier current x", T)
        buf1[i, j, l] = Complex{T}(dqx)
    end

    # 6. 3D Leray projection of (ΔQx, 0, 0) onto ∇·E_perp = 0
    _maxwell_3d_apply_leray_axis!(st, data, 1, "3D Fourier E_perp update x")
    return nothing
end

# Exact 1D Peierls gauge-covariant y-kinetic flow + Leray-projected exact continuity current Φ_y(τ).
function _maxwell_3d_step_y!(st::CoadjointMaxwellState3D{T},
        data::_Fourier3DMaxwellWorkspaceData{T},
        τ_sub::T, ωp2::T, diamagnetic::Bool) where {T <: Union{Float32, Float64}}
    basis = st.basis
    U = st.U
    Λ = st.Λ
    Ay = st.Ay
    q = st.q
    hbar = basis.hbar
    Nx, Ny, Nz, R = size(U)
    inv_dV = inv(basis.dV)
    invNy = inv(T(Ny))

    U_tmp = data.U_tmp
    n0 = data.n0
    Ay_bar = data.Ay_bar
    Jy0 = data.Jy0
    G_phase = data.G_phase
    buf1, buf2 = data.buf1, data.buf2
    hat1, hat2 = data.hat1, data.hat2

    # 1. Peierls gauge decomposition along y: Ay(x, y, z) = Ay_bar(x, z) + ∂_y Λ_y(x, y, z);
    #    ky_d1 = 0 drops the y-Nyquist mode of Ay, which the Leray projection removes
    @inbounds for l in 1:Nz, j in 1:Ny, i in 1:Nx
        buf1[i, j, l] = Complex{T}(Ay[i, j, l])
    end
    mul!(hat1, data.plan_fy_3d, buf1)
    ky_d1 = basis.ky_d1
    @inbounds for l in 1:Nz, i in 1:Nx

        Ay_bar[i, l] = real(hat1[i, 1, l]) * invNy
        hat2[i, 1, l] = zero(Complex{T})
        for j in 2:Ny
            kj = ky_d1[j]
            if iszero(kj)
                hat2[i, j, l] = zero(Complex{T})
            else
                val = hat1[i, j, l]
                hat2[i, j, l] = Complex{T}(imag(val) / kj, -real(val) / kj)
            end
        end
    end
    mul!(buf2, data.plan_by_3d, hat2)
    @inbounds for l in 1:Nz, j in 1:Ny, i in 1:Nx
        θ_g = (q * real(buf2[i, j, l])) / hbar
        isfinite(θ_g) || _throw_maxwell_phase_overflow("3D Peierls gauge y", T)
        G_phase[i, j, l] = cis(θ_g)
    end

    # 2. Pre-step density n0 and gauge-transformed orbitals U_tmp = conj(Gy) * U
    @inbounds for l in 1:Nz, j in 1:Ny, i in 1:Nx
        g_conj = conj(G_phase[i, j, l])
        s = zero(T)
        for a in 1:R
            u = U[i, j, l, a]
            s += Λ[a] * abs2(u)
            U_tmp[i, j, l, a] = g_conj * u
        end
        n0[i, j, l] = s * inv_dV
    end

    # 3. 1D FFT along y, exact k_y = 0 current Jy0(x, z), and kinetic phase advance
    mul!(U_tmp, data.plan_fy_U, U_tmp)
    vy_grid = basis.vy
    fac_J0 = q / ((basis.hx * basis.Ly) * basis.hz)
    has_B0 = !iszero(data.B0)
    qB0 = q * data.B0
    ax_dom = first(basis.x_domain)
    Vmax_y = (T(π) * hbar) / basis.hy
    @inbounds for l in 1:Nz, i in 1:Nx

        qAyb = has_B0 ? (q * Ay_bar[i, l] + qB0 * (basis.x[i] - ax_dom)) : q * Ay_bar[i, l]
        si = zero(T)
        for j in 1:Ny
            v_raw = vy_grid[j] - qAyb
            v2 = has_B0 ? _wrap_brillouin(v_raw, Vmax_y) : v_raw
            isfinite(v2) || _throw_maxwell_phase_overflow("3D Fourier kinetic y", T)
            iszero(v2) && continue
            θ = -(τ_sub * ((v2 * T(0.5)) * v2)) / hbar
            isfinite(θ) || _throw_maxwell_phase_overflow("3D Fourier kinetic y", T)
            p = cis(θ)
            s_ijl = zero(T)
            for a in 1:R
                u = U_tmp[i, j, l, a]
                s_ijl += Λ[a] * abs2(u)
                U_tmp[i, j, l, a] = u * p
            end
            si += v2 * s_ijl
        end
        Jy0[i, l] = fac_J0 * si
    end

    # 4. Inverse 1D FFT along y, post-step density n1, and restore gauge U = Gy * U_tmp
    mul!(U_tmp, data.plan_by_U, U_tmp)
    @inbounds for l in 1:Nz, j in 1:Ny, i in 1:Nx
        g_ijl = G_phase[i, j, l]
        s = zero(T)
        for a in 1:R
            u = U_tmp[i, j, l, a]
            s += Λ[a] * abs2(u)
            U[i, j, l, a] = g_ijl * u
        end
        n1_ijl = s * inv_dV
        isfinite(n1_ijl) || _throw_maxwell_overflow("3D Fourier post-step density y", T)
        buf1[i, j, l] = Complex{T}(n1_ijl - n0[i, j, l])
    end

    # 5. Exact closed-form time-integrated current ΔQy from ∂_y ΔQy + q(n1 - n0) = 0
    mul!(hat1, data.plan_fy_3d, buf1)
    @inbounds for l in 1:Nz, i in 1:Nx

        dc_val = τ_sub * Jy0[i, l]
        isfinite(dc_val) || _throw_maxwell_overflow("3D Fourier current y DC", T)
        hat2[i, 1, l] = Complex{T}(dc_val)
        for j in 2:Ny
            kj = ky_d1[j]
            if iszero(kj)
                hat2[i, j, l] = zero(Complex{T})
            else
                hat2[i, j, l] = _current_mode_2d(q, kj, hat1[i, j, l])
            end
        end
    end
    mul!(buf2, data.plan_by_3d, hat2)

    τ_ωp2 = diamagnetic ? τ_sub * ωp2 : zero(T)
    isfinite(τ_ωp2) || _throw_maxwell_overflow("3D Fourier diamagnetic y", T)
    @inbounds for l in 1:Nz, j in 1:Ny, i in 1:Nx
        dqy = real(buf2[i, j, l])
        if diamagnetic
            dqy += τ_ωp2 * Ay[i, j, l]
        end
        isfinite(dqy) || _throw_maxwell_overflow("3D Fourier current y", T)
        buf1[i, j, l] = Complex{T}(dqy)
    end

    # 6. 3D Leray projection of (0, ΔQy, 0) onto ∇·E_perp = 0
    _maxwell_3d_apply_leray_axis!(st, data, 2, "3D Fourier E_perp update y")
    return nothing
end

# Exact 1D Peierls gauge-covariant z-kinetic flow + Leray-projected exact continuity current Φ_z(τ).
function _maxwell_3d_step_z!(st::CoadjointMaxwellState3D{T},
        data::_Fourier3DMaxwellWorkspaceData{T},
        τ_sub::T, ωp2::T, diamagnetic::Bool) where {T <: Union{Float32, Float64}}
    basis = st.basis
    U = st.U
    Λ = st.Λ
    Az = st.Az
    q = st.q
    hbar = basis.hbar
    Nx, Ny, Nz, R = size(U)
    inv_dV = inv(basis.dV)
    invNz = inv(T(Nz))

    U_tmp = data.U_tmp
    n0 = data.n0
    Az_bar = data.Az_bar
    Jz0 = data.Jz0
    G_phase = data.G_phase
    buf1, buf2 = data.buf1, data.buf2
    hat1, hat2 = data.hat1, data.hat2

    # 1. Peierls gauge decomposition along z: Az(x, y, z) = Az_bar(x, y) + ∂_z Λ_z(x, y, z);
    #    kz_d1 = 0 drops the z-Nyquist mode of Az, which the Leray projection removes
    @inbounds for l in 1:Nz, j in 1:Ny, i in 1:Nx
        buf1[i, j, l] = Complex{T}(Az[i, j, l])
    end
    mul!(hat1, data.plan_fz_3d, buf1)
    kz_d1 = basis.kz_d1
    @inbounds for j in 1:Ny, i in 1:Nx

        Az_bar[i, j] = real(hat1[i, j, 1]) * invNz
        hat2[i, j, 1] = zero(Complex{T})
        for l in 2:Nz
            kl = kz_d1[l]
            if iszero(kl)
                hat2[i, j, l] = zero(Complex{T})
            else
                val = hat1[i, j, l]
                hat2[i, j, l] = Complex{T}(imag(val) / kl, -real(val) / kl)
            end
        end
    end
    mul!(buf2, data.plan_bz_3d, hat2)
    @inbounds for l in 1:Nz, j in 1:Ny, i in 1:Nx
        θ_g = (q * real(buf2[i, j, l])) / hbar
        isfinite(θ_g) || _throw_maxwell_phase_overflow("3D Peierls gauge z", T)
        G_phase[i, j, l] = cis(θ_g)
    end

    # 2. Pre-step density n0 and gauge-transformed orbitals U_tmp = conj(Gz) * U
    @inbounds for l in 1:Nz, j in 1:Ny, i in 1:Nx
        g_conj = conj(G_phase[i, j, l])
        s = zero(T)
        for a in 1:R
            u = U[i, j, l, a]
            s += Λ[a] * abs2(u)
            U_tmp[i, j, l, a] = g_conj * u
        end
        n0[i, j, l] = s * inv_dV
    end

    # 3. 1D FFT along z, exact k_z = 0 current Jz0(x, y), and kinetic phase advance
    mul!(U_tmp, data.plan_fz_U, U_tmp)
    vz_grid = basis.vz
    fac_J0 = q / ((basis.hx * basis.hy) * basis.Lz)
    @inbounds for j in 1:Ny, i in 1:Nx

        qAzb = q * Az_bar[i, j]
        sk = zero(T)
        for l in 1:Nz
            v3 = vz_grid[l] - qAzb
            isfinite(v3) || _throw_maxwell_phase_overflow("3D Fourier kinetic z", T)
            iszero(v3) && continue
            θ = -(τ_sub * ((v3 * T(0.5)) * v3)) / hbar
            isfinite(θ) || _throw_maxwell_phase_overflow("3D Fourier kinetic z", T)
            p = cis(θ)
            s_ijl = zero(T)
            for a in 1:R
                u = U_tmp[i, j, l, a]
                s_ijl += Λ[a] * abs2(u)
                U_tmp[i, j, l, a] = u * p
            end
            sk += v3 * s_ijl
        end
        Jz0[i, j] = fac_J0 * sk
    end

    # 4. Inverse 1D FFT along z, post-step density n1, and restore gauge U = Gz * U_tmp
    mul!(U_tmp, data.plan_bz_U, U_tmp)
    @inbounds for l in 1:Nz, j in 1:Ny, i in 1:Nx
        g_ijl = G_phase[i, j, l]
        s = zero(T)
        for a in 1:R
            u = U_tmp[i, j, l, a]
            s += Λ[a] * abs2(u)
            U[i, j, l, a] = g_ijl * u
        end
        n1_ijl = s * inv_dV
        isfinite(n1_ijl) || _throw_maxwell_overflow("3D Fourier post-step density z", T)
        buf1[i, j, l] = Complex{T}(n1_ijl - n0[i, j, l])
    end

    # 5. Exact closed-form time-integrated current ΔQz from ∂_z ΔQz + q(n1 - n0) = 0
    mul!(hat1, data.plan_fz_3d, buf1)
    @inbounds for j in 1:Ny, i in 1:Nx

        dc_val = τ_sub * Jz0[i, j]
        isfinite(dc_val) || _throw_maxwell_overflow("3D Fourier current z DC", T)
        hat2[i, j, 1] = Complex{T}(dc_val)
        for l in 2:Nz
            kl = kz_d1[l]
            if iszero(kl)
                hat2[i, j, l] = zero(Complex{T})
            else
                hat2[i, j, l] = _current_mode_2d(q, kl, hat1[i, j, l])
            end
        end
    end
    mul!(buf2, data.plan_bz_3d, hat2)

    τ_ωp2 = diamagnetic ? τ_sub * ωp2 : zero(T)
    isfinite(τ_ωp2) || _throw_maxwell_overflow("3D Fourier diamagnetic z", T)
    @inbounds for l in 1:Nz, j in 1:Ny, i in 1:Nx
        dqz = real(buf2[i, j, l])
        if diamagnetic
            dqz += τ_ωp2 * Az[i, j, l]
        end
        isfinite(dqz) || _throw_maxwell_overflow("3D Fourier current z", T)
        buf1[i, j, l] = Complex{T}(dqz)
    end

    # 6. 3D Leray projection of (0, 0, ΔQz) onto ∇·E_perp = 0
    _maxwell_3d_apply_leray_axis!(st, data, 3, "3D Fourier E_perp update z")
    return nothing
end

# Symmetric 5-piece Peierls–Coulomb Strang substep:
# Φ_EM(τ/2) ∘ Φ_phi(τ/2) ∘ Φ_x(τ/2) ∘ Φ_y(τ/2) ∘ Φ_z(τ) ∘ Φ_y(τ/2) ∘ Φ_x(τ/2) ∘ Φ_phi(τ/2) ∘ Φ_EM(τ/2).
function _maxwell_3d_strang_substep!(st::CoadjointMaxwellState3D{T},
        data::_Fourier3DMaxwellWorkspaceData{T},
        τ_sub::T, ωp2::T, diamagnetic::Bool) where {T <: Union{Float32, Float64}}
    isfinite(τ_sub) || _throw_maxwell_overflow("3D substep", T)
    half_τ = T(0.5) * τ_sub
    _maxwell_3d_step_EM!(st, data, half_τ, ωp2, diamagnetic)
    _maxwell_3d_step_phi!(st, data, half_τ)
    if iszero(data.B0)
        _maxwell_3d_step_x!(st, data, half_τ, ωp2, diamagnetic)
        _maxwell_3d_step_y!(st, data, half_τ, ωp2, diamagnetic)
        _maxwell_3d_step_z!(st, data, τ_sub, ωp2, diamagnetic)
        _maxwell_3d_step_y!(st, data, half_τ, ωp2, diamagnetic)
        _maxwell_3d_step_x!(st, data, half_τ, ωp2, diamagnetic)
    else
        θ_cyc = abs((st.q * data.B0) * half_τ)
        isfinite(θ_cyc) || _throw_maxwell_phase_overflow("3D cyclotron subcycle", T)
        n_cyc_f = ceil(θ_cyc / T(0.5))
        (isfinite(n_cyc_f) && n_cyc_f < T(typemax(Int))) ||
            _throw_maxwell_phase_overflow("3D cyclotron subcycle", T)
        n_cyc = max(1, Int(n_cyc_f))
        δ = half_τ / T(n_cyc)
        half_δ = T(0.5) * δ
        for _ in 1:n_cyc
            _maxwell_3d_step_x!(st, data, half_δ, ωp2, diamagnetic)
            _maxwell_3d_step_y!(st, data, δ, ωp2, diamagnetic)
            _maxwell_3d_step_x!(st, data, half_δ, ωp2, diamagnetic)
        end
        _maxwell_3d_step_z!(st, data, τ_sub, ωp2, diamagnetic)
        for _ in 1:n_cyc
            _maxwell_3d_step_x!(st, data, half_δ, ωp2, diamagnetic)
            _maxwell_3d_step_y!(st, data, δ, ωp2, diamagnetic)
            _maxwell_3d_step_x!(st, data, half_δ, ωp2, diamagnetic)
        end
    end
    _maxwell_3d_step_phi!(st, data, half_τ)
    _maxwell_3d_step_EM!(st, data, half_τ, ωp2, diamagnetic)
    return nothing
end

function _coadjoint_maxwell_step_3d_impl!(st::CoadjointMaxwellState3D{T},
        method::CoadjointMaxwellSplitting,
        ws::CoadjointMaxwellWorkspace{T, CoadjointFourierBasis3D{T}},
        τ_T::T) where {T <: Union{Float32, Float64}}
    data = ws.data
    dia = method.diamagnetic
    copyto!(data.U_backup, st.U)
    copyto!(data.Ax_backup, st.Ax)
    copyto!(data.Ay_backup, st.Ay)
    copyto!(data.Az_backup, st.Az)
    copyto!(data.Ex_perp_backup, st.Ex_perp)
    copyto!(data.Ey_perp_backup, st.Ey_perp)
    copyto!(data.Ez_perp_backup, st.Ez_perp)
    try
        ωp2 = dia ? _maxwell_3d_plasma_freq2(st) : zero(T)
        if method.order == 2
            _maxwell_3d_strang_substep!(st, data, τ_T, ωp2, dia)
        else
            w1, w0 = _yoshida_weights(T)
            _maxwell_3d_strang_substep!(st, data, w1 * τ_T, ωp2, dia)
            _maxwell_3d_strang_substep!(st, data, w0 * τ_T, ωp2, dia)
            _maxwell_3d_strang_substep!(st, data, w1 * τ_T, ωp2, dia)
        end
        all(isfinite, st.U) || _throw_maxwell_overflow("3D Fourier orbital update", T)
    catch
        copyto!(st.U, data.U_backup)
        copyto!(st.Ax, data.Ax_backup)
        copyto!(st.Ay, data.Ay_backup)
        copyto!(st.Az, data.Az_backup)
        copyto!(st.Ex_perp, data.Ex_perp_backup)
        copyto!(st.Ey_perp, data.Ey_perp_backup)
        copyto!(st.Ez_perp, data.Ez_perp_backup)
        rethrow()
    end
    return st
end

@doc raw"""
    coadjoint_maxwell_step!(st::CoadjointMaxwellState3D, method::CoadjointMaxwellSplitting, ws::CoadjointMaxwellWorkspace, τ::Real) -> st
    coadjoint_maxwell_step!(st::CoadjointMaxwellState3D, method::CoadjointMaxwellSplitting, τ::Real) -> st

Advance the 3D3V coadjoint-orbit Vlasov–Maxwell state `st` in place by one step of length `τ`
using the 5-piece exact-Lie–Poisson Peierls–Coulomb splitting
``\mathcal{H} = \mathcal{H}_{\mathrm{EM}}^{\mathrm{dia}} + \mathcal{H}_\phi + \mathcal{H}_x^{\mathrm{dia}} + \mathcal{H}_y^{\mathrm{dia}} + \mathcal{H}_z^{\mathrm{dia}}``
(`method.order ∈ (2, 4)`, `method.diamagnetic ∈ (true, false)`) and preallocated workspace `ws`,
returning `st`. The three-argument convenience form allocates a temporary
[`CoadjointMaxwellWorkspace`](@ref).

Before any write, validates state array shapes, workspace compatibility (basis kind, element type,
workspace data type, grid size, domains, `hbar`, charge `q`, external magnetic field `B0`, and
rank), finiteness and non-`Bool`
type of `τ`, finiteness of `method.tol` in `T = eltype(st)`, finiteness of `st.U`, `st.Λ`,
`st.Ax`, `st.Ay`, `st.Az`, `st.Ex_perp`, `st.Ey_perp`, `st.Ez_perp`, and non-negativity of `st.Λ`.
Throws `DimensionMismatch` on array shape mismatches and `ArgumentError` on all other invalid
inputs. A zero step (`τ == 0`) returns `st` unchanged; negative `τ` steps backward in time.

Recomputes ``\omega_p^2 = q^2 \sum \Lambda / (L_x L_y L_z)`` dynamically from `st.Λ` on each step,
uses the full `basis.k2` (including Nyquist modes) in ``\Phi_{\mathrm{EM}}``, and applies the exact
3D Leray projection to the discrete continuity currents ``(\Delta Q_x, 0, 0)``,
``(0, \Delta Q_y, 0)``, and ``(0, 0, \Delta Q_z)`` onto ``\nabla \cdot E_\perp = 0`` with the
projection of the kinetic constructor, which keeps the Nyquist mode of each component of
`E_perp` along its own axis out of the currents; a state without these modes and without the
x-Nyquist mode of `Ax`, the y-Nyquist mode of `Ay`, and the z-Nyquist mode of `Az` keeps none of
them. If any phase
evaluation, field update, or orbital transform overflows, restores all seven mutable fields
(`U`, `Ax`, `Ay`, `Az`, `Ex_perp`, `Ey_perp`, `Ez_perp`) bit-exact to their pre-step values and
rethrows the exception unchanged.

Every substep evaluates in plain `T` arithmetic without rescaling intermediate quantities: each
phase is `θ = -(τ * value) / ħ` with the Yoshida weight folded into `τ`, and ``\omega_p^2``,
the Poisson product `q * G_hat`, the currents, FFTs, and density sums are plain `T` products. A
step, state, or basis whose values approach `floatmin(T)` or `floatmax(T)` can therefore underflow
or overflow (K203); an overflow throws and rolls back as above.
"""
function coadjoint_maxwell_step!(st::CoadjointMaxwellState3D{T},
        method::CoadjointMaxwellSplitting, ws::CoadjointMaxwellWorkspace,
        τ::Real) where {T <: Union{Float32, Float64}}
    _check_maxwell_workspace_3d(st, ws, "coadjoint_maxwell_step!")
    !(τ isa Bool) || throw(ArgumentError(
        "coadjoint_maxwell_step!: step τ must be a real number, got Bool $τ"))
    τ_T = _finite_step(τ, T)
    _resolve_coadjoint_tol(method.tol, T, "coadjoint_maxwell_step!")
    _check_maxwell_3d_state_finite(st, "coadjoint_maxwell_step!")
    iszero(τ_T) && return st
    return _coadjoint_maxwell_step_3d_impl!(st, method, ws, τ_T)
end

function coadjoint_maxwell_step!(
        st::CoadjointMaxwellState3D, method::CoadjointMaxwellSplitting, τ::Real)
    return coadjoint_maxwell_step!(st, method, CoadjointMaxwellWorkspace(st), τ)
end
