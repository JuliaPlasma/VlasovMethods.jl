function _check_coadjoint_axis_2d(::Type{T}, domain::Tuple{Real, Real}, N::Integer,
        hbar_T::T, axis_name::AbstractString) where {T <: Union{Float32, Float64}}
    !(N isa Bool) && N >= 2 && iseven(N) && N <= typemax(Int) ||
        throw(ArgumentError(
            "CoadjointFourierBasis2D: $axis_name requires an even integer in 2:$(typemax(Int)), got $N"))
    !(domain[1] isa Bool) && !(domain[2] isa Bool) ||
        throw(ArgumentError(
            "CoadjointFourierBasis2D: $axis_name domain endpoints must be real numbers, not Bool"))
    a = convert(T, domain[1])
    b = convert(T, domain[2])
    L = b - a
    isfinite(a) && isfinite(b) && isfinite(L) && L > zero(T) ||
        throw(ArgumentError(
            "CoadjointFourierBasis2D: $axis_name domain must be finite with b > a in $T, got ($a, $b)"))
    N_int = Int(N)
    h = L / T(N_int)
    hv = (T(2) * T(π)) * (hbar_T / L)
    isfinite(h) && h > zero(T) && isfinite(hv) && hv >= floatmin(T) ||
        throw(ArgumentError(
            "CoadjointFourierBasis2D: $axis_name grid spacings (h = $h, hv = $hv) require " *
            "finite h > 0 and hv ≥ floatmin($T)"))
    all(j -> a + T(j) * h > a + T(j - 1) * h, 1:(N_int - 1)) &&
    a + T(N_int - 1) * h < b ||
        throw(ArgumentError(
            "CoadjointFourierBasis2D: $axis_name grid nodes collapse in $T for domain ($a, $b) " *
            "and N = $N_int; use a higher precision or shift the domain"))
    tol_h = sqrt(eps(T)) * h
    x_prev = a
    for j in 1:(N_int - 1)
        ideal = T(j) * h
        x_cur = a + ideal
        (abs((x_cur - a) - ideal) <= tol_h && abs((x_cur - x_prev) - h) <= tol_h) ||
            throw(ArgumentError(
                "CoadjointFourierBasis2D: $axis_name grid is materially nonuniform in $T " *
                "for domain ($a, $b) and N = $N_int; use a higher precision or shift the domain"))
        x_prev = x_cur
    end
    abs((b - x_prev) - h) <= tol_h ||
        throw(ArgumentError(
            "CoadjointFourierBasis2D: $axis_name grid is materially nonuniform in $T " *
            "for domain ($a, $b) and N = $N_int; use a higher precision or shift the domain"))
    return a, b, L, N_int, h, hv
end

function _validate_basis_2d_hbar(::Type{T}, hbar::Real) where {T <: Union{Float32, Float64}}
    !(hbar isa Bool) || throw(ArgumentError(
        "CoadjointFourierBasis2D: hbar must be a real number, got Bool $hbar"))
    hbar_T = convert(T, hbar)
    isfinite(hbar_T) && hbar_T > zero(T) || throw(ArgumentError(
        "CoadjointFourierBasis2D: hbar must be finite and positive in $T, got $hbar (converted to $hbar_T)"))
    hbar_T >= floatmin(T) || throw(ArgumentError(
        "CoadjointFourierBasis2D: hbar must be ≥ floatmin($T) = $(floatmin(T)), got subnormal $hbar_T"))
    return hbar_T
end

function _fourier_wavenumbers(::Type{T}, N::Int, L::T) where {T <: Union{Float32, Float64}}
    half_N = N ÷ 2
    k_scale = (T(2) * T(π)) / L
    k = T[j == 1 ? zero(T) : k_scale * T(j <= half_N ? j - 1 : j - 1 - N) for j in 1:N]
    k_d1 = copy(k)
    k_d1[half_N + 1] = zero(T)
    return k, k_d1
end

function _build_fourier_operators_2d(::Type{T}, ax::T, ay::T, Lx::T, Ly::T,
        Nx_int::Int, Ny_int::Int, hx::T, hy::T, hbar_T::T) where {T <:
                                                                  Union{Float32, Float64}}
    x = T[ax + T(i - 1) * hx for i in 1:Nx_int]
    y = T[ay + T(j - 1) * hy for j in 1:Ny_int]
    kx, kx_d1 = _fourier_wavenumbers(T, Nx_int, Lx)
    ky, ky_d1 = _fourier_wavenumbers(T, Ny_int, Ly)
    vx = hbar_T .* kx
    vy = hbar_T .* ky
    Tx = (vx ./ T(2)) .* vx
    Ty = (vy ./ T(2)) .* vy

    k2 = Matrix{T}(undef, Nx_int, Ny_int)
    G_hat = Matrix{T}(undef, Nx_int, Ny_int)
    Pxx = Matrix{T}(undef, Nx_int, Ny_int)
    Pxy = Matrix{T}(undef, Nx_int, Ny_int)
    Pyy = Matrix{T}(undef, Nx_int, Ny_int)
    @inbounds for j in 1:Ny_int
        kyj = ky[j]
        kyj2 = kyj * kyj
        kydj = ky_d1[j]
        for i in 1:Nx_int
            kxi = kx[i]
            k2_ij = kxi * kxi + kyj2
            k2[i, j] = k2_ij
            G_hat[i, j] = (i == 1 && j == 1) ? zero(T) : inv(k2_ij)

            kxdi = kx_d1[i]
            if iszero(kxdi) && iszero(kydj)
                Pxx[i, j] = one(T)
                Pxy[i, j] = zero(T)
                Pyy[i, j] = one(T)
            else
                kn = hypot(kxdi, kydj)
                ux = kxdi / kn
                uy = kydj / kn
                Pxx[i, j] = uy * uy
                Pxy[i, j] = -(ux * uy)
                Pyy[i, j] = ux * ux
            end
        end
    end

    all(isfinite, kx) && all(isfinite, ky) &&
    all(isfinite, vx) && all(isfinite, vy) &&
    all(isfinite, Tx) && all(isfinite, Ty) &&
    all(isfinite, k2) && all(isfinite, G_hat) &&
    all(isfinite, Pxx) && all(isfinite, Pxy) && all(isfinite, Pyy) ||
        throw(ArgumentError(
            "CoadjointFourierBasis2D: spectral operators overflowed in $T for " *
            "Lx = $Lx, Ly = $Ly, hbar = $hbar_T"))

    return x, y, kx, ky, kx_d1, ky_d1, vx, vy, Tx, Ty, k2, G_hat, Pxx, Pxy, Pyy
end

@doc raw"""
    CoadjointFourierBasis2D{T <: Union{Float32, Float64}}(x_domain, y_domain, Nx, Ny; hbar)
    CoadjointFourierBasis2D(x_domain::Tuple{Real, Real}, y_domain::Tuple{Real, Real}, Nx::Integer, Ny::Integer; hbar::Real)
    CoadjointFourierBasis2D(Lx::Real, Ly::Real, Nx::Integer, Ny::Integer; hbar::Real)

Uniform 2D periodic Fourier spectral basis on ``[a_x, b_x) \times [a_y, b_y)`` with periods
``L_x = b_x - a_x``, ``L_y = b_y - a_y``, even mode counts `Nx ≥ 2` and `Ny ≥ 2`, and
semiclassical parameter `hbar > 0` in floating-point precision `T ∈ {Float32, Float64}`.

Stores spatial nodes `x`, `y`, FFTW-ordered wavenumbers `kx`, `ky`, first-derivative wavenumbers
`kx_d1`, `ky_d1` (matching `kx`, `ky` with the Nyquist index `N ÷ 2 + 1` zeroed), velocity
lattices `vx = hbar .* kx`, `vy = hbar .* ky`, kinetic eigenvalues `Tx = vx.^2 / 2`,
`Ty = vy.^2 / 2`, 2D Laplacian multipliers `k2[i, j] = kx[i]^2 + ky[j]^2`, zero-mean 2D periodic
Poisson Green multipliers `G_hat` (`0` at `(1, 1)` and `inv(k2[i, j])` elsewhere), and the
orthogonal 2D Leray projection matrices `Pxx`, `Pxy`, `Pyy` onto
``k_{x,d1} v_x + k_{y,d1} v_y = 0`` (identity where ``k_{x,d1} = k_{y,d1} = 0``).

When `T` is not given explicitly, it is promoted from the domain endpoints (or `Lx`, `Ly`),
with integer inputs promoted to `Float64`. Throws `ArgumentError` for unsupported `T`, odd,
`< 2`, `> typemax(Int)`, or `Bool` `Nx`/`Ny`, non-finite, non-increasing, `Bool`,
node-collapsing, or materially nonuniform domains in `T`, non-finite, non-positive, subnormal,
or `Bool` `hbar`, or extreme scales that overflow the spectral operators in `T`.
"""
struct CoadjointFourierBasis2D{T <: Union{Float32, Float64}}
    x_domain::Tuple{T, T}
    y_domain::Tuple{T, T}
    Lx::T
    Ly::T
    Nx::Int
    Ny::Int
    hx::T
    hy::T
    hbar::T
    hvx::T
    hvy::T
    x::Vector{T}
    y::Vector{T}
    kx::Vector{T}
    ky::Vector{T}
    kx_d1::Vector{T}
    ky_d1::Vector{T}
    vx::Vector{T}
    vy::Vector{T}
    Tx::Vector{T}
    Ty::Vector{T}
    k2::Matrix{T}
    G_hat::Matrix{T}
    Pxx::Matrix{T}
    Pxy::Matrix{T}
    Pyy::Matrix{T}

    function CoadjointFourierBasis2D{T}(
            x_domain::Tuple{Real, Real}, y_domain::Tuple{Real, Real},
            Nx::Integer, Ny::Integer; hbar::Real) where {T <: Union{Float32, Float64}}
        hbar_T = _validate_basis_2d_hbar(T, hbar)
        ax, bx, Lx, Nx_int, hx, hvx = _check_coadjoint_axis_2d(
            T, x_domain, Nx, hbar_T, "x")
        ay, by, Ly, Ny_int, hy, hvy = _check_coadjoint_axis_2d(
            T, y_domain, Ny, hbar_T, "y")
        x, y, kx, ky, kx_d1, ky_d1, vx, vy, Tx, Ty,
        k2, G_hat, Pxx, Pxy, Pyy = _build_fourier_operators_2d(
            T, ax, ay, Lx, Ly, Nx_int, Ny_int, hx, hy, hbar_T)
        return new{T}(
            (ax, bx), (ay, by), Lx, Ly, Nx_int, Ny_int, hx, hy, hbar_T, hvx, hvy,
            x, y, kx, ky, kx_d1, ky_d1, vx, vy, Tx, Ty, k2, G_hat, Pxx, Pxy, Pyy)
    end
end

function CoadjointFourierBasis2D(
        x_domain::Tuple{Real, Real}, y_domain::Tuple{Real, Real},
        Nx::Integer, Ny::Integer; hbar::Real)
    !(x_domain[1] isa Bool) && !(x_domain[2] isa Bool) || throw(ArgumentError(
        "CoadjointFourierBasis2D: x domain endpoints must be real numbers, not Bool"))
    !(y_domain[1] isa Bool) && !(y_domain[2] isa Bool) || throw(ArgumentError(
        "CoadjointFourierBasis2D: y domain endpoints must be real numbers, not Bool"))
    T = promote_type(typeof(float(x_domain[1])), typeof(float(x_domain[2])),
        typeof(float(y_domain[1])), typeof(float(y_domain[2])))
    T <: Union{Float32, Float64} || throw(ArgumentError(
        "CoadjointFourierBasis2D: requires T = Float32 or Float64, got T = $T"))
    return CoadjointFourierBasis2D{T}(x_domain, y_domain, Nx, Ny; hbar)
end

function CoadjointFourierBasis2D(
        Lx::Real, Ly::Real, Nx::Integer, Ny::Integer; hbar::Real)
    !(Lx isa Bool) && !(Ly isa Bool) || throw(ArgumentError(
        "CoadjointFourierBasis2D: domain lengths Lx and Ly must be real numbers, not Bool"))
    T = promote_type(typeof(float(Lx)), typeof(float(Ly)))
    T <: Union{Float32, Float64} || throw(ArgumentError(
        "CoadjointFourierBasis2D: requires T = Float32 or Float64, got T = $T"))
    return CoadjointFourierBasis2D{T}(
        (zero(T), convert(T, Lx)), (zero(T), convert(T, Ly)), Nx, Ny; hbar)
end

Base.eltype(::CoadjointFourierBasis2D{T}) where {T} = T
Base.size(b::CoadjointFourierBasis2D) = (b.Nx, b.Ny)
Base.size(b::CoadjointFourierBasis2D, dim::Integer) = size(b.k2, dim)
Base.length(b::CoadjointFourierBasis2D) = b.Nx * b.Ny

function _validate_charge_2d(
        ::Type{T}, q::Real, caller::AbstractString) where {T <: Union{Float32, Float64}}
    !(q isa Bool) || throw(ArgumentError(
        "$caller: q must be a real number, got Bool $q"))
    q_T = convert(T, q)
    isfinite(q_T) && !iszero(q_T) || throw(ArgumentError(
        "$caller: q must be finite and nonzero in $T, got $q (converted to $q_T)"))
    return q_T
end

function _validate_orbit_factors_2d(basis::CoadjointFourierBasis2D{T},
        U::AbstractArray{<:Number, 3}, Λ::AbstractVector{<:Real},
        q::Real) where {T <: Union{Float32, Float64}}
    Base.require_one_based_indexing(U, Λ)
    Nx, Ny = basis.Nx, basis.Ny
    (size(U, 1) == Nx && size(U, 2) == Ny) || throw(DimensionMismatch(
        "CoadjointOrbitDistribution2D: U has spatial size ($(size(U, 1)), $(size(U, 2))), " *
        "expected ($Nx, $Ny)"))
    R = size(U, 3)
    length(Λ) == R || throw(DimensionMismatch(
        "CoadjointOrbitDistribution2D: Λ has length $(length(Λ)), expected $R"))
    N_tot = length(basis)
    1 <= R <= N_tot || throw(ArgumentError(
        "CoadjointOrbitDistribution2D: rank R = $R must lie in 1:$N_tot"))
    q_T = _validate_charge_2d(T, q, "CoadjointOrbitDistribution2D")
    (eltype(U) !== Bool && !(eltype(U) <: Complex{Bool}) &&
     (isconcretetype(eltype(U)) ||
      !any(x -> x isa Bool || x isa Complex{Bool}, U))) ||
        throw(ArgumentError(
            "CoadjointOrbitDistribution2D: U entries must be numeric, not Bool"))
    (eltype(Λ) !== Bool &&
     (isconcretetype(eltype(Λ)) || !any(x -> x isa Bool, Λ))) ||
        throw(ArgumentError(
            "CoadjointOrbitDistribution2D: Λ entries must be real numbers, not Bool"))
    U_T = Array{Complex{T}, 3}(U)
    Λ_T = Vector{T}(Λ)
    all(isfinite, U_T) || throw(ArgumentError(
        "CoadjointOrbitDistribution2D: U contains non-finite entries in Complex{$T}"))
    all(isfinite, Λ_T) || throw(ArgumentError(
        "CoadjointOrbitDistribution2D: Λ contains non-finite entries in $T"))
    all(>=(zero(T)), Λ_T) || throw(ArgumentError(
        "CoadjointOrbitDistribution2D: Λ entries must be non-negative in $T"))
    return q_T, U_T, Λ_T
end

@doc raw"""
    CoadjointOrbitDistribution2D{T <: Union{Float32, Float64}}

Exact full-2D positive phase-space density operator on a rank-``R`` coadjoint orbit of
``\mathrm{U}(N_x N_y)`` over a [`CoadjointFourierBasis2D`](@ref) in floating-point precision
`T ∈ {Float32, Float64}`:

```math
\rho = U_{\mathrm{mat}} \Lambda U_{\mathrm{mat}}^\dagger , \qquad
\Lambda = \operatorname{diag}(\Lambda_1, \dots, \Lambda_R) \ge 0 ,
```

where `U` has shape `(Nx, Ny, R)` (`U_mat = reshape(U, Nx * Ny, R)` satisfies
``U_{\mathrm{mat}}^\dagger U_{\mathrm{mat}} = I_R``) and `q` is the nonzero particle charge
(default `-one(T)`).

Fields:

  - `basis::CoadjointFourierBasis2D{T}` (`const`): 2D periodic Fourier spectral basis;
  - `q::T` (`const`): particle charge (finite and nonzero);
  - `U::Array{Complex{T}, 3}`: `Nx × Ny × R` orbital tensor;
  - `Λ::Vector{T}`: length-`R` vector of non-negative orbital weights.

    CoadjointOrbitDistribution2D(basis, U, Λ; q = -one(T))

Direct constructor copying `U` into a fresh `Array{Complex{T}, 3}` and `Λ` into a fresh
`Vector{T}`. Throws `DimensionMismatch` on shape mismatches and `ArgumentError` on non-1-based
arrays, `R ∉ 1:length(basis)`, zero, `Bool`, or non-finite `q`, `Bool`, negative, or non-finite
`Λ`, or `Bool` or non-finite `U`. It does not check or normalise the orthonormality of `U`:
callers must supply orthonormal columns (``U_{\mathrm{mat}}^\dagger U_{\mathrm{mat}} = I_R``)
when `Λ` is to hold the spectrum of ``\rho``.

    CoadjointOrbitDistribution2D(basis, f0; q = -one(T), rmax = length(basis), rtol = T(1e-10), rescale_mass = true)

Construct a positive rank-`R` 2D2V coadjoint-orbit distribution from `f0(x, y, vx, vy)` via
positive square-root factorisation. Negative values are clipped to zero; non-finite values throw
`ArgumentError`. An identically zero (or non-positive) `f0` yields rank `1` with `Λ = [zero(T)]`
and a canonical unit orbital. Keeps `R = min(rmax, r_tol)` modes with
``\Lambda_a \ge \mathrm{rtol} \cdot \Lambda_1`` (at least one mode) and rescales `Λ` to preserve
total projected mass when `rescale_mass && R < length(basis)`.

    CoadjointOrbitDistribution2D(basis, gx, gy, Fvx, Fvy; q = -one(T), rx = basis.Nx, ry = basis.Ny, rtol = T(1e-10), rescale_mass = true)

Separable positive-factorisation constructor for ``f_0(x, y, v_x, v_y) = g_x(x) g_y(y) F_{v_x}(v_x) F_{v_y}(v_y)``
that factorises the 1D `x` and `y` positive factor matrices independently in ``O(N_x^3 + N_y^3)``
time and forms the exact Kronecker orbitals ``U_{i,j,c} = U_{x,i,a} U_{y,j,b}``. Negative values
of ``g_x(x) F_{v_x}(v_x)`` and ``g_y(y) F_{v_y}(v_y)`` are clipped to zero independently per axis,
matching the general `f0` constructor whenever ``g_x(x) F_{v_x}(v_x) \ge 0`` and
``g_y(y) F_{v_y}(v_y) \ge 0``.

[`coadjoint_invariants`](@ref)`(d)` returns the exact typed `NamedTuple`
`(; mass, energy_kinetic, energy_potential, energy, momentum_x, momentum_y, purity_casimir,
cubic_casimir, gauss_error, max_orthonormality_error)` with every field of type `T`:

  - exact 2D periodic Poisson solve ``-\Delta \phi = q (n - \bar{n})``,
    `energy_potential = T(0.5) * q * hx * hy * dot(n, ϕ)`, exact
    `energy == energy_kinetic + energy_potential`;
  - scaled `purity_casimir = Tr((G_ov Λ)^2) / (8π^2 ħ^2)` and
    `cubic_casimir = Tr((G_ov Λ)^3) / (48π^4 ħ^4)` avoiding premature `Λ^2` / `Λ^3` overflow;
  - `gauss_error = max|-Δ ϕ - q (n - n_bar)|` and elementwise
    `max_orthonormality_error = max_{a,b} |(U_mat' * U_mat - I_R)[a, b]|`.

Unscaled operator intermediates (plain-`T` FFTs, SVDs, and orbital squares `abs2(U)`) follow the
plain-`T` boundary and can overflow or underflow near `floatmax(T)` or `floatmin(T)`.
"""
mutable struct CoadjointOrbitDistribution2D{T <: Union{Float32, Float64}}
    const basis::CoadjointFourierBasis2D{T}
    const q::T
    U::Array{Complex{T}, 3}
    Λ::Vector{T}

    function CoadjointOrbitDistribution2D(basis::CoadjointFourierBasis2D{T},
            U::AbstractArray{<:Number, 3}, Λ::AbstractVector{<:Real};
            q::Real = -one(T)) where {T <: Union{Float32, Float64}}
        q_T, U_T, Λ_T = _validate_orbit_factors_2d(basis, U, Λ, q)
        return new{T}(basis, q_T, U_T, Λ_T)
    end
end

function _canonical_unit_orbital_2d(
        basis::CoadjointFourierBasis2D{T}) where {T <: Union{Float32, Float64}}
    U = zeros(Complex{T}, basis.Nx, basis.Ny, 1)
    U[1, 1, 1] = one(Complex{T})
    return U
end

function _validate_rtol_2d(
        ::Type{T}, rtol::Real) where {T <: Union{Float32, Float64}}
    !(rtol isa Bool) || throw(ArgumentError(
        "CoadjointOrbitDistribution2D: rtol must be a real number, got Bool $rtol"))
    rtol_T = convert(T, rtol)
    isfinite(rtol_T) && rtol_T >= zero(T) || throw(ArgumentError(
        "CoadjointOrbitDistribution2D: rtol must be finite and ≥ 0 in $T, got $rtol"))
    return rtol_T
end

function _build_positive_factor_2d(
        basis::CoadjointFourierBasis2D{T}, f0) where {T <: Union{Float32, Float64}}
    Nx, Ny = basis.Nx, basis.Ny
    N_tot = Nx * Ny
    x, y = basis.x, basis.y
    vx, vy = basis.vx, basis.vy

    cx = Matrix{Complex{T}}(undef, Nx, Nx)
    @inbounds for m in 1:Nx
        for i in 1:Nx
            cx[i, m] = cispi(T(2 * mod((i - 1) * (m - 1), Nx)) / T(Nx))
        end
    end
    cy = Matrix{Complex{T}}(undef, Ny, Ny)
    @inbounds for n in 1:Ny
        for j in 1:Ny
            cy[j, n] = cispi(T(2 * mod((j - 1) * (n - 1), Ny)) / T(Ny))
        end
    end

    sqrt_vol = (sqrt(basis.hx) * sqrt(basis.hy)) * (sqrt(basis.hvx) * sqrt(basis.hvy))
    A = zeros(Complex{T}, N_tot, N_tot)
    @inbounds for n in 1:Ny
        vyn = vy[n]
        for m in 1:Nx
            vxm = vx[m]
            col = m + (n - 1) * Nx
            for j in 1:Ny
                yj = y[j]
                cy_jn = cy[j, n]
                row_off = (j - 1) * Nx
                for i in 1:Nx
                    f_raw = f0(x[i], yj, vxm, vyn)
                    !(f_raw isa Bool) || throw(ArgumentError(
                        "CoadjointOrbitDistribution2D: f0 must return a real number, got Bool $f_raw"))
                    fv = convert(T, f_raw)
                    isfinite(fv) || throw(ArgumentError(
                        "CoadjointOrbitDistribution2D: f0 returned non-finite value $f_raw " *
                        "at ($(x[i]), $yj, $vxm, $vyn)"))
                    if fv > zero(T)
                        A[row_off + i, col] = (sqrt_vol * sqrt(fv)) * (cx[i, m] * cy_jn)
                    end
                end
            end
        end
    end
    return A
end

function CoadjointOrbitDistribution2D(basis::CoadjointFourierBasis2D{T}, f0;
        q::Real = -one(T), rmax::Integer = length(basis), rtol::Real = T(1e-10),
        rescale_mass::Bool = true) where {T <: Union{Float32, Float64}}
    N_tot = length(basis)
    !(rmax isa Bool) && 1 <= rmax <= N_tot || throw(ArgumentError(
        "CoadjointOrbitDistribution2D: rmax = $rmax must be an integer in 1:$N_tot"))
    rtol_T = _validate_rtol_2d(T, rtol)
    q_T = _validate_charge_2d(T, q, "CoadjointOrbitDistribution2D")

    A = _build_positive_factor_2d(basis, f0)
    F = svd!(A)
    Λ_all = Vector{T}(F.S .^ 2)

    if iszero(Λ_all[1])
        return CoadjointOrbitDistribution2D(
            basis, _canonical_unit_orbital_2d(basis), zeros(T, 1); q = q_T)
    end

    thresh = rtol_T * Λ_all[1]
    r_tol = max(1, count(>=(thresh), Λ_all))
    R = min(Int(rmax), r_tol)
    U_sel = reshape(Matrix{Complex{T}}(F.U[:, 1:R]), basis.Nx, basis.Ny, R)
    Λ_sel = Vector{T}(Λ_all[1:R])
    if rescale_mass && R < N_tot
        Λ_sel .*= sum(Λ_all) / sum(Λ_sel)
    end
    return CoadjointOrbitDistribution2D(basis, U_sel, Λ_sel; q = q_T)
end

function _build_separable_factor_1d(::Type{T}, grid::Vector{T},
        v::Vector{T}, h::T, hv::T, g, Fv,
        axis_name::AbstractString) where {T <: Union{Float32, Float64}}
    N = length(grid)
    g_vals = Vector{T}(undef, N)
    Fv_vals = Vector{T}(undef, N)
    for i in 1:N
        gv_raw = g(grid[i])
        !(gv_raw isa Bool) || throw(ArgumentError(
            "CoadjointOrbitDistribution2D: g$axis_name must return a real number, got Bool $gv_raw"))
        gv = convert(T, gv_raw)
        isfinite(gv) || throw(ArgumentError(
            "CoadjointOrbitDistribution2D: g$axis_name returned non-finite value $gv_raw at $(grid[i])"))
        g_vals[i] = gv
    end
    for m in 1:N
        fv_raw = Fv(v[m])
        !(fv_raw isa Bool) || throw(ArgumentError(
            "CoadjointOrbitDistribution2D: Fv$axis_name must return a real number, got Bool $fv_raw"))
        fv = convert(T, fv_raw)
        isfinite(fv) || throw(ArgumentError(
            "CoadjointOrbitDistribution2D: Fv$axis_name returned non-finite value $fv_raw at $(v[m])"))
        Fv_vals[m] = fv
    end
    sqrt_hhv = sqrt(h) * sqrt(hv)
    A = zeros(Complex{T}, N, N)
    @inbounds for m in 1:N
        fvm = Fv_vals[m]
        for i in 1:N
            val = g_vals[i] * fvm
            if val > zero(T)
                phase = cispi(T(2 * mod((i - 1) * (m - 1), N)) / T(N))
                A[i, m] = (sqrt_hhv * sqrt(val)) * phase
            end
        end
    end
    return A
end

function CoadjointOrbitDistribution2D(basis::CoadjointFourierBasis2D{T},
        gx, gy, Fvx, Fvy; q::Real = -one(T), rx::Integer = basis.Nx,
        ry::Integer = basis.Ny, rtol::Real = T(1e-10),
        rescale_mass::Bool = true) where {T <: Union{Float32, Float64}}
    !(rx isa Bool) && 1 <= rx <= basis.Nx || throw(ArgumentError(
        "CoadjointOrbitDistribution2D: rx = $rx must be an integer in 1:$(basis.Nx)"))
    !(ry isa Bool) && 1 <= ry <= basis.Ny || throw(ArgumentError(
        "CoadjointOrbitDistribution2D: ry = $ry must be an integer in 1:$(basis.Ny)"))
    rtol_T = _validate_rtol_2d(T, rtol)
    q_T = _validate_charge_2d(T, q, "CoadjointOrbitDistribution2D")

    Ax = _build_separable_factor_1d(
        T, basis.x, basis.vx, basis.hx, basis.hvx, gx, Fvx, "x")
    Ay = _build_separable_factor_1d(
        T, basis.y, basis.vy, basis.hy, basis.hvy, gy, Fvy, "y")

    Fx = svd!(Ax)
    Fy = svd!(Ay)
    Λx_all = Vector{T}(Fx.S .^ 2)
    Λy_all = Vector{T}(Fy.S .^ 2)

    if iszero(Λx_all[1]) || iszero(Λy_all[1])
        return CoadjointOrbitDistribution2D(
            basis, _canonical_unit_orbital_2d(basis), zeros(T, 1); q = q_T)
    end

    r_x = min(Int(rx), max(1, count(>=(rtol_T * Λx_all[1]), Λx_all)))
    r_y = min(Int(ry), max(1, count(>=(rtol_T * Λy_all[1]), Λy_all)))

    pairs = Vector{Tuple{T, Int, Int}}(undef, r_x * r_y)
    idx = 0
    @inbounds for b in 1:r_y
        ly = Λy_all[b]
        for a in 1:r_x
            idx += 1
            pairs[idx] = (Λx_all[a] * ly, a, b)
        end
    end
    sort!(pairs; by = p -> (-p[1], p[2], p[3]))

    if iszero(pairs[1][1])
        return CoadjointOrbitDistribution2D(
            basis, _canonical_unit_orbital_2d(basis), zeros(T, 1); q = q_T)
    end

    thresh = rtol_T * pairs[1][1]
    R = max(1, count(p -> p[1] >= thresh, pairs))

    Nx, Ny = basis.Nx, basis.Ny
    Ux = Fx.U
    Uy = Fy.U
    U_sel = Array{Complex{T}, 3}(undef, Nx, Ny, R)
    Λ_sel = Vector{T}(undef, R)
    @inbounds for c in 1:R
        w, a, b = pairs[c]
        Λ_sel[c] = w
        for j in 1:Ny
            uy_jb = Uy[j, b]
            for i in 1:Nx
                U_sel[i, j, c] = Ux[i, a] * uy_jb
            end
        end
    end
    if rescale_mass && R < Nx * Ny
        Λ_sel .*= (sum(Λx_all) * sum(Λy_all)) / sum(Λ_sel)
    end
    return CoadjointOrbitDistribution2D(basis, U_sel, Λ_sel; q = q_T)
end

Base.eltype(::CoadjointOrbitDistribution2D{T}) where {T} = T
Base.size(d::CoadjointOrbitDistribution2D) = size(d.U)
Base.size(d::CoadjointOrbitDistribution2D, dim::Integer) = size(d.U, dim)

function _check_distribution_2d_shape(
        d::CoadjointOrbitDistribution2D, context::AbstractString)
    Nx, Ny = d.basis.Nx, d.basis.Ny
    (size(d.U, 1) == Nx && size(d.U, 2) == Ny) || throw(DimensionMismatch(
        "$context: d.U has spatial size ($(size(d.U, 1)), $(size(d.U, 2))), expected ($Nx, $Ny)"))
    length(d.Λ) == size(d.U, 3) || throw(DimensionMismatch(
        "$context: d.Λ has length $(length(d.Λ)), expected $(size(d.U, 3))"))
    return nothing
end

# Scaled 2D purity Casimir Tr((G_ov Λ)^2) / (8π^2 ħ^2) and cubic Casimir
# Tr((G_ov Λ)^3) / (48π^4 ħ^4), normalised by max(Λ) and rescaled via frexp/ldexp
# so extreme Λ or hbar values never suffer premature Λ^2 / Λ^3 overflow or underflow.
function _casimirs_2d(
        G_ov::Matrix{Complex{T}}, Λ::Vector{T}, hbar::T) where {T <:
                                                                Union{Float32, Float64}}
    R = length(Λ)
    M = maximum(Λ; init = zero(T))
    iszero(M) && return zero(T), zero(T)
    isfinite(M) || return T(NaN), T(NaN)

    Λ_hat = Vector{T}(undef, R)
    @inbounds for a in 1:R
        Λ_hat[a] = Λ[a] / M
    end

    # t2 = Tr((G_ov * Diagonal(Λ_hat))^2)
    t2 = zero(T)
    @inbounds for b in 1:R
        lb = Λ_hat[b]
        iszero(lb) && continue
        for a in 1:R
            la = Λ_hat[a]
            iszero(la) && continue
            t2 += (la * lb) * abs2(G_ov[a, b])
        end
    end

    # t3 = Re(Tr((G_ov * Diagonal(Λ_hat))^3))
    A = Matrix{Complex{T}}(undef, R, R)
    @inbounds for b in 1:R
        lb = Λ_hat[b]
        for a in 1:R
            A[a, b] = G_ov[a, b] * lb
        end
    end
    A2 = A * A
    t3 = zero(T)
    @inbounds for b in 1:R
        for a in 1:R
            t3 += real(A2[a, b] * A[b, a])
        end
    end

    m_M, e_M = frexp(M)
    m_h, e_h = frexp(hbar)

    purity = if iszero(t2)
        zero(T)
    elseif !isfinite(t2)
        t2
    else
        m_t2, e_t2 = frexp(t2)
        mant2 = (m_t2 * (m_M * m_M)) / ((T(8) * T(π)^2) * (m_h * m_h))
        ldexp(mant2, e_t2 + 2 * e_M - 2 * e_h)
    end

    cubic = if iszero(t3)
        zero(T)
    elseif !isfinite(t3)
        t3
    else
        m_t3, e_t3 = frexp(t3)
        m_h2 = m_h * m_h
        mant3 = (m_t3 * ((m_M * m_M) * m_M)) / ((T(48) * (T(π)^2 * T(π)^2)) * (m_h2 * m_h2))
        ldexp(mant3, e_t3 + 3 * e_M - 4 * e_h)
    end

    return purity, cubic
end

@doc raw"""
    coadjoint_invariants(d::CoadjointOrbitDistribution2D{T})

Compute the exact 2D2V operator invariants of `d` in precision `T`, returning a `NamedTuple` with
fields `mass`, `energy_kinetic`, `energy_potential`, `energy`, `momentum_x`, `momentum_y`,
`purity_casimir`, `cubic_casimir`, `gauss_error`, and `max_orthonormality_error`, each of type `T`.

Solves the zero-mean 2D periodic Poisson equation ``-\Delta \phi = q (n - \bar{n})`` spectrally
using `d.basis.G_hat`, with `energy_potential = T(0.5) * q * hx * hy * dot(n, ϕ)`, exact
`energy == energy_kinetic + energy_potential`, `gauss_error = max|-Δ ϕ - q (n - n_bar)|`, and
`max_orthonormality_error = max_{a,b} |(U_mat' * U_mat - I_R)[a, b]|`. Both
`purity_casimir = Tr((G_ov Λ)^2) / (8π^2 ħ^2)` and `cubic_casimir = Tr((G_ov Λ)^3) / (48π^4 ħ^4)`
are rescaled via `frexp`/`ldexp` to avoid premature `Λ^2` / `Λ^3` overflow or underflow.

Throws `DimensionMismatch` if `d.U` or `d.Λ` has been rebound to incompatible dimensions. Unscaled
density sums and 2D FFTs evaluate in plain `T` arithmetic and can overflow or underflow near
`floatmax(T)` or `floatmin(T)`.
"""
function coadjoint_invariants(
        d::CoadjointOrbitDistribution2D{T}) where {T <: Union{Float32, Float64}}
    _check_distribution_2d_shape(d, "coadjoint_invariants")
    basis = d.basis
    U = d.U
    Λ = d.Λ
    q = d.q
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

    n_hat = fft(n_c)
    ϕ_hat = Matrix{Complex{T}}(undef, Nx, Ny)
    lap_hat = Matrix{Complex{T}}(undef, Nx, Ny)
    @inbounds for j in 1:Ny, i in 1:Nx

        ph = (q * basis.G_hat[i, j]) * n_hat[i, j]
        ϕ_hat[i, j] = ph
        lap_hat[i, j] = basis.k2[i, j] * ph
    end
    ϕ = real.(ifft(ϕ_hat))
    neg_lap_ϕ = real.(ifft(lap_hat))

    mass = (basis.hx * basis.hy) * sum(n)
    n_bar = (mass / basis.Lx) / basis.Ly
    energy_potential = (T(0.5) * q) * (basis.hx * basis.hy) * dot(n, ϕ)

    gauss_error = zero(T)
    @inbounds for j in 1:Ny, i in 1:Nx

        err_ij = abs(neg_lap_ϕ[i, j] - q * (n[i, j] - n_bar))
        gauss_error = max(gauss_error, err_ij)
    end

    Uk = fft(U, (1, 2))
    inv_N = inv(T(Nx) * T(Ny))
    energy_kinetic = zero(T)
    momentum_x = zero(T)
    momentum_y = zero(T)
    Tx, Ty = basis.Tx, basis.Ty
    vx, vy = basis.vx, basis.vy
    @inbounds for a in 1:R
        la = Λ[a] * inv_N
        iszero(la) && continue
        for j in 1:Ny
            tyj = Ty[j]
            vyj = vy[j]
            for i in 1:Nx
                a2 = abs2(Uk[i, j, a])
                w = la * a2
                energy_kinetic += w * Tx[i] + w * tyj
                momentum_x += w * vx[i]
                momentum_y += w * vyj
            end
        end
    end

    U_mat = reshape(U, Nx * Ny, R)
    G_ov = Matrix{Complex{T}}(adjoint(U_mat) * U_mat)
    purity_casimir, cubic_casimir = _casimirs_2d(G_ov, Λ, basis.hbar)
    max_orthonormality_error = _max_gram_error(G_ov)
    energy = energy_kinetic + energy_potential

    return (; mass, energy_kinetic, energy_potential, energy,
        momentum_x, momentum_y, purity_casimir, cubic_casimir,
        gauss_error, max_orthonormality_error)
end

struct _Fourier2DWorkspaceData{T <: Union{Float32, Float64}, PFU, PBU, PF2, PB2}
    q::T
    n::Matrix{T}
    ϕ::Matrix{T}
    n_c::Matrix{Complex{T}}
    n_hat::Matrix{Complex{T}}
    ϕ_hat::Matrix{Complex{T}}
    ϕ_c::Matrix{Complex{T}}
    U_backup::Array{Complex{T}, 3}
    plan_fft_U::PFU
    plan_ifft_U::PBU
    plan_fft_2d::PF2
    plan_ifft_2d::PB2
end

function _build_workspace_data_2d(
        basis::CoadjointFourierBasis2D{T}, R::Int, q::T) where {T <:
                                                                Union{Float32, Float64}}
    Nx, Ny = basis.Nx, basis.Ny
    n = Matrix{T}(undef, Nx, Ny)
    ϕ = Matrix{T}(undef, Nx, Ny)
    n_c = zeros(Complex{T}, Nx, Ny)
    n_hat = zeros(Complex{T}, Nx, Ny)
    ϕ_hat = zeros(Complex{T}, Nx, Ny)
    ϕ_c = zeros(Complex{T}, Nx, Ny)
    U_backup = Array{Complex{T}, 3}(undef, Nx, Ny, R)
    U_plan = zeros(Complex{T}, Nx, Ny, R)
    plan_fft_U = plan_fft!(U_plan, (1, 2))
    plan_ifft_U = plan_ifft!(U_plan, (1, 2))
    plan_fft_2d = plan_fft(n_c)
    plan_ifft_2d = plan_ifft(ϕ_hat)
    return _Fourier2DWorkspaceData(
        q, n, ϕ, n_c, n_hat, ϕ_hat, ϕ_c, U_backup,
        plan_fft_U, plan_ifft_U, plan_fft_2d, plan_ifft_2d)
end

function CoadjointWorkspace(
        basis::CoadjointFourierBasis2D{T}, rank::Integer;
        q::Real = -one(T)) where {T <: Union{Float32, Float64}}
    !(rank isa Bool) || throw(ArgumentError(
        "CoadjointWorkspace: rank must be an integer in 1:$(length(basis)), got Bool $rank"))
    r = _validate_workspace_rank(length(basis), rank)
    q_T = _validate_charge_2d(T, q, "CoadjointWorkspace")
    data = _build_workspace_data_2d(basis, r, q_T)
    return CoadjointWorkspace(basis, r, data)
end

function CoadjointWorkspace(
        d::CoadjointOrbitDistribution2D{T}) where {T <: Union{Float32, Float64}}
    _check_distribution_2d_shape(d, "CoadjointWorkspace")
    return CoadjointWorkspace(d.basis, size(d.U, 3); q = d.q)
end

function _check_coadjoint_workspace_2d(d::CoadjointOrbitDistribution2D{TD},
        ws::CoadjointWorkspace{TW},
        context::AbstractString = "coadjoint_step!") where {TD, TW}
    _check_distribution_2d_shape(d, context)
    if !(ws.basis isa CoadjointFourierBasis2D) || !(ws.data isa _Fourier2DWorkspaceData)
        throw(ArgumentError(
            "$context: workspace basis kind ($(nameof(typeof(ws.basis)))) does not match " *
            "distribution basis kind (CoadjointFourierBasis2D)"))
    end
    TD === TW || throw(ArgumentError(
        "$context: workspace element type $TW does not match distribution element type $TD"))
    (ws.basis.Nx == d.basis.Nx && ws.basis.Ny == d.basis.Ny) || throw(ArgumentError(
        "$context: workspace grid size ($(ws.basis.Nx), $(ws.basis.Ny)) does not match " *
        "distribution grid size ($(d.basis.Nx), $(d.basis.Ny))"))
    ws.basis.x_domain == d.basis.x_domain || throw(ArgumentError(
        "$context: workspace x_domain $(ws.basis.x_domain) does not match " *
        "distribution x_domain $(d.basis.x_domain)"))
    ws.basis.y_domain == d.basis.y_domain || throw(ArgumentError(
        "$context: workspace y_domain $(ws.basis.y_domain) does not match " *
        "distribution y_domain $(d.basis.y_domain)"))
    ws.basis.hbar == d.basis.hbar || throw(ArgumentError(
        "$context: workspace hbar $(ws.basis.hbar) does not match " *
        "distribution hbar $(d.basis.hbar)"))
    ws.data.q == d.q || throw(ArgumentError(
        "$context: workspace charge q $(ws.data.q) does not match " *
        "distribution charge q $(d.q)"))
    R = size(d.U, 3)
    ws.rank == R || throw(ArgumentError(
        "$context: workspace rank $(ws.rank) does not match distribution rank $R"))
    return nothing
end

# Exact overflow/underflow-safe phase -(w * τ * energy) / hbar via IEEE 754 exponent arithmetic.
@noinline function _exact_phase_2d(
        w::T, τ::T, energy::T, hbar::T) where {T <: Union{Float32, Float64}}
    (isfinite(w) && isfinite(τ) && isfinite(energy) && isfinite(hbar)) || return T(NaN)
    (iszero(w) || iszero(τ) || iszero(energy)) && return zero(T)
    m_w, e_w = frexp(w)
    m_t, e_t = frexp(τ)
    m_e, e_e = frexp(energy)
    m_h, e_h = frexp(hbar)
    return ldexp(-(((m_w * m_t) * m_e) / m_h), e_w + e_t + e_e - e_h)
end

@noinline function _exact_potential_phase_2d(
        w::T, τ::T, q::T, ϕ::T, hbar::T) where {T <: Union{Float32, Float64}}
    (isfinite(w) && isfinite(τ) && isfinite(q) && isfinite(ϕ) && isfinite(hbar)) ||
        return T(NaN)
    (iszero(w) || iszero(τ) || iszero(q) || iszero(ϕ)) && return zero(T)
    m_w, e_w = frexp(w)
    m_t, e_t = frexp(τ)
    m_q, e_q = frexp(q)
    m_p, e_p = frexp(ϕ)
    m_h, e_h = frexp(hbar)
    return ldexp(-((((m_w * m_t) * m_q) * m_p) / m_h), e_w + e_t + e_q + e_p - e_h)
end

function _fourier_2d_density_potential!(data::_Fourier2DWorkspaceData{T},
        basis::CoadjointFourierBasis2D{T}, U::Array{Complex{T}, 3},
        Λ::Vector{T}) where {T <: Union{Float32, Float64}}
    Nx, Ny, R = size(U)
    n = data.n
    ϕ = data.ϕ
    n_c = data.n_c
    n_hat = data.n_hat
    ϕ_hat = data.ϕ_hat
    ϕ_c = data.ϕ_c
    q = data.q
    inv_hxhy = inv(basis.hx * basis.hy)

    @inbounds for j in 1:Ny, i in 1:Nx

        s = zero(T)
        for a in 1:R
            s += Λ[a] * abs2(U[i, j, a])
        end
        nij = s * inv_hxhy
        n[i, j] = nij
        n_c[i, j] = Complex{T}(nij)
    end
    mul!(n_hat, data.plan_fft_2d, n_c)
    G_hat = basis.G_hat
    @inbounds for j in 1:Ny, i in 1:Nx

        ϕ_hat[i, j] = (q * G_hat[i, j]) * n_hat[i, j]
    end
    mul!(ϕ_c, data.plan_ifft_2d, ϕ_hat)
    @inbounds for j in 1:Ny, i in 1:Nx

        ϕ[i, j] = real(ϕ_c[i, j])
    end
    return ϕ
end

function _fourier_2d_kinetic_step!(U::Array{Complex{T}, 3},
        basis::CoadjointFourierBasis2D{T}, data::_Fourier2DWorkspaceData{T},
        w::T, τ::T) where {T <: Union{Float32, Float64}}
    Nx, Ny, R = size(U)
    hbar = basis.hbar
    Tx = basis.Tx
    Ty = basis.Ty
    τ_w = w * τ
    s = τ_w / hbar
    fast_scale = isfinite(τ_w) && isfinite(s) &&
                 (iszero(τ) || (abs(τ_w) >= floatmin(T) && abs(s) >= floatmin(T)))

    mul!(U, data.plan_fft_U, U)
    @inbounds for j in 1:Ny
        tyj = Ty[j]
        θy = if iszero(tyj)
            zero(T)
        else
            t = fast_scale ? -(s * tyj) : _exact_phase_2d(w, τ, tyj, hbar)
            isfinite(t) ? t : _exact_phase_2d(w, τ, tyj, hbar)
        end
        isfinite(θy) || _throw_phase_overflow("2D Fourier kinetic", T)
        for i in 1:Nx
            txi = Tx[i]
            iszero(txi) && iszero(tyj) && continue
            θx = if iszero(txi)
                zero(T)
            else
                t = fast_scale ? -(s * txi) : _exact_phase_2d(w, τ, txi, hbar)
                isfinite(t) ? t : _exact_phase_2d(w, τ, txi, hbar)
            end
            θ = θx + θy
            isfinite(θ) || _throw_phase_overflow("2D Fourier kinetic", T)
            p = cis(θ)
            for a in 1:R
                U[i, j, a] *= p
            end
        end
    end
    mul!(U, data.plan_ifft_U, U)
    return nothing
end

function _fourier_2d_potential_kick!(U::Array{Complex{T}, 3}, Λ::Vector{T},
        basis::CoadjointFourierBasis2D{T}, data::_Fourier2DWorkspaceData{T},
        w::T, τ::T) where {T <: Union{Float32, Float64}}
    Nx, Ny, R = size(U)
    hbar = basis.hbar
    q = data.q
    ϕ = _fourier_2d_density_potential!(data, basis, U, Λ)
    τ_w = w * τ
    prod_tq = τ_w * q
    s = prod_tq / hbar
    fast_scale = isfinite(τ_w) && isfinite(prod_tq) && isfinite(s) &&
                 (iszero(τ) ||
                  (abs(τ_w) >= floatmin(T) && abs(prod_tq) >= floatmin(T) &&
                   abs(s) >= floatmin(T)))

    @inbounds for j in 1:Ny, i in 1:Nx

        ϕij = ϕ[i, j]
        if !isfinite(ϕij)
            _throw_phase_overflow("2D Fourier potential kick", T)
        end
        iszero(ϕij) && continue
        θ = fast_scale ? -(s * ϕij) : _exact_potential_phase_2d(w, τ, q, ϕij, hbar)
        if !isfinite(θ)
            θ = _exact_potential_phase_2d(w, τ, q, ϕij, hbar)
        end
        isfinite(θ) || _throw_phase_overflow("2D Fourier potential kick", T)
        p = cis(θ)
        for a in 1:R
            U[i, j, a] *= p
        end
    end
    return nothing
end

# Symmetric Strang substep T(w * τ / 2) ∘ V(w * τ) ∘ T(w * τ / 2).
function _fourier_2d_strang_substep!(U::Array{Complex{T}, 3}, Λ::Vector{T},
        basis::CoadjointFourierBasis2D{T}, data::_Fourier2DWorkspaceData{T},
        w::T, τ::T) where {T <: Union{Float32, Float64}}
    w_half = T(0.5) * w
    _fourier_2d_kinetic_step!(U, basis, data, w_half, τ)
    _fourier_2d_potential_kick!(U, Λ, basis, data, w, τ)
    _fourier_2d_kinetic_step!(U, basis, data, w_half, τ)
    return nothing
end

function _coadjoint_step_2d_impl!(d::CoadjointOrbitDistribution2D{T},
        method::CoadjointSplitting,
        workspace::CoadjointWorkspace{T, CoadjointFourierBasis2D{T}},
        τ_T::T) where {T <: Union{Float32, Float64}}
    U = d.U
    Λ = d.Λ
    basis = d.basis
    data = workspace.data
    copyto!(data.U_backup, U)
    try
        if method.order == 2
            _fourier_2d_strang_substep!(U, Λ, basis, data, one(T), τ_T)
        else
            w1, w0 = _yoshida_weights(T)
            _fourier_2d_strang_substep!(U, Λ, basis, data, w1, τ_T)
            _fourier_2d_strang_substep!(U, Λ, basis, data, w0, τ_T)
            _fourier_2d_strang_substep!(U, Λ, basis, data, w1, τ_T)
        end
    catch
        copyto!(U, data.U_backup)
        rethrow()
    end
    return d
end

function coadjoint_step!(d::CoadjointOrbitDistribution2D{T}, method::CoadjointSplitting,
        workspace::CoadjointWorkspace, τ::Real) where {T <: Union{Float32, Float64}}
    _check_coadjoint_workspace_2d(d, workspace, "coadjoint_step!")
    τ_T = _finite_step(τ, T)
    _resolve_coadjoint_tol(method.tol, T)
    all(isfinite, d.U) || throw(ArgumentError(
        "coadjoint_step!: d.U contains non-finite entries"))
    all(isfinite, d.Λ) || throw(ArgumentError(
        "coadjoint_step!: d.Λ contains non-finite entries"))
    all(>=(zero(T)), d.Λ) || throw(ArgumentError(
        "coadjoint_step!: d.Λ entries must be non-negative"))
    iszero(τ_T) && return d
    return _coadjoint_step_2d_impl!(d, method, workspace, τ_T)
end

function coadjoint_step!(
        d::CoadjointOrbitDistribution2D, method::CoadjointSplitting, τ::Real)
    return coadjoint_step!(d, method, CoadjointWorkspace(d), τ)
end
