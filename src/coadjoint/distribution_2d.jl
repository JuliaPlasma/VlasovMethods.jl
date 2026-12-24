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
    # The Nyquist-zeroed first derivative drops the field component along a Nyquist axis but
    # keeps the others, so the field of a Nyquist mode would carry only part of its potential
    # energy. The Poisson solve therefore gives every mode with a Nyquist index no potential
    nyq_x, nyq_y = Nx_int ÷ 2 + 1, Ny_int ÷ 2 + 1
    @inbounds for j in 1:Ny_int
        kyj = ky[j]
        kyj2 = kyj * kyj
        kydj = ky_d1[j]
        for i in 1:Nx_int
            kxi = kx[i]
            k2_ij = kxi * kxi + kyj2
            k2[i, j] = k2_ij
            G_hat[i, j] = ((i == 1 && j == 1) || i == nyq_x || j == nyq_y) ? zero(T) :
                          inv(k2_ij)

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
Poisson Green multipliers `G_hat` (`0` at `(1, 1)`, at the x-Nyquist index `i = Nx ÷ 2 + 1` and
at the y-Nyquist index `j = Ny ÷ 2 + 1`, and `inv(k2[i, j])` elsewhere: the Nyquist-zeroed first
derivative would turn such a mode into a field with only part of its potential energy), and the
orthogonal 2D Leray projection matrices `Pxx`, `Pxy`, `Pyy` onto
``k_{x,d1} v_x + k_{y,d1} v_y = 0`` (identity where ``k_{x,d1} = k_{y,d1} = 0``).

When `T` is not given explicitly, it is promoted from the domain endpoints (or `Lx`, `Ly`),
with integer inputs promoted to `Float64`. Throws `ArgumentError` for unsupported `T`, odd,
`< 2`, `> typemax(Int)`, or `Bool` `Nx`/`Ny`, non-finite, non-increasing, `Bool`,
node-collapsing, or materially nonuniform domains in `T`, non-finite, non-positive, subnormal,
or `Bool` `hbar`, or extreme scales that overflow the spectral operators in `T`.
"""
struct CoadjointFourierBasis2D{T <: Union{Float32, Float64}} <: AbstractCoadjointBasis2D{T}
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
    !(eltype(U) === Bool || eltype(U) === Complex{Bool}) ||
        throw(ArgumentError(
            "CoadjointOrbitDistribution2D: U entries must be numeric, not Bool"))
    eltype(Λ) !== Bool ||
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

The type does not subtype `DistributionFunction`, because it provides no pointwise evaluation of
the distribution function.

Fields:

  - `basis::CoadjointFourierBasis2D{T}` (`const`): 2D periodic Fourier spectral basis;
  - `q::T` (`const`): particle charge (finite and nonzero);
  - `B0::T` (`const`): uniform external magnetic field ``\mathbf{B}_0 = B_0 \hat{\mathbf{z}}``
    (finite; default `zero(T)`); nonzero `B0` requires periodic Dirac flux quantisation
    ``q B_0 L_x L_y / (2\pi \hbar) \in \mathbb{Z} \setminus \{0\}`` (see
    [`coadjoint_magnetic_hbar`](@ref));
  - `U::Array{Complex{T}, 3}` (`const`): `Nx × Ny × R` orbital tensor;
  - `Λ::Vector{T}` (`const`): length-`R` vector of non-negative orbital weights;
  - `losses` (`const`): the shares `(; rank, clipped, outside)` of the profile, each of type `T`,
    that the constructor dropped, as [`CoadjointOrbitDistribution`](@ref) defines them.

`U` and `Λ` cannot be rebound and are updated in place.

    CoadjointOrbitDistribution2D(basis, U, Λ; q = -one(T), B0 = zero(T),
        losses = (; rank = 0, clipped = 0, outside = 0))

Direct constructor copying `U` into a fresh `Array{Complex{T}, 3}` and `Λ` into a fresh
`Vector{T}`. Throws `DimensionMismatch` on shape mismatches and `ArgumentError` on non-1-based
arrays, `R ∉ 1:length(basis)`, zero, `Bool`, or non-finite `q`, `Bool` array, negative, or
non-finite `Λ`, `Bool` or `Complex{Bool}` array or non-finite `U`, or a `B0` that is `Bool`,
non-finite, nonzero but zero in `T`, or
not verifiably flux-quantised in `T`. It does not check or normalise the orthonormality of `U`:
callers must supply orthonormal columns (``U_{\mathrm{mat}}^\dagger U_{\mathrm{mat}} = I_R``)
when `Λ` is to hold the spectrum of ``\rho``.

    CoadjointOrbitDistribution2D(basis, f0; q = -one(T), rmax = length(basis), rtol = T(1e-10), rescale_mass = true)

Construct a positive rank-`R` 2D2V coadjoint-orbit distribution from `f0(x, y, vx, vy)` via
positive square-root factorisation. Negative values are clipped to zero; non-finite values on the
lattice throw `ArgumentError`. An identically zero (or non-positive) `f0` yields rank `1` with `Λ = [zero(T)]`
and a canonical unit orbital. Keeps `R = min(rmax, r_tol)` modes with
``\Lambda_a \ge \mathrm{rtol} \cdot \Lambda_1`` (at least one mode) and rescales `Λ` to preserve
total projected mass when `rescale_mass && R < length(basis)`. Stores what it dropped in `losses`
and logs a warning for a loss above its bound; the sums for `losses` take ``9 (N_x N_y)^2`` calls of
`f0`.

    CoadjointOrbitDistribution2D(basis, gx, gy, Fvx, Fvy; q = -one(T), rx = basis.Nx, ry = basis.Ny, rtol = T(1e-10), rescale_mass = true)

Separable positive-factorisation constructor for ``f_0(x, y, v_x, v_y) = g_x(x) g_y(y) F_{v_x}(v_x) F_{v_y}(v_y)``
that factorises the 1D `x` and `y` positive factor matrices independently in ``O(N_x^3 + N_y^3)``
time and forms the exact Kronecker orbitals ``U_{i,j,c} = U_{x,i,a} U_{y,j,b}``. Negative values
of ``g_x(x) F_{v_x}(v_x)`` and ``g_y(y) F_{v_y}(v_y)`` are clipped to zero independently per axis,
matching the general `f0` constructor whenever ``g_x(x) F_{v_x}(v_x) \ge 0`` and
``g_y(y) F_{v_y}(v_y) \ge 0``. In `losses`, `clipped` and `outside` join the losses ``l`` of the two
axes to ``1 - \prod (1 - l)``, and `rank` also counts the cuts `rx` and `ry`; a loss above its bound
gives a warning.

[`coadjoint_invariants`](@ref)`(d)` returns the exact typed `NamedTuple`
`(; mass, energy_kinetic, energy_potential, energy, momentum_x, momentum_y, purity_casimir,
cubic_casimir, max_orthonormality_error)` with every field of type `T`:

  - exact 2D periodic Poisson solve ``-\Delta \phi = q (n - \bar{n})`` on the modes without a
    Nyquist index, `energy_potential = T(0.5) * q * hx * hy * dot(n, ϕ)`, exact
    `energy == energy_kinetic + energy_potential`;
  - `purity_casimir = Tr((G_ov Λ)^2) / (8π^2 ħ^2)` and
    `cubic_casimir = Tr((G_ov Λ)^3) / (48π^4 ħ^4)`;
  - elementwise `max_orthonormality_error = max_{a,b} |(U_mat' * U_mat - I_R)[a, b]|`.

The constructors and the invariants evaluate in plain `T` arithmetic without rescaling
intermediate quantities (FFTs, SVDs, orbital squares `abs2(U)`, `Λ^2`, `Λ^3`, `ħ^2`, `ħ^4`), so
values near `floatmin(T)` or `floatmax(T)` can underflow or overflow.
"""
mutable struct CoadjointOrbitDistribution2D{T <: Union{Float32, Float64}}
    const basis::CoadjointFourierBasis2D{T}
    const q::T
    const B0::T
    const U::Array{Complex{T}, 3}
    const Λ::Vector{T}
    const losses::_CoadjointLosses{T}

    function CoadjointOrbitDistribution2D(basis::CoadjointFourierBasis2D{T},
            U::AbstractArray{<:Number, 3}, Λ::AbstractVector{<:Real};
            q::Real = -one(T), B0::Real = zero(T),
            losses::NamedTuple = _no_losses(T)) where {T <: Union{Float32, Float64}}
        q_T, U_T, Λ_T = _validate_orbit_factors_2d(basis, U, Λ, q)
        B0_T = _validate_magnetic_field_2d(
            T, basis.Lx, basis.Ly, basis.hbar, q_T, B0, "CoadjointOrbitDistribution2D")
        losses_T = _validate_losses(T, losses, "CoadjointOrbitDistribution2D")
        return new{T}(basis, q_T, B0_T, U_T, Λ_T, losses_T)
    end
end

# Periods of the velocity lattice of each axis
function _velocity_periods(basis::CoadjointFourierBasis2D{T}) where {T}
    return T(basis.Nx) * basis.hvx, T(basis.Ny) * basis.hvy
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

    lattice = _lattice_losses(
        T, (I, v) -> f0(basis.x[I[1]], basis.y[I[2]], v...),
        CartesianIndices(size(basis)), (basis.vx, basis.vy), _velocity_periods(basis))
    report(kept) = _report_losses(
        T, "CoadjointOrbitDistribution2D", kept, sum(Λ_all), lattice)

    if iszero(Λ_all[1])
        return CoadjointOrbitDistribution2D(basis, _canonical_unit_orbital_2d(basis),
            zeros(T, 1); q = q_T, losses = report(zero(T)))
    end

    thresh = rtol_T * Λ_all[1]
    r_tol = max(1, count(>=(thresh), Λ_all))
    R = min(Int(rmax), r_tol)
    U_sel = reshape(Matrix{Complex{T}}(F.U[:, 1:R]), basis.Nx, basis.Ny, R)
    Λ_sel = Vector{T}(Λ_all[1:R])
    losses = report(sum(Λ_sel))
    if rescale_mass && R < N_tot
        Λ_sel .*= sum(Λ_all) / sum(Λ_sel)
    end
    return CoadjointOrbitDistribution2D(basis, U_sel, Λ_sel; q = q_T, losses)
end

function _build_separable_factor_1d(::Type{T}, grid::Vector{T},
        v::Vector{T}, h::T, hv::T, g, Fv,
        axis_name::AbstractString) where {T <: Union{Float32, Float64}}
    N = length(grid)
    g_vals = Vector{T}(undef, N)
    Fv_vals = Vector{T}(undef, N)
    for i in 1:N
        gv_raw = g(grid[i])
        gv = convert(T, gv_raw)
        isfinite(gv) || throw(ArgumentError(
            "CoadjointOrbitDistribution2D: g$axis_name returned non-finite value $gv_raw at $(grid[i])"))
        g_vals[i] = gv
    end
    for m in 1:N
        fv_raw = Fv(v[m])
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

    period_x, period_y = _velocity_periods(basis)
    lattice_x = _lattice_losses(T, (i, v) -> gx(basis.x[i]) * Fvx(v[1]),
        eachindex(basis.x), (basis.vx,), (period_x,))
    lattice_y = _lattice_losses(T, (j, v) -> gy(basis.y[j]) * Fvy(v[1]),
        eachindex(basis.y), (basis.vy,), (period_y,))
    report(kept) = _report_losses(T, "CoadjointOrbitDistribution2D", kept,
        sum(Λx_all) * sum(Λy_all), lattice_x, lattice_y)

    if iszero(Λx_all[1]) || iszero(Λy_all[1])
        return CoadjointOrbitDistribution2D(basis, _canonical_unit_orbital_2d(basis),
            zeros(T, 1); q = q_T, losses = report(zero(T)))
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
        return CoadjointOrbitDistribution2D(basis, _canonical_unit_orbital_2d(basis),
            zeros(T, 1); q = q_T, losses = report(zero(T)))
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
    losses = report(sum(Λ_sel))
    if rescale_mass && R < Nx * Ny
        Λ_sel .*= (sum(Λx_all) * sum(Λy_all)) / sum(Λ_sel)
    end
    return CoadjointOrbitDistribution2D(basis, U_sel, Λ_sel; q = q_T, losses)
end

@doc raw"""
    coadjoint_landau_distribution(basis::CoadjointFourierBasis2D{T}, g_xy, F_perp;
        q = -one(T), B0 = zero(T), drift = (zero(T), zero(T)),
        rmax = length(basis), rtol = T(1e-10), rescale_mass = true)

Construct a positive rank-`R` 2D2V [`CoadjointOrbitDistribution2D`](@ref) in the exact
discrete Landau eigenbasis of the periodic magnetic kinetic Hamiltonian
``\hat{H}_{\mathrm{mag}}(\mathbf{u}) = \frac{1}{2}((\hat{v}_x - u_x)^2 + (\hat{v}_y - u_y)^2)``
for a uniform external magnetic field ``\mathbf{B}_0 = B_0 \hat{\mathbf{z}}``.

The spatial profile `g_xy(x, y)` modulates the Landau equilibrium weights
``w_\alpha = (2\pi \hbar)^2 \max(F_\perp(E_\alpha), 0)`` via
``A_{(i,j),\alpha} = \sqrt{\max(g_{xy}(x_i, y_j), 0) \, w_\alpha} \, \psi_\alpha(x_i, y_j)``.
When `g_xy` is spatially uniform, the returned orbitals are exact eigenstates of
``\hat{H}_{\mathrm{mag}}(\mathbf{u})`` with zero magnetic boundary seam. They are kinetic
eigenstates, not a Vlasov–Poisson equilibrium: their density need not be uniform, so the
potential kick of [`coadjoint_step!`](@ref) can move them. The magnetic kinetic substep of
`coadjoint_step!` approximates ``\exp(-i \tau \hat{H}_{\mathrm{mag}} / \hbar)`` to second
order, so for `drift == (0, 0)` it keeps them stationary up to that splitting error.

Requires periodic Dirac flux quantisation ``q B_0 L_x L_y / (2\pi \hbar) \in \mathbb{Z} \setminus \{0\}``
whenever `B0 ≠ 0` (see [`coadjoint_magnetic_hbar`](@ref)). Works for `B0 == 0` as well.

The field `losses` of the state (see [`CoadjointOrbitDistribution`](@ref)) takes `clipped` and
`outside` from ``g_{xy}(x, y) F_\perp(|\mathbf{v} - \mathbf{u}|^2 / 2)`` on the lattice of
``(v_x, v_y)``, where a negative value of either profile counts as clipped. For ``B_0 \ne 0`` the
quantised energies give the state another mass than that lattice does, which is no loss and is not
reported as one. The energies of the lattice are then no eigenvalues, so a value of ``F_\perp`` there
that is not finite throws no error and gives losses that are `NaN`. A loss above its bound gives a
warning.
"""
function coadjoint_landau_distribution(basis::CoadjointFourierBasis2D{T},
        g_xy, F_perp; q::Real = -one(T), B0::Real = zero(T),
        drift::Tuple{Real, Real} = (zero(T), zero(T)),
        rmax::Integer = length(basis), rtol::Real = T(1e-10),
        rescale_mass::Bool = true) where {T <: Union{Float32, Float64}}
    U, Λ, q_T, B0_T, losses = _landau_orbitals_2d(
        basis, g_xy, F_perp, q, B0, drift, rmax, rtol, rescale_mass,
        "coadjoint_landau_distribution")
    return CoadjointOrbitDistribution2D(basis, U, Λ; q = q_T, B0 = B0_T, losses)
end

# Energy of the velocity (vx, vy) relative to the drift `u`
_perpendicular_energy(vx, vy, u) = ((vx - u[1])^2 + (vy - u[2])^2) / 2

# Losses of the factors g_xy(x, y) and F_perp(|v - u|² / 2) of a Landau state
function _landau_losses_2d(
        basis::CoadjointFourierBasis2D{T}, g_xy, F_perp, u::NTuple{2, T},
        ::T) where {T <: Union{Float32, Float64}}
    g = _lattice_losses(T, (I, v) -> g_xy(basis.x[I[1]], basis.y[I[2]]),
        CartesianIndices(size(basis)), (), ())
    F = _lattice_losses(T, (_, v) -> F_perp(_perpendicular_energy(v..., u)), 1:1,
        (basis.vx, basis.vy), _velocity_periods(basis))
    return g, F
end

# With a vector potential, v = p - q A depends on the position, so the two factors are one profile
function _landau_losses_2d(
        basis::CoadjointFourierBasis2D{T}, g_xy, F_perp, u::NTuple{2, T},
        q::T, Ax::Matrix{T}, Ay::Matrix{T}) where {T <: Union{Float32, Float64}}
    f = (I, p) -> _clipped_product(eltype(basis), g_xy(basis.x[I[1]], basis.y[I[2]]),
        F_perp(_perpendicular_energy(p[1] - q * Ax[I], p[2] - q * Ay[I], u)))
    return (_lattice_losses(T, f, CartesianIndices(size(basis)), (basis.vx, basis.vy),
        _velocity_periods(basis)),)
end

# Orbitals and weights of the Landau states, with the charge and the field in `T`, and the field
# `losses` of the state. `F_perp` acts on the eigenvalues of the kinetic Hamiltonian with the
# vector potential `A = (Ax, Ay)`, or with none.
function _landau_orbitals_2d(basis::CoadjointFourierBasis2D{T}, g_xy, F_perp,
        q::Real, B0::Real, drift::Tuple{Real, Real}, rmax::Integer, rtol::Real,
        rescale_mass::Bool, caller::AbstractString,
        A::Tuple{Vararg{Matrix{T}}} = ()) where {T <: Union{Float32, Float64}}
    N_tot = length(basis)
    !(rmax isa Bool) && 1 <= rmax <= N_tot || throw(ArgumentError(
        "$caller: rmax = $rmax must be an integer in 1:$N_tot"))
    rtol_T = _validate_rtol_2d(T, rtol)
    q_T = _validate_charge_2d(T, q, caller)
    B0_T = _validate_magnetic_field_2d(
        T, basis.Lx, basis.Ly, basis.hbar, q_T, B0, caller)
    ux, uy = _validate_drift_2d(T, drift, caller)
    peierls = isempty(A) ? () : _landau_peierls_2d(basis, q_T, A..., caller)

    Nx, Ny = basis.Nx, basis.Ny
    g_vals = Vector{T}(undef, N_tot)
    g_const = true
    g0 = zero(T)
    for j in 1:Ny
        yj = basis.y[j]
        row_off = (j - 1) * Nx
        for i in 1:Nx
            g_raw = g_xy(basis.x[i], yj)
            g_raw isa Real || throw(ArgumentError(
                "$caller: g_xy must return a real number, got $(typeof(g_raw)) $g_raw"))
            gv = convert(T, g_raw)
            isfinite(gv) || throw(ArgumentError(
                "$caller: g_xy returned non-finite value $g_raw at ($(basis.x[i]), $yj)"))
            gv_pos = gv > zero(T) ? gv : zero(T)
            idx = row_off + i
            g_vals[idx] = gv_pos
            if idx == 1
                g0 = gv_pos
            elseif gv_pos != g0
                g_const = false
            end
        end
    end

    V, f_perp = _build_landau_modes_2d(
        T, basis.x, basis.y, first(basis.x_domain), first(basis.y_domain),
        basis.hx, basis.hy, basis.vx, basis.vy, basis.hbar, q_T, B0_T, ux, uy,
        F_perp, caller, peierls...)
    planck = (T(2) * T(π)) * basis.hbar
    planck2 = planck * planck
    w = map(fα -> iszero(fα) ? zero(T) : planck2 * fα, f_perp)

    lattice = _landau_losses_2d(basis, g_xy, F_perp, (ux, uy), q_T, A...)
    report(kept, total) = _report_losses(T, caller, kept, total, lattice...)
    zero_state() = (_canonical_unit_orbital_2d(basis), zeros(T, 1), q_T, B0_T,
        report(zero(T), zero(T)))

    w_sum = sum(w)
    (iszero(w_sum) || all(iszero, g_vals)) && return zero_state()

    if g_const
        Λ_raw = g0 .* w
        perm = sortperm(Λ_raw; rev = true)
        Λ_all = Λ_raw[perm]
        iszero(Λ_all[1]) && return zero_state()
        thresh = rtol_T * Λ_all[1]
        r_tol = max(1, count(>=(thresh), Λ_all))
        R = min(Int(rmax), r_tol)
        U_sel = reshape(Matrix{Complex{T}}(V[:, perm[1:R]]), Nx, Ny, R)
        Λ_sel = Vector{T}(Λ_all[1:R])
        losses = report(sum(Λ_sel), sum(Λ_all))
        if rescale_mass && R < N_tot
            Λ_sel .*= sum(Λ_all) / sum(Λ_sel)
        end
        return U_sel, Λ_sel, q_T, B0_T, losses
    end

    active = findall(>(zero(T)), w)
    sqrt_g = sqrt.(g_vals)
    B = Matrix{Complex{T}}(undef, N_tot, length(active))
    @inbounds for (col, α) in enumerate(active)
        sw = sqrt(w[α])
        for row in 1:N_tot
            B[row, col] = (sqrt_g[row] * sw) * V[row, α]
        end
    end
    F = svd!(B)
    Λ_all = Vector{T}(F.S .^ 2)
    iszero(Λ_all[1]) && return zero_state()
    thresh = rtol_T * Λ_all[1]
    r_tol = max(1, count(>=(thresh), Λ_all))
    R = min(Int(rmax), r_tol)
    U_sel = reshape(Matrix{Complex{T}}(F.U[:, 1:R]), Nx, Ny, R)
    Λ_sel = Vector{T}(Λ_all[1:R])
    losses = report(sum(Λ_sel), sum(Λ_all))
    if rescale_mass && R < length(Λ_all)
        Λ_sel .*= sum(Λ_all) / sum(Λ_sel)
    end
    return U_sel, Λ_sel, q_T, B0_T, losses
end

Base.eltype(::CoadjointOrbitDistribution2D{T}) where {T} = T
Base.size(d::CoadjointOrbitDistribution2D) = size(d.U)
Base.size(d::CoadjointOrbitDistribution2D, dim::Integer) = size(d.U, dim)

function _check_distribution_2d_shape(
        d::CoadjointOrbitDistribution2D, context::AbstractString)
    length(d.Λ) == size(d.U, 3) || throw(DimensionMismatch(
        "$context: d.Λ has length $(length(d.Λ)), expected $(size(d.U, 3))"))
    return nothing
end

# 2D purity Casimir Tr((G_ov Λ)^2) / (8π^2 ħ^2) and cubic Casimir
# Re(Tr((G_ov Λ)^3)) / (48π^4 ħ^4) for Hermitian G_ov.
function _casimirs_2d(
        G_ov::Matrix{Complex{T}}, Λ::Vector{T}, hbar::T) where {T <:
                                                                Union{Float32, Float64}}
    R = length(Λ)

    # t2 = Tr((G_ov * Diagonal(Λ))^2)
    t2 = zero(T)
    @inbounds for b in 1:R
        lb = Λ[b]
        iszero(lb) && continue
        for a in 1:R
            la = Λ[a]
            iszero(la) && continue
            t2 += (la * lb) * abs2(G_ov[a, b])
        end
    end

    # t3 = Re(Tr((G_ov * Diagonal(Λ))^3))
    A = Matrix{Complex{T}}(undef, R, R)
    @inbounds for b in 1:R
        lb = Λ[b]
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

    h2 = hbar * hbar
    purity = t2 / ((T(8) * T(π)^2) * h2)
    cubic = t3 / ((T(48) * (T(π)^2 * T(π)^2)) * (h2 * h2))
    return purity, cubic
end

@doc raw"""
    coadjoint_invariants(d::CoadjointOrbitDistribution2D{T})

Compute the exact 2D2V operator invariants of `d` in precision `T`, returning a `NamedTuple` with
fields `mass`, `energy_kinetic`, `energy_potential`, `energy`, `momentum_x`, `momentum_y`,
`purity_casimir`, `cubic_casimir`, and `max_orthonormality_error`, each of type `T`.

Solves the zero-mean 2D periodic Poisson equation ``-\Delta \phi = q (n - \bar{n})`` spectrally
using `d.basis.G_hat` on the modes without a Nyquist index, with
`energy_potential = T(0.5) * q * hx * hy * dot(n, ϕ)`, exact
`energy == energy_kinetic + energy_potential`,
`max_orthonormality_error = max_{a,b} |(U_mat' * U_mat - I_R)[a, b]|`,
`purity_casimir = Tr((G_ov Λ)^2) / (8π^2 ħ^2)`, and `cubic_casimir = Tr((G_ov Λ)^3) / (48π^4 ħ^4)`.

Throws `DimensionMismatch` if `d.Λ` has been resized away from the rank of `d.U`. Every
quantity evaluates in plain `T` arithmetic without rescaling intermediates (density sums, 2D
FFTs, `Λ^2`, `Λ^3`, `ħ^2`, `ħ^4`), so a state or basis whose values approach `floatmin(T)` or
`floatmax(T)` can underflow or overflow.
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
    @inbounds for j in 1:Ny, i in 1:Nx

        ϕ_hat[i, j] = (q * basis.G_hat[i, j]) * n_hat[i, j]
    end
    ϕ = real.(ifft(ϕ_hat))

    mass = (basis.hx * basis.hy) * sum(n)
    energy_potential = (T(0.5) * q) * (basis.hx * basis.hy) * dot(n, ϕ)

    energy_kinetic = zero(T)
    momentum_x = zero(T)
    momentum_y = zero(T)
    vx, vy = basis.vx, basis.vy
    if iszero(d.B0)
        Uk = fft(U, (1, 2))
        inv_N = inv(T(Nx) * T(Ny))
        Tx, Ty = basis.Tx, basis.Ty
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
    else
        ax = first(basis.x_domain)
        ay = first(basis.y_domain)
        qB0 = q * d.B0
        Vmax_x = (T(π) * basis.hbar) / basis.hx
        Vmax_y = (T(π) * basis.hbar) / basis.hy
        G_xy = _build_landau_gauge_xy(T, basis.x, basis.y, ax, ay, q, d.B0, basis.hbar)
        Ux_buf = Matrix{Complex{T}}(undef, Nx, Ny)
        Uy_buf = Matrix{Complex{T}}(undef, Nx, Ny)
        plan_fx = plan_fft!(Ux_buf, 1)
        plan_fy = plan_fft!(Uy_buf, 2)
        invNx = inv(T(Nx))
        invNy = inv(T(Ny))
        for a in 1:R
            la = Λ[a]
            iszero(la) && continue
            @inbounds for j in 1:Ny, i in 1:Nx

                u = U[i, j, a]
                Ux_buf[i, j] = G_xy[i, j] * u
                Uy_buf[i, j] = u
            end
            mul!(Ux_buf, plan_fx, Ux_buf)
            mul!(Uy_buf, plan_fy, Uy_buf)
            wx = la * invNx
            wy = la * invNy
            @inbounds for j in 1:Ny
                qB0_dy = qB0 * (basis.y[j] - ay)
                vyj = vy[j]
                for i in 1:Nx
                    v1 = _wrap_brillouin(vx[i] + qB0_dy, Vmax_x)
                    v2 = _wrap_brillouin(vyj - qB0 * (basis.x[i] - ax), Vmax_y)
                    ax2 = wx * abs2(Ux_buf[i, j])
                    ay2 = wy * abs2(Uy_buf[i, j])
                    energy_kinetic += T(0.5) * (ax2 * (v1 * v1) + ay2 * (v2 * v2))
                    momentum_x += ax2 * v1
                    momentum_y += ay2 * v2
                end
            end
        end
    end

    U_mat = reshape(U, Nx * Ny, R)
    G_ov = Matrix{Complex{T}}(adjoint(U_mat) * U_mat)
    purity_casimir, cubic_casimir = _casimirs_2d(G_ov, Λ, basis.hbar)
    max_orthonormality_error = _max_gram_error(G_ov)
    energy = energy_kinetic + energy_potential

    return (; mass, energy_kinetic, energy_potential, energy,
        momentum_x, momentum_y, purity_casimir, cubic_casimir, max_orthonormality_error)
end

struct _Fourier2DWorkspaceData{
    T <: Union{Float32, Float64}, PFU, PBU, PF2, PB2, PFXU, PBXU, PFYU, PBYU
}
    q::T
    B0::T
    G_xy::Matrix{Complex{T}}
    n::Matrix{T}
    ϕ::Matrix{T}
    n_c::Matrix{Complex{T}}
    n_hat::Matrix{Complex{T}}
    ϕ_hat::Matrix{Complex{T}}
    ϕ_c::Matrix{Complex{T}}
    plan_fft_U::PFU
    plan_ifft_U::PBU
    plan_fft_2d::PF2
    plan_ifft_2d::PB2
    plan_fx_U::PFXU
    plan_bx_U::PBXU
    plan_fy_U::PFYU
    plan_by_U::PBYU
end

function _build_workspace_data_2d(
        basis::CoadjointFourierBasis2D{T}, R::Int, q::T,
        B0::T) where {T <: Union{Float32, Float64}}
    Nx, Ny = basis.Nx, basis.Ny
    G_xy = _build_landau_gauge_xy(
        T, basis.x, basis.y, first(basis.x_domain), first(basis.y_domain),
        q, B0, basis.hbar)
    n = Matrix{T}(undef, Nx, Ny)
    ϕ = Matrix{T}(undef, Nx, Ny)
    n_c = zeros(Complex{T}, Nx, Ny)
    n_hat = zeros(Complex{T}, Nx, Ny)
    ϕ_hat = zeros(Complex{T}, Nx, Ny)
    ϕ_c = zeros(Complex{T}, Nx, Ny)
    U_plan = zeros(Complex{T}, Nx, Ny, R)
    plan_fft_U = plan_fft!(U_plan, (1, 2))
    plan_ifft_U = plan_ifft!(U_plan, (1, 2))
    plan_fft_2d = plan_fft(n_c)
    plan_ifft_2d = plan_ifft(ϕ_hat)
    plan_fx_U = plan_fft!(U_plan, 1)
    plan_bx_U = plan_ifft!(U_plan, 1)
    plan_fy_U = plan_fft!(U_plan, 2)
    plan_by_U = plan_ifft!(U_plan, 2)
    return _Fourier2DWorkspaceData(
        q, B0, G_xy, n, ϕ, n_c, n_hat, ϕ_hat, ϕ_c,
        plan_fft_U, plan_ifft_U, plan_fft_2d, plan_ifft_2d,
        plan_fx_U, plan_bx_U, plan_fy_U, plan_by_U)
end

function CoadjointWorkspace(
        basis::CoadjointFourierBasis2D{T}, rank::Integer;
        q::Real = -one(T), B0::Real = zero(T)) where {T <: Union{Float32, Float64}}
    !(rank isa Bool) || throw(ArgumentError(
        "CoadjointWorkspace: rank must be an integer in 1:$(length(basis)), got Bool $rank"))
    r = _validate_workspace_rank(length(basis), rank)
    q_T = _validate_charge_2d(T, q, "CoadjointWorkspace")
    B0_T = _validate_magnetic_field_2d(
        T, basis.Lx, basis.Ly, basis.hbar, q_T, B0, "CoadjointWorkspace")
    data = _build_workspace_data_2d(basis, r, q_T, B0_T)
    return CoadjointWorkspace(basis, r, data)
end

function CoadjointWorkspace(
        d::CoadjointOrbitDistribution2D{T}) where {T <: Union{Float32, Float64}}
    _check_distribution_2d_shape(d, "CoadjointWorkspace")
    return CoadjointWorkspace(d.basis, size(d.U, 3); q = d.q, B0 = d.B0)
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
    ws.data.B0 == d.B0 || throw(ArgumentError(
        "$context: workspace magnetic field B0 $(ws.data.B0) does not match " *
        "distribution magnetic field B0 $(d.B0)"))
    R = size(d.U, 3)
    ws.rank == R || throw(ArgumentError(
        "$context: workspace rank $(ws.rank) does not match distribution rank $R"))
    return nothing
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

function _fourier_2d_magnetic_x_shear!(U::Array{Complex{T}, 3},
        basis::CoadjointFourierBasis2D{T}, data::_Fourier2DWorkspaceData{T},
        τ_x::T) where {T <: Union{Float32, Float64}}
    Nx, Ny, R = size(U)
    hbar = basis.hbar
    qB0 = data.q * data.B0
    ay = first(basis.y_domain)
    Vmax_x = (T(π) * hbar) / basis.hx
    vx = basis.vx
    y = basis.y
    G_xy = data.G_xy

    @inbounds for a in 1:R, j in 1:Ny, i in 1:Nx
        U[i, j, a] *= G_xy[i, j]
    end
    mul!(U, data.plan_fx_U, U)
    @inbounds for j in 1:Ny
        qB0_dy = qB0 * (y[j] - ay)
        for i in 1:Nx
            v = _wrap_brillouin(vx[i] + qB0_dy, Vmax_x)
            iszero(v) && continue
            θ = -(τ_x * ((v * T(0.5)) * v)) / hbar
            p = cis(θ)
            for a in 1:R
                U[i, j, a] *= p
            end
        end
    end
    mul!(U, data.plan_bx_U, U)
    @inbounds for a in 1:R, j in 1:Ny, i in 1:Nx
        U[i, j, a] *= conj(G_xy[i, j])
    end
    return nothing
end

function _fourier_2d_magnetic_y_shear!(U::Array{Complex{T}, 3},
        basis::CoadjointFourierBasis2D{T}, data::_Fourier2DWorkspaceData{T},
        τ_y::T) where {T <: Union{Float32, Float64}}
    Nx, Ny, R = size(U)
    hbar = basis.hbar
    qB0 = data.q * data.B0
    ax = first(basis.x_domain)
    Vmax_y = (T(π) * hbar) / basis.hy
    vy = basis.vy
    x = basis.x

    mul!(U, data.plan_fy_U, U)
    @inbounds for j in 1:Ny
        vyj = vy[j]
        for i in 1:Nx
            v = _wrap_brillouin(vyj - qB0 * (x[i] - ax), Vmax_y)
            iszero(v) && continue
            θ = -(τ_y * ((v * T(0.5)) * v)) / hbar
            p = cis(θ)
            for a in 1:R
                U[i, j, a] *= p
            end
        end
    end
    mul!(U, data.plan_by_U, U)
    return nothing
end

function _fourier_2d_kinetic_step!(U::Array{Complex{T}, 3},
        basis::CoadjointFourierBasis2D{T}, data::_Fourier2DWorkspaceData{T},
        τ_kin::T) where {T <: Union{Float32, Float64}}
    if iszero(data.B0)
        Nx, Ny, R = size(U)
        hbar = basis.hbar
        Tx = basis.Tx
        Ty = basis.Ty

        mul!(U, data.plan_fft_U, U)
        @inbounds for j in 1:Ny, i in 1:Nx

            t = Tx[i] + Ty[j]
            iszero(t) && continue
            θ = -(τ_kin * t) / hbar
            p = cis(θ)
            for a in 1:R
                U[i, j, a] *= p
            end
        end
        mul!(U, data.plan_ifft_U, U)
        return nothing
    end

    # Symmetric 3-shear Landau propagator Φ_x(τ_x) ∘ Φ_y(τ_y) ∘ Φ_x(τ_x), the mp(2) factorisation
    # of the continuum cyclotron rotation, with subcycling so |θ_sub| ≤ π/3 keeps tan(θ_sub/2)
    # bounded and well-conditioned. On the finite grid the wrapped velocities do not commute to a
    # constant, so it approximates exp(-iτ H_mag / ħ) with a local error O(τ³) (K210).
    qB0 = data.q * data.B0
    θ_tot = qB0 * τ_kin
    isfinite(θ_tot) || throw(ErrorException(
        "coadjoint_step!: 2D Fourier magnetic cyclotron angle overflowed in $T"))
    nsub_f = ceil(abs(θ_tot) / (T(π) / T(3)))
    (isfinite(nsub_f) && nsub_f < T(typemax(Int))) || throw(ErrorException(
        "coadjoint_step!: 2D Fourier magnetic cyclotron angle overflowed in $T"))
    nsub = max(1, Int(nsub_f))
    θ_sub = θ_tot / T(nsub)
    τ_x = tan(T(0.5) * θ_sub) / qB0
    τ_y = sin(θ_sub) / qB0
    (isfinite(τ_x) && isfinite(τ_y)) || throw(ErrorException(
        "coadjoint_step!: 2D Fourier magnetic cyclotron angle overflowed in $T"))
    _fourier_2d_magnetic_x_shear!(U, basis, data, τ_x)
    _fourier_2d_magnetic_y_shear!(U, basis, data, τ_y)
    if nsub > 1
        two_τ_x = T(2) * τ_x
        for _ in 2:nsub
            _fourier_2d_magnetic_x_shear!(U, basis, data, two_τ_x)
            _fourier_2d_magnetic_y_shear!(U, basis, data, τ_y)
        end
    end
    _fourier_2d_magnetic_x_shear!(U, basis, data, τ_x)
    return nothing
end

function _fourier_2d_potential_kick!(U::Array{Complex{T}, 3}, Λ::Vector{T},
        basis::CoadjointFourierBasis2D{T}, data::_Fourier2DWorkspaceData{T},
        τ_kick::T) where {T <: Union{Float32, Float64}}
    Nx, Ny, R = size(U)
    hbar = basis.hbar
    q = data.q
    ϕ = _fourier_2d_density_potential!(data, basis, U, Λ)

    @inbounds for j in 1:Ny, i in 1:Nx

        ϕij = ϕ[i, j]
        iszero(ϕij) && continue
        θ = -(τ_kick * (q * ϕij)) / hbar
        p = cis(θ)
        for a in 1:R
            U[i, j, a] *= p
        end
    end
    return nothing
end

# Symmetric Strang substep T(τ_sub / 2) ∘ V(τ_sub) ∘ T(τ_sub / 2).
function _fourier_2d_strang_substep!(U::Array{Complex{T}, 3}, Λ::Vector{T},
        basis::CoadjointFourierBasis2D{T}, data::_Fourier2DWorkspaceData{T},
        τ_sub::T) where {T <: Union{Float32, Float64}}
    half_τ = T(0.5) * τ_sub
    _fourier_2d_kinetic_step!(U, basis, data, half_τ)
    _fourier_2d_potential_kick!(U, Λ, basis, data, τ_sub)
    _fourier_2d_kinetic_step!(U, basis, data, half_τ)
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
    if method.order == 2
        _fourier_2d_strang_substep!(U, Λ, basis, data, τ_T)
    elseif iszero(data.B0)
        w1, w0 = _yoshida_weights(T)
        τ1 = w1 * τ_T
        τ0 = w0 * τ_T
        half_τ1 = T(0.5) * τ1
        τ_mid = T(0.5) * ((w1 + w0) * τ_T)
        _fourier_2d_kinetic_step!(U, basis, data, half_τ1)
        _fourier_2d_potential_kick!(U, Λ, basis, data, τ1)
        _fourier_2d_kinetic_step!(U, basis, data, τ_mid)
        _fourier_2d_potential_kick!(U, Λ, basis, data, τ0)
        _fourier_2d_kinetic_step!(U, basis, data, τ_mid)
        _fourier_2d_potential_kick!(U, Λ, basis, data, τ1)
        _fourier_2d_kinetic_step!(U, basis, data, half_τ1)
    else
        w1, w0 = _yoshida_weights(T)
        _fourier_2d_strang_substep!(U, Λ, basis, data, w1 * τ_T)
        _fourier_2d_strang_substep!(U, Λ, basis, data, w0 * τ_T)
        _fourier_2d_strang_substep!(U, Λ, basis, data, w1 * τ_T)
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
