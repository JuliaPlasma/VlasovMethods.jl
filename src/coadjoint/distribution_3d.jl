function _validate_axis_size_3d(N::Integer, axis_name::AbstractString)
    !(N isa Bool) && N >= 2 && iseven(N) && N <= typemax(Int) ||
        throw(ArgumentError(
            "CoadjointFourierBasis3D: $axis_name requires an even integer in 2:$(typemax(Int)), got $N"))
    return Int(N)
end

function _check_coadjoint_axis_3d(::Type{T}, domain::Tuple{Real, Real}, N_int::Int,
        hbar_T::T, axis_name::AbstractString) where {T <: Union{Float32, Float64}}
    !(domain[1] isa Bool) && !(domain[2] isa Bool) ||
        throw(ArgumentError(
            "CoadjointFourierBasis3D: $axis_name domain endpoints must be real numbers, not Bool"))
    a = convert(T, domain[1])
    b = convert(T, domain[2])
    L = b - a
    isfinite(a) && isfinite(b) && isfinite(L) && L > zero(T) ||
        throw(ArgumentError(
            "CoadjointFourierBasis3D: $axis_name domain must be finite with b > a in $T, got ($a, $b)"))
    h = L / T(N_int)
    hv = (T(2) * T(π)) * (hbar_T / L)
    isfinite(h) && h > zero(T) && isfinite(hv) && hv >= floatmin(T) ||
        throw(ArgumentError(
            "CoadjointFourierBasis3D: $axis_name grid spacings (h = $h, hv = $hv) require " *
            "finite h > 0 and hv ≥ floatmin($T)"))
    N_int - 1 <= maxintfloat(T) ||
        throw(ArgumentError(
            "CoadjointFourierBasis3D: $axis_name grid nodes collapse in $T for domain ($a, $b) " *
            "and N = $N_int; use a higher precision or shift the domain"))
    x_first = a + h
    ideal_last = T(N_int - 1) * h
    x_last = a + ideal_last
    x_prev_last = a + T(N_int - 2) * h
    (x_first > a && b - h < b && x_last > x_prev_last && x_last < b) ||
        throw(ArgumentError(
            "CoadjointFourierBasis3D: $axis_name grid nodes collapse in $T for domain ($a, $b) " *
            "and N = $N_int; use a higher precision or shift the domain"))
    tol_h = sqrt(eps(T)) * h
    (abs((x_first - a) - h) <= tol_h &&
     abs((x_last - a) - ideal_last) <= tol_h &&
     abs((x_last - x_prev_last) - h) <= tol_h &&
     abs((b - x_last) - h) <= tol_h) ||
        throw(ArgumentError(
            "CoadjointFourierBasis3D: $axis_name grid is materially nonuniform in $T " *
            "for domain ($a, $b) and N = $N_int; use a higher precision or shift the domain"))
    all(j -> a + T(j) * h > a + T(j - 1) * h, 1:(N_int - 1)) ||
        throw(ArgumentError(
            "CoadjointFourierBasis3D: $axis_name grid nodes collapse in $T for domain ($a, $b) " *
            "and N = $N_int; use a higher precision or shift the domain"))
    x_prev = a
    for j in 1:(N_int - 1)
        ideal = T(j) * h
        x_cur = a + ideal
        (abs((x_cur - a) - ideal) <= tol_h && abs((x_cur - x_prev) - h) <= tol_h) ||
            throw(ArgumentError(
                "CoadjointFourierBasis3D: $axis_name grid is materially nonuniform in $T " *
                "for domain ($a, $b) and N = $N_int; use a higher precision or shift the domain"))
        x_prev = x_cur
    end
    return a, b, L, h, hv
end

function _validate_basis_3d_hbar(::Type{T}, hbar::Real) where {T <: Union{Float32, Float64}}
    !(hbar isa Bool) || throw(ArgumentError(
        "CoadjointFourierBasis3D: hbar must be a real number, got Bool $hbar"))
    hbar_T = convert(T, hbar)
    isfinite(hbar_T) && hbar_T > zero(T) || throw(ArgumentError(
        "CoadjointFourierBasis3D: hbar must be finite and positive in $T, got $hbar (converted to $hbar_T)"))
    hbar_T >= floatmin(T) || throw(ArgumentError(
        "CoadjointFourierBasis3D: hbar must be ≥ floatmin($T) = $(floatmin(T)), got subnormal $hbar_T"))
    return hbar_T
end

function _build_fourier_operators_3d(::Type{T}, ax::T, ay::T, az::T,
        Lx::T, Ly::T, Lz::T, Nx_int::Int, Ny_int::Int, Nz_int::Int,
        hx::T, hy::T, hz::T, hbar_T::T) where {T <: Union{Float32, Float64}}
    x = T[ax + T(i - 1) * hx for i in 1:Nx_int]
    y = T[ay + T(j - 1) * hy for j in 1:Ny_int]
    z = T[az + T(l - 1) * hz for l in 1:Nz_int]
    kx, kx_d1 = _fourier_wavenumbers(T, Nx_int, Lx)
    ky, ky_d1 = _fourier_wavenumbers(T, Ny_int, Ly)
    kz, kz_d1 = _fourier_wavenumbers(T, Nz_int, Lz)
    vx = hbar_T .* kx
    vy = hbar_T .* ky
    vz = hbar_T .* kz
    Tx = (vx ./ T(2)) .* vx
    Ty = (vy ./ T(2)) .* vy
    Tz = (vz ./ T(2)) .* vz

    k2 = Array{T, 3}(undef, Nx_int, Ny_int, Nz_int)
    G_hat = Array{T, 3}(undef, Nx_int, Ny_int, Nz_int)
    k2_d1 = Array{T, 3}(undef, Nx_int, Ny_int, Nz_int)
    # The Nyquist-zeroed first derivative drops the field component along a Nyquist axis but
    # keeps the others, so the field of a Nyquist mode would carry only part of its potential
    # energy. The Poisson solve therefore gives every mode with a Nyquist index no potential
    nyq_x, nyq_y, nyq_z = Nx_int ÷ 2 + 1, Ny_int ÷ 2 + 1, Nz_int ÷ 2 + 1
    @inbounds for l in 1:Nz_int
        kzl = kz[l]
        kzl2 = kzl * kzl
        kzdl = kz_d1[l]
        kzdl2 = kzdl * kzdl
        for j in 1:Ny_int
            kyj = ky[j]
            kyj2 = kyj * kyj
            kydj = ky_d1[j]
            kydj2 = kydj * kydj
            for i in 1:Nx_int
                kxi = kx[i]
                k2_ijl = (kxi * kxi + kyj2) + kzl2
                k2[i, j, l] = k2_ijl
                G_hat[i, j, l] = ((i == 1 && j == 1 && l == 1) ||
                                  i == nyq_x || j == nyq_y || l == nyq_z) ? zero(T) :
                                 inv(k2_ijl)

                kxdi = kx_d1[i]
                k2_d1[i, j, l] = (kxdi * kxdi + kydj2) + kzdl2
            end
        end
    end

    all(isfinite, kx) && all(isfinite, ky) && all(isfinite, kz) &&
    all(isfinite, vx) && all(isfinite, vy) && all(isfinite, vz) &&
    all(isfinite, Tx) && all(isfinite, Ty) && all(isfinite, Tz) &&
    all(isfinite, k2) && all(isfinite, G_hat) && all(isfinite, k2_d1) ||
        throw(ArgumentError(
            "CoadjointFourierBasis3D: spectral operators overflowed in $T for " *
            "Lx = $Lx, Ly = $Ly, Lz = $Lz, hbar = $hbar_T"))

    return x, y, z, kx, ky, kz, kx_d1, ky_d1, kz_d1, vx, vy, vz, Tx, Ty, Tz, k2, G_hat,
    k2_d1
end

@doc raw"""
    CoadjointFourierBasis3D{T <: Union{Float32, Float64}}(x_domain, y_domain, z_domain, Nx, Ny, Nz; hbar)
    CoadjointFourierBasis3D(x_domain::Tuple{Real, Real}, y_domain::Tuple{Real, Real}, z_domain::Tuple{Real, Real}, Nx::Integer, Ny::Integer, Nz::Integer; hbar::Real)
    CoadjointFourierBasis3D(Lx::Real, Ly::Real, Lz::Real, Nx::Integer, Ny::Integer, Nz::Integer; hbar::Real)

Uniform 3D periodic Fourier spectral basis on ``[a_x, b_x) \times [a_y, b_y) \times [a_z, b_z)``
with periods ``L_x = b_x - a_x``, ``L_y = b_y - a_y``, ``L_z = b_z - a_z``, cell volume
``dV = h_x h_y h_z``, even mode counts `Nx, Ny, Nz ≥ 2`, and semiclassical parameter `hbar > 0`
in floating-point precision `T ∈ {Float32, Float64}`.

Stores spatial nodes `x`, `y`, `z`, FFTW-ordered wavenumbers `kx`, `ky`, `kz`, first-derivative
wavenumbers `kx_d1`, `ky_d1`, `kz_d1` (matching `kx`, `ky`, `kz` with the Nyquist index
`N ÷ 2 + 1` zeroed), velocity lattices `vx = hbar .* kx`, `vy = hbar .* ky`, `vz = hbar .* kz`,
kinetic eigenvalues `Tx = vx.^2 / 2`, `Ty = vy.^2 / 2`, `Tz = vz.^2 / 2`, 3D Laplacian
multipliers `k2[i, j, l] = kx[i]^2 + ky[j]^2 + kz[l]^2`, zero-mean 3D periodic Poisson Green
multipliers `G_hat` (`0` at `(1, 1, 1)` and at every mode with a Nyquist index `N ÷ 2 + 1` along
any axis, and `inv(k2[i, j, l])` elsewhere: the Nyquist-zeroed first derivative would turn such
a mode into a field with only part of its potential energy), and first-derivative
squared wavenumbers `k2_d1[i, j, l] = kx_d1[i]^2 + ky_d1[j]^2 + kz_d1[l]^2`.

When `T` is not given explicitly, it is promoted from the domain endpoints (or `Lx`, `Ly`, `Lz`),
with integer inputs promoted to `Float64`. Throws `ArgumentError` for unsupported `T`, odd,
`< 2`, `> typemax(Int)`, or `Bool` `Nx`/`Ny`/`Nz`, grid sizes whose product overflows `Int`,
non-finite, non-increasing, `Bool`, node-collapsing, or materially nonuniform domains in `T`,
non-finite, non-positive, subnormal, or `Bool` `hbar`, cell volume `dV` outside normal finite
`T`, or extreme scales that overflow the spectral operators in `T`.
"""
struct CoadjointFourierBasis3D{T <: Union{Float32, Float64}} <: AbstractCoadjointBasis3D{T}
    x_domain::Tuple{T, T}
    y_domain::Tuple{T, T}
    z_domain::Tuple{T, T}
    Lx::T
    Ly::T
    Lz::T
    Nx::Int
    Ny::Int
    Nz::Int
    hx::T
    hy::T
    hz::T
    dV::T
    hbar::T
    hvx::T
    hvy::T
    hvz::T
    x::Vector{T}
    y::Vector{T}
    z::Vector{T}
    kx::Vector{T}
    ky::Vector{T}
    kz::Vector{T}
    kx_d1::Vector{T}
    ky_d1::Vector{T}
    kz_d1::Vector{T}
    vx::Vector{T}
    vy::Vector{T}
    vz::Vector{T}
    Tx::Vector{T}
    Ty::Vector{T}
    Tz::Vector{T}
    k2::Array{T, 3}
    G_hat::Array{T, 3}
    k2_d1::Array{T, 3}

    function CoadjointFourierBasis3D{T}(
            x_domain::Tuple{Real, Real}, y_domain::Tuple{Real, Real},
            z_domain::Tuple{Real, Real}, Nx::Integer, Ny::Integer, Nz::Integer;
            hbar::Real) where {T <: Union{Float32, Float64}}
        hbar_T = _validate_basis_3d_hbar(T, hbar)
        Nx_int = _validate_axis_size_3d(Nx, "x")
        Ny_int = _validate_axis_size_3d(Ny, "y")
        Nz_int = _validate_axis_size_3d(Nz, "z")
        nxy, ov1 = Base.Checked.mul_with_overflow(Nx_int, Ny_int)
        _, ov2 = Base.Checked.mul_with_overflow(nxy, Nz_int)
        !(ov1 || ov2) || throw(ArgumentError(
            "CoadjointFourierBasis3D: grid size ($Nx_int, $Ny_int, $Nz_int) overflows Int"))
        ax, bx, Lx, hx, hvx = _check_coadjoint_axis_3d(
            T, x_domain, Nx_int, hbar_T, "x")
        ay, by, Ly, hy, hvy = _check_coadjoint_axis_3d(
            T, y_domain, Ny_int, hbar_T, "y")
        az, bz, Lz, hz, hvz = _check_coadjoint_axis_3d(
            T, z_domain, Nz_int, hbar_T, "z")
        dV = (hx * hy) * hz
        isfinite(dV) && dV >= floatmin(T) || throw(ArgumentError(
            "CoadjointFourierBasis3D: cell volume dV = $dV requires finite dV ≥ floatmin($T)"))
        x, y, z, kx, ky, kz, kx_d1, ky_d1, kz_d1, vx, vy, vz, Tx, Ty, Tz,
        k2, G_hat, k2_d1 = _build_fourier_operators_3d(
            T, ax, ay, az, Lx, Ly, Lz, Nx_int, Ny_int, Nz_int, hx, hy, hz, hbar_T)
        return new{T}(
            (ax, bx), (ay, by), (az, bz), Lx, Ly, Lz, Nx_int, Ny_int, Nz_int,
            hx, hy, hz, dV, hbar_T, hvx, hvy, hvz,
            x, y, z, kx, ky, kz, kx_d1, ky_d1, kz_d1, vx, vy, vz, Tx, Ty, Tz,
            k2, G_hat, k2_d1)
    end
end

function CoadjointFourierBasis3D(
        x_domain::Tuple{Real, Real}, y_domain::Tuple{Real, Real},
        z_domain::Tuple{Real, Real}, Nx::Integer, Ny::Integer, Nz::Integer; hbar::Real)
    !(x_domain[1] isa Bool) && !(x_domain[2] isa Bool) || throw(ArgumentError(
        "CoadjointFourierBasis3D: x domain endpoints must be real numbers, not Bool"))
    !(y_domain[1] isa Bool) && !(y_domain[2] isa Bool) || throw(ArgumentError(
        "CoadjointFourierBasis3D: y domain endpoints must be real numbers, not Bool"))
    !(z_domain[1] isa Bool) && !(z_domain[2] isa Bool) || throw(ArgumentError(
        "CoadjointFourierBasis3D: z domain endpoints must be real numbers, not Bool"))
    T = promote_type(typeof(float(x_domain[1])), typeof(float(x_domain[2])),
        typeof(float(y_domain[1])), typeof(float(y_domain[2])),
        typeof(float(z_domain[1])), typeof(float(z_domain[2])))
    T <: Union{Float32, Float64} || throw(ArgumentError(
        "CoadjointFourierBasis3D: requires T = Float32 or Float64, got T = $T"))
    return CoadjointFourierBasis3D{T}(x_domain, y_domain, z_domain, Nx, Ny, Nz; hbar)
end

function CoadjointFourierBasis3D(
        Lx::Real, Ly::Real, Lz::Real, Nx::Integer, Ny::Integer, Nz::Integer; hbar::Real)
    !(Lx isa Bool) && !(Ly isa Bool) && !(Lz isa Bool) || throw(ArgumentError(
        "CoadjointFourierBasis3D: domain lengths Lx, Ly, and Lz must be real numbers, not Bool"))
    T = promote_type(typeof(float(Lx)), typeof(float(Ly)), typeof(float(Lz)))
    T <: Union{Float32, Float64} || throw(ArgumentError(
        "CoadjointFourierBasis3D: requires T = Float32 or Float64, got T = $T"))
    return CoadjointFourierBasis3D{T}(
        (zero(T), convert(T, Lx)), (zero(T), convert(T, Ly)),
        (zero(T), convert(T, Lz)), Nx, Ny, Nz; hbar)
end

Base.eltype(::CoadjointFourierBasis3D{T}) where {T} = T
Base.eltype(::Type{CoadjointFourierBasis3D{T}}) where {T} = T
Base.size(b::CoadjointFourierBasis3D) = (b.Nx, b.Ny, b.Nz)
Base.size(b::CoadjointFourierBasis3D, dim::Integer) = size(b.k2, dim)
Base.length(b::CoadjointFourierBasis3D) = b.Nx * b.Ny * b.Nz

function _validate_orbit_factors_3d(basis::CoadjointFourierBasis3D{T},
        U::AbstractArray{<:Number, 4}, Λ::AbstractVector{<:Real},
        q::Real) where {T <: Union{Float32, Float64}}
    Base.require_one_based_indexing(U, Λ)
    Nx, Ny, Nz = basis.Nx, basis.Ny, basis.Nz
    (size(U, 1) == Nx && size(U, 2) == Ny && size(U, 3) == Nz) ||
        throw(DimensionMismatch(
            "CoadjointOrbitDistribution3D: U has spatial size " *
            "($(size(U, 1)), $(size(U, 2)), $(size(U, 3))), expected ($Nx, $Ny, $Nz)"))
    R = size(U, 4)
    length(Λ) == R || throw(DimensionMismatch(
        "CoadjointOrbitDistribution3D: Λ has length $(length(Λ)), expected $R"))
    N_tot = length(basis)
    1 <= R <= N_tot || throw(ArgumentError(
        "CoadjointOrbitDistribution3D: rank R = $R must lie in 1:$N_tot"))
    q_T = _validate_charge_2d(T, q, "CoadjointOrbitDistribution3D")
    !(eltype(U) === Bool || eltype(U) === Complex{Bool}) ||
        throw(ArgumentError(
            "CoadjointOrbitDistribution3D: U entries must be numeric, not Bool"))
    eltype(Λ) !== Bool ||
        throw(ArgumentError(
            "CoadjointOrbitDistribution3D: Λ entries must be real numbers, not Bool"))
    U_T = Array{Complex{T}, 4}(U)
    Λ_T = Vector{T}(Λ)
    all(isfinite, U_T) || throw(ArgumentError(
        "CoadjointOrbitDistribution3D: U contains non-finite entries in Complex{$T}"))
    all(isfinite, Λ_T) || throw(ArgumentError(
        "CoadjointOrbitDistribution3D: Λ contains non-finite entries in $T"))
    all(>=(zero(T)), Λ_T) || throw(ArgumentError(
        "CoadjointOrbitDistribution3D: Λ entries must be non-negative in $T"))
    return q_T, U_T, Λ_T
end

@doc raw"""
    CoadjointOrbitDistribution3D{T <: Union{Float32, Float64}}

Exact full-3D positive phase-space density operator on a rank-``R`` coadjoint orbit of
``\mathrm{U}(N_x N_y N_z)`` over a [`CoadjointFourierBasis3D`](@ref) in floating-point precision
`T ∈ {Float32, Float64}`:

```math
\rho = U_{\mathrm{mat}} \Lambda U_{\mathrm{mat}}^\dagger , \qquad
\Lambda = \operatorname{diag}(\Lambda_1, \dots, \Lambda_R) \ge 0 ,
```

where `U` has shape `(Nx, Ny, Nz, R)` (`U_mat = reshape(U, Nx * Ny * Nz, R)` satisfies
``U_{\mathrm{mat}}^\dagger U_{\mathrm{mat}} = I_R``) and `q` is the nonzero particle charge
(default `-one(T)`).

The type does not subtype `DistributionFunction`, because it provides no pointwise evaluation of
the distribution function.

Fields:

  - `basis::CoadjointFourierBasis3D{T}` (`const`): 3D periodic Fourier spectral basis;
  - `q::T` (`const`): particle charge (finite and nonzero);
  - `B0::T` (`const`): uniform external magnetic field ``\mathbf{B}_0 = B_0 \hat{\mathbf{z}}``
    (finite; default `zero(T)`); nonzero `B0` requires periodic Dirac flux quantisation
    ``q B_0 L_x L_y / (2\pi \hbar) \in \mathbb{Z} \setminus \{0\}`` (see
    [`coadjoint_magnetic_hbar`](@ref));
  - `U::Array{Complex{T}, 4}` (`const`): `Nx × Ny × Nz × R` orbital tensor;
  - `Λ::Vector{T}` (`const`): length-`R` vector of non-negative orbital weights;
  - `losses` (`const`): the shares `(; rank, clipped, outside)` of the profile, each of type `T`,
    that the constructor dropped, as [`CoadjointOrbitDistribution`](@ref) defines them.

`U` and `Λ` cannot be rebound and are updated in place.

    CoadjointOrbitDistribution3D(basis, U, Λ; q = -one(T), B0 = zero(T),
        losses = (; rank = 0, clipped = 0, outside = 0))

Direct constructor copying `U` into a fresh `Array{Complex{T}, 4}` and `Λ` into a fresh
`Vector{T}`. Throws `DimensionMismatch` on shape mismatches and `ArgumentError` on non-1-based
arrays, `R ∉ 1:length(basis)`, zero, `Bool`, or non-finite `q`, `Bool` array, negative, or
non-finite `Λ`, `Bool` or `Complex{Bool}` array or non-finite `U`, or a `B0` that is `Bool`,
non-finite, nonzero but zero in `T`, or
not verifiably flux-quantised in `T`. It does not check or normalise the orthonormality of `U`:
callers must supply orthonormal columns (``U_{\mathrm{mat}}^\dagger U_{\mathrm{mat}} = I_R``)
when `Λ` is to hold the spectrum of ``\rho``.

    CoadjointOrbitDistribution3D(basis, fx, fy, fz; q = -one(T), rmax = length(basis), rtol = T(1e-10), rescale_mass = true)

Separable positive-factorisation constructor for
``f_0(x, y, z, v_x, v_y, v_z) = f_x(x, v_x) f_y(y, v_y) f_z(z, v_z)`` that builds 1D positive
square-root factorisations along each axis in ``O(N_x^3 + N_y^3 + N_z^3)`` time and selects the
top `R ≤ rmax` Kronecker product orbitals ``U_{i, j, l, r} = U_{x, i, a} U_{y, j, b} U_{z, l, c}``
by weight ``\lambda_{x,a} \lambda_{y,b} \lambda_{z,c} \ge \mathrm{rtol} \cdot \Lambda_1``
(at least one mode). Equal weights are ordered by `(a, b, c)` in lexicographic order, so a cut
at `rmax` through a group of equal weights keeps its lexicographically first members, and the
selected state need not be symmetric under an exchange of axes. Negative values of `fx`, `fy`,
`fz` are clipped to zero independently per
axis; non-real or non-finite values on the lattice throw `ArgumentError`. An identically zero (or non-positive)
factor or underflowing weight product yields rank `1` with `Λ = [zero(T)]` and a canonical unit
orbital. Rescales `Λ` to preserve the total projected mass when `rescale_mass && R < length(basis)`.
In `losses`, `clipped` and `outside` join the losses ``l`` of the three axes to
``1 - \prod (1 - l)``; a loss above its bound gives a warning.

[`coadjoint_invariants`](@ref)`(d)` returns the exact typed `NamedTuple`
`(; mass, energy_kinetic, energy_potential, energy, momentum_x, momentum_y, momentum_z,
purity_casimir, cubic_casimir, max_orthonormality_error)` with every field of type `T`:

  - exact 3D periodic Poisson solve ``-\Delta \phi = q (n - \bar{n})`` on the modes without a
    Nyquist index, `energy_potential = T(0.5) * q * dV * sum((n - n_bar) * ϕ)`, exact
    `energy == energy_kinetic + energy_potential`;
  - `purity_casimir = Tr((G_ov Λ)^2) / (16π^3 ħ^3)` and
    `cubic_casimir = Tr((G_ov Λ)^3) / (192π^6 ħ^6)`;
  - elementwise `max_orthonormality_error = max_{a,b} |(U_mat' * U_mat - I_R)[a, b]|`.

The constructors and the invariants evaluate in plain `T` arithmetic without rescaling
intermediate quantities (FFTs, SVDs, orbital squares `abs2(U)`, `Λ^2`, `Λ^3`, `ħ^3`, `ħ^6`), so
values near `floatmin(T)` or `floatmax(T)` can underflow or overflow.
"""
mutable struct CoadjointOrbitDistribution3D{T <: Union{Float32, Float64}}
    const basis::CoadjointFourierBasis3D{T}
    const q::T
    const B0::T
    const U::Array{Complex{T}, 4}
    const Λ::Vector{T}
    const losses::_CoadjointLosses{T}

    function CoadjointOrbitDistribution3D(basis::CoadjointFourierBasis3D{T},
            U::AbstractArray{<:Number, 4}, Λ::AbstractVector{<:Real};
            q::Real = -one(T), B0::Real = zero(T),
            losses::NamedTuple = _no_losses(T)) where {T <: Union{Float32, Float64}}
        q_T, U_T, Λ_T = _validate_orbit_factors_3d(basis, U, Λ, q)
        B0_T = _validate_magnetic_field_2d(
            T, basis.Lx, basis.Ly, basis.hbar, q_T, B0, "CoadjointOrbitDistribution3D")
        losses_T = _validate_losses(T, losses, "CoadjointOrbitDistribution3D")
        return new{T}(basis, q_T, B0_T, U_T, Λ_T, losses_T)
    end
end

# Periods of the velocity lattice of each axis
function _velocity_periods(basis::CoadjointFourierBasis3D{T}) where {T}
    return T(basis.Nx) * basis.hvx, T(basis.Ny) * basis.hvy, T(basis.Nz) * basis.hvz
end

# Losses of the factors fx(x, vx), fy(y, vy) and fz(z, vz) on the velocity lattices `velocities`,
# which a uniform vector potential shifts
function _separable_losses_3d(basis::CoadjointFourierBasis3D{T}, factors::Tuple,
        velocities::NTuple{3, Vector{T}}) where {T <: Union{Float32, Float64}}
    return map(factors, (basis.x, basis.y, basis.z), velocities,
        _velocity_periods(basis)) do f1d, grid, v, period
        _lattice_losses(T, (i, v) -> f1d(grid[i], v[1]), eachindex(grid), (v,), (period,))
    end
end

function _canonical_unit_orbital_3d(
        basis::CoadjointFourierBasis3D{T}) where {T <: Union{Float32, Float64}}
    U = zeros(Complex{T}, basis.Nx, basis.Ny, basis.Nz, 1)
    U[1, 1, 1, 1] = one(Complex{T})
    return U
end

function _validate_rtol_3d(
        ::Type{T}, rtol::Real) where {T <: Union{Float32, Float64}}
    !(rtol isa Bool) || throw(ArgumentError(
        "CoadjointOrbitDistribution3D: rtol must be a real number, got Bool $rtol"))
    rtol_T = convert(T, rtol)
    isfinite(rtol_T) && rtol_T >= zero(T) || throw(ArgumentError(
        "CoadjointOrbitDistribution3D: rtol must be finite and ≥ 0 in $T, got $rtol"))
    return rtol_T
end

function _build_positive_factor_1d_3d(::Type{T}, grid::Vector{T},
        v::Vector{T}, h::T, hv::T, f1d,
        axis_name::AbstractString) where {T <: Union{Float32, Float64}}
    N = length(grid)
    sqrt_hhv = sqrt(h) * sqrt(hv)
    A = zeros(Complex{T}, N, N)
    @inbounds for m in 1:N
        vm = v[m]
        for i in 1:N
            f_raw = f1d(grid[i], vm)
            f_raw isa Real || throw(ArgumentError(
                "CoadjointOrbitDistribution3D: f$axis_name must return a real number, got $(typeof(f_raw)) $f_raw"))
            fv = convert(T, f_raw)
            isfinite(fv) || throw(ArgumentError(
                "CoadjointOrbitDistribution3D: f$axis_name returned non-finite value $f_raw " *
                "at ($(grid[i]), $vm)"))
            if fv > zero(T)
                phase = cispi(T(2 * mod((i - 1) * (m - 1), N)) / T(N))
                A[i, m] = (sqrt_hhv * sqrt(fv)) * phase
            end
        end
    end
    return A
end

function CoadjointOrbitDistribution3D(basis::CoadjointFourierBasis3D{T},
        fx, fy, fz; q::Real = -one(T), rmax::Integer = length(basis),
        rtol::Real = T(1e-10), rescale_mass::Bool = true) where {T <:
                                                                 Union{Float32, Float64}}
    N_tot = length(basis)
    !(rmax isa Bool) && 1 <= rmax <= N_tot || throw(ArgumentError(
        "CoadjointOrbitDistribution3D: rmax = $rmax must be an integer in 1:$N_tot"))
    rtol_T = _validate_rtol_3d(T, rtol)
    q_T = _validate_charge_2d(T, q, "CoadjointOrbitDistribution3D")

    Ax = _build_positive_factor_1d_3d(
        T, basis.x, basis.vx, basis.hx, basis.hvx, fx, "x")
    Ay = _build_positive_factor_1d_3d(
        T, basis.y, basis.vy, basis.hy, basis.hvy, fy, "y")
    Az = _build_positive_factor_1d_3d(
        T, basis.z, basis.vz, basis.hz, basis.hvz, fz, "z")

    Fx = svd!(Ax)
    Fy = svd!(Ay)
    Fz = svd!(Az)
    Λx_all = Fx.S .^ 2
    Λy_all = Fy.S .^ 2
    Λz_all = Fz.S .^ 2

    lattice = _separable_losses_3d(basis, (fx, fy, fz), (basis.vx, basis.vy, basis.vz))
    report(kept) = _report_losses(T, "CoadjointOrbitDistribution3D", kept,
        (sum(Λx_all) * sum(Λy_all)) * sum(Λz_all), lattice...)

    if iszero(Λx_all[1]) || iszero(Λy_all[1]) || iszero(Λz_all[1])
        return CoadjointOrbitDistribution3D(basis, _canonical_unit_orbital_3d(basis),
            zeros(T, 1); q = q_T, losses = report(zero(T)))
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
        return CoadjointOrbitDistribution3D(basis, _canonical_unit_orbital_3d(basis),
            zeros(T, 1); q = q_T, losses = report(zero(T)))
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
    losses = report(sum(Λ_sel))
    if rescale_mass && R < N_tot
        Λ_sel .*= ((sum(Λx_all) * sum(Λy_all)) * sum(Λz_all)) / sum(Λ_sel)
    end
    return CoadjointOrbitDistribution3D(basis, U_sel, Λ_sel; q = q_T, losses)
end

# Losses of the factors g_xyz(x, y, z), F_perp(|v_perp - u|² / 2) and F_vz(vz) of a Landau state
function _landau_losses_3d(basis::CoadjointFourierBasis3D{T}, g_xyz, F_perp, F_vz,
        u::NTuple{2, T}) where {T <: Union{Float32, Float64}}
    period_x, period_y, period_z = _velocity_periods(basis)
    g = _lattice_losses(T, (I, v) -> g_xyz(basis.x[I[1]], basis.y[I[2]], basis.z[I[3]]),
        CartesianIndices(size(basis)), (), ())
    F = _lattice_losses(T, (_, v) -> F_perp(_perpendicular_energy(v..., u)), 1:1,
        (basis.vx, basis.vy), (period_x, period_y))
    Fz = _lattice_losses(T, (_, v) -> F_vz(v[1]), 1:1, (basis.vz,), (period_z,))
    return g, F, Fz
end

@doc raw"""
    coadjoint_landau_distribution(basis::CoadjointFourierBasis3D{T}, g_xyz, F_perp, F_vz;
        q = -one(T), B0 = zero(T), drift = (zero(T), zero(T)),
        rmax = length(basis), rtol = T(1e-10), rescale_mass = true)

Construct a positive rank-`R` 3D3V [`CoadjointOrbitDistribution3D`](@ref) for a uniform
external magnetic field ``\mathbf{B}_0 = B_0 \hat{\mathbf{z}}`` as a Kronecker product of the
2D discrete Landau eigenbasis in ``(x, y)`` (with perpendicular energy profile `F_perp(E_perp)`
and optional transverse drift `drift = (ux, uy)`) and 1D periodic Fourier modes in ``z`` (with
parallel velocity profile `F_vz(vz)`), modulated by the 3D spatial profile `g_xyz(x, y, z)`.

When `g_xyz` is spatially uniform, returns the exact Kronecker eigenstates without an SVD;
otherwise modulates the active Landau–Fourier product orbitals by ``\sqrt{\max(g_{xyz}, 0)}``
and extracts the top `R ≤ rmax` modes by thin SVD.

The field `losses` of the state (see [`CoadjointOrbitDistribution`](@ref)) joins the losses ``l`` of
the three profiles to ``1 - \prod (1 - l)``, with `F_perp` at the energy
``|\mathbf{v}_\perp - \mathbf{u}|^2 / 2`` of the lattice velocities; the quantisation of the energy
for ``B_0 \ne 0`` is no loss, and a value of `F_perp` that is not finite at such an energy, which is
then no eigenvalue, gives losses that are `NaN`. A loss above its bound gives a warning.
"""
function coadjoint_landau_distribution(basis::CoadjointFourierBasis3D{T},
        g_xyz, F_perp, F_vz; q::Real = -one(T), B0::Real = zero(T),
        drift::Tuple{Real, Real} = (zero(T), zero(T)),
        rmax::Integer = length(basis), rtol::Real = T(1e-10),
        rescale_mass::Bool = true) where {T <: Union{Float32, Float64}}
    return _landau_distribution_3d(basis, g_xyz, F_perp, F_vz, q, B0, drift, rmax, rtol,
        rescale_mass, "coadjoint_landau_distribution")
end

# The state of `coadjoint_landau_distribution`, whose warning about losses names `caller`
function _landau_distribution_3d(basis::CoadjointFourierBasis3D{T},
        g_xyz, F_perp, F_vz, q::Real, B0::Real, drift::Tuple{Real, Real}, rmax::Integer,
        rtol::Real, rescale_mass::Bool,
        caller::AbstractString) where {T <: Union{Float32, Float64}}
    N_tot = length(basis)
    !(rmax isa Bool) && 1 <= rmax <= N_tot || throw(ArgumentError(
        "coadjoint_landau_distribution: rmax = $rmax must be an integer in 1:$N_tot"))
    rtol_T = _validate_rtol_3d(T, rtol)
    q_T = _validate_charge_2d(T, q, "coadjoint_landau_distribution")
    B0_T = _validate_magnetic_field_2d(
        T, basis.Lx, basis.Ly, basis.hbar, q_T, B0, "coadjoint_landau_distribution")
    ux, uy = _validate_drift_2d(T, drift, "coadjoint_landau_distribution")

    Nx, Ny, Nz = basis.Nx, basis.Ny, basis.Nz
    N_xy = Nx * Ny
    g_vals = Array{T, 3}(undef, Nx, Ny, Nz)
    g_const = true
    g0 = zero(T)
    for l in 1:Nz
        zl = basis.z[l]
        for j in 1:Ny
            yj = basis.y[j]
            for i in 1:Nx
                g_raw = g_xyz(basis.x[i], yj, zl)
                g_raw isa Real || throw(ArgumentError(
                    "coadjoint_landau_distribution: g_xyz must return a real number, got $(typeof(g_raw)) $g_raw"))
                gv = convert(T, g_raw)
                isfinite(gv) || throw(ArgumentError(
                    "coadjoint_landau_distribution: g_xyz returned non-finite value $g_raw at ($(basis.x[i]), $yj, $zl)"))
                gv_pos = gv > zero(T) ? gv : zero(T)
                g_vals[i, j, l] = gv_pos
                if i == 1 && j == 1 && l == 1
                    g0 = gv_pos
                elseif gv_pos != g0
                    g_const = false
                end
            end
        end
    end

    V_xy, f_xy = _build_landau_modes_2d(
        T, basis.x, basis.y, first(basis.x_domain), first(basis.y_domain),
        basis.hx, basis.hy, basis.vx, basis.vy, basis.hbar, q_T, B0_T, ux, uy,
        F_perp, "coadjoint_landau_distribution")

    f_z = Vector{T}(undef, Nz)
    planck = (T(2) * T(π)) * basis.hbar
    z_fac = basis.Lz * basis.hvz
    for m in 1:Nz
        vz_m = basis.vz[m]
        f_raw = F_vz(vz_m)
        f_raw isa Real || throw(ArgumentError(
            "coadjoint_landau_distribution: F_vz must return a real number, got $(typeof(f_raw)) $f_raw"))
        fv = convert(T, f_raw)
        isfinite(fv) || throw(ArgumentError(
            "coadjoint_landau_distribution: F_vz returned non-finite value $f_raw at vz = $vz_m"))
        f_z[m] = fv > zero(T) ? fv : zero(T)
    end

    lattice = _landau_losses_3d(basis, g_xyz, F_perp, F_vz, (ux, uy))
    report(kept, total) = _report_losses(T, caller, kept, total, lattice...)
    zero_state() = CoadjointOrbitDistribution3D(basis, _canonical_unit_orbital_3d(basis),
        zeros(T, 1); q = q_T, B0 = B0_T, losses = report(zero(T), zero(T)))

    if all(iszero, f_xy) || all(iszero, f_z) || all(iszero, g_vals)
        return zero_state()
    end

    pairs = Vector{Tuple{T, Int, Int}}()
    sizehint!(pairs, N_xy * Nz)
    planck2 = planck * planck
    @inbounds for m in 1:Nz
        fz = f_z[m]
        iszero(fz) && continue
        for α in 1:N_xy
            iszero(f_xy[α]) && continue
            w_prod = planck2 * f_xy[α] * z_fac * fz
            iszero(w_prod) && continue
            push!(pairs, (w_prod, α, m))
        end
    end
    isempty(pairs) && return zero_state()
    sort!(pairs; by = p -> (-p[1], p[2], p[3]))

    # Normalised z Fourier mode m at node l, evaluated where it is used so that only the active
    # modes cost anything.
    inv_sqrt_Nz = inv(sqrt(T(Nz)))
    cz(l, m) = cispi(T(2 * mod((l - 1) * (m - 1), Nz)) / T(Nz)) * inv_sqrt_Nz

    if g_const
        thresh_const = rtol_T * pairs[1][1]
        r_tol = max(1, count(p -> p[1] >= thresh_const, pairs))
        R = min(Int(rmax), r_tol)
        U_sel = Array{Complex{T}, 4}(undef, Nx, Ny, Nz, R)
        Λ_sel = Vector{T}(undef, R)
        @inbounds for c in 1:R
            wp, α, m = pairs[c]
            Λ_sel[c] = wp
            for l in 1:Nz
                cz_lm = cz(l, m)
                for j in 1:Ny
                    row_off = (j - 1) * Nx
                    for i in 1:Nx
                        U_sel[i, j, l, c] = V_xy[row_off + i, α] * cz_lm
                    end
                end
            end
        end
        # The mass ratio is taken on the unmodulated weights, where g0 * wp cannot have rounded to zero
        kept, total = sum(Λ_sel), sum(first, pairs)
        if rescale_mass && R < length(pairs)
            Λ_sel .*= total / kept
        end
        Λ_sel .*= g0
        iszero(Λ_sel[1]) && return zero_state()
        return CoadjointOrbitDistribution3D(
            basis, U_sel, Λ_sel; q = q_T, B0 = B0_T, losses = report(kept, total))
    end

    # The modulation by g_xyz changes the spectrum, so rtol applies to the singular values of the
    # modulated matrix of all active product orbitals, not to the product weights.
    n_cand = length(pairs)
    sqrt_g = sqrt.(g_vals)
    A = Matrix{Complex{T}}(undef, N_tot, n_cand)
    @inbounds for c in 1:n_cand
        wp, α, m = pairs[c]
        sw = sqrt(wp)
        for l in 1:Nz
            cz_lm = cz(l, m) * sw
            l_off = (l - 1) * N_xy
            for j in 1:Ny
                row_off = (j - 1) * Nx
                for i in 1:Nx
                    A[l_off + row_off + i, c] = sqrt_g[i, j, l] *
                                                (V_xy[row_off + i, α] * cz_lm)
                end
            end
        end
    end
    F = svd!(A)
    Λ_all = Vector{T}(F.S .^ 2)
    iszero(Λ_all[1]) && return zero_state()
    thresh = rtol_T * Λ_all[1]
    r_tol = max(1, count(>=(thresh), Λ_all))
    R = min(Int(rmax), r_tol)
    U_sel = reshape(Matrix{Complex{T}}(F.U[:, 1:R]), Nx, Ny, Nz, R)
    Λ_sel = Vector{T}(Λ_all[1:R])
    losses = report(sum(Λ_sel), sum(Λ_all))
    if rescale_mass && R < length(Λ_all)
        Λ_sel .*= sum(Λ_all) / sum(Λ_sel)
    end
    return CoadjointOrbitDistribution3D(basis, U_sel, Λ_sel; q = q_T, B0 = B0_T, losses)
end

Base.eltype(::CoadjointOrbitDistribution3D{T}) where {T} = T
Base.eltype(::Type{CoadjointOrbitDistribution3D{T}}) where {T} = T
Base.size(d::CoadjointOrbitDistribution3D) = size(d.U)
Base.size(d::CoadjointOrbitDistribution3D, dim::Integer) = size(d.U, dim)

function _check_distribution_3d_shape(
        d::CoadjointOrbitDistribution3D, context::AbstractString)
    R = size(d.U, 4)
    length(d.Λ) == R || throw(DimensionMismatch(
        "$context: d.Λ has length $(length(d.Λ)), expected $R"))
    return nothing
end

# 3D purity Casimir Tr((G_ov Λ)^2) / (16π^3 ħ^3) and cubic Casimir
# Re(Tr((G_ov Λ)^3)) / (192π^6 ħ^6) for Hermitian G_ov.
function _casimirs_3d(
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

    pi_T = T(π)
    pi3 = (pi_T * pi_T) * pi_T
    h3 = (hbar * hbar) * hbar
    purity = t2 / ((T(16) * pi3) * h3)
    cubic = t3 / ((T(192) * (pi3 * pi3)) * (h3 * h3))
    return purity, cubic
end

@doc raw"""
    coadjoint_invariants(d::CoadjointOrbitDistribution3D{T})

Compute the exact 3D3V operator invariants of `d` in precision `T`, returning a `NamedTuple` with
fields `mass`, `energy_kinetic`, `energy_potential`, `energy`, `momentum_x`, `momentum_y`,
`momentum_z`, `purity_casimir`, `cubic_casimir`, and `max_orthonormality_error`, each of type `T`.

Solves the zero-mean 3D periodic Poisson equation ``-\Delta \phi = q (n - \bar{n})`` spectrally
using `d.basis.G_hat` on the modes without a Nyquist index, with
`energy_potential = T(0.5) * q * dV * sum((n - n_bar) * ϕ)`, exact
`energy == energy_kinetic + energy_potential`,
`max_orthonormality_error = max_{a,b} |(U_mat' * U_mat - I_R)[a, b]|`,
`purity_casimir = Tr((G_ov Λ)^2) / (16π^3 ħ^3)`, and `cubic_casimir = Tr((G_ov Λ)^3) / (192π^6 ħ^6)`.

Throws `DimensionMismatch` if `d.Λ` has been resized away from the rank of `d.U`. Every
quantity evaluates in plain `T` arithmetic without rescaling intermediates (density sums, 3D
FFTs, `Λ^2`, `Λ^3`, `ħ^3`, `ħ^6`), so a state or basis whose values approach `floatmin(T)` or
`floatmax(T)` can underflow or overflow.
"""
function coadjoint_invariants(
        d::CoadjointOrbitDistribution3D{T}) where {T <: Union{Float32, Float64}}
    _check_distribution_3d_shape(d, "coadjoint_invariants")
    basis = d.basis
    U = d.U
    Λ = d.Λ
    q = d.q
    Nx, Ny, Nz, R = size(U)
    inv_dV = inv(basis.dV)

    n = Array{T, 3}(undef, Nx, Ny, Nz)
    n_c = Array{Complex{T}, 3}(undef, Nx, Ny, Nz)
    @inbounds for l in 1:Nz, j in 1:Ny, i in 1:Nx
        s = zero(T)
        for a in 1:R
            s += Λ[a] * abs2(U[i, j, l, a])
        end
        nijl = s * inv_dV
        n[i, j, l] = nijl
        n_c[i, j, l] = Complex{T}(nijl)
    end

    n_hat = fft!(n_c)
    ϕ_hat = Array{Complex{T}, 3}(undef, Nx, Ny, Nz)
    @inbounds for l in 1:Nz, j in 1:Ny, i in 1:Nx
        ϕ_hat[i, j, l] = (q * basis.G_hat[i, j, l]) * n_hat[i, j, l]
    end
    ϕ_c = ifft!(ϕ_hat)

    mass = basis.dV * sum(n)
    n_bar = ((mass / basis.Lx) / basis.Ly) / basis.Lz
    s_ep = zero(T)
    @inbounds for l in 1:Nz, j in 1:Ny, i in 1:Nx
        s_ep += (n[i, j, l] - n_bar) * real(ϕ_c[i, j, l])
    end
    energy_potential = (T(0.5) * q) * basis.dV * s_ep

    energy_kinetic = zero(T)
    momentum_x = zero(T)
    momentum_y = zero(T)
    momentum_z = zero(T)
    vx, vy, vz = basis.vx, basis.vy, basis.vz
    if iszero(d.B0)
        Uk = fft(U, (1, 2, 3))
        inv_N = inv((T(Nx) * T(Ny)) * T(Nz))
        Tx, Ty, Tz = basis.Tx, basis.Ty, basis.Tz
        @inbounds for a in 1:R
            la = Λ[a] * inv_N
            iszero(la) && continue
            for l in 1:Nz
                tzl = Tz[l]
                vzl = vz[l]
                for j in 1:Ny
                    tyj = Ty[j]
                    vyj = vy[j]
                    for i in 1:Nx
                        a2 = abs2(Uk[i, j, l, a])
                        w = la * a2
                        energy_kinetic += (w * Tx[i] + w * tyj) + w * tzl
                        momentum_x += w * vx[i]
                        momentum_y += w * vyj
                        momentum_z += w * vzl
                    end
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
        u_buf = Array{Complex{T}, 3}(undef, Nx, Ny, Nz)
        plan_fx = plan_fft!(u_buf, 1)
        plan_fy = plan_fft!(u_buf, 2)
        plan_fz = plan_fft!(u_buf, 3)
        invNx = inv(T(Nx))
        invNy = inv(T(Ny))
        invNz = inv(T(Nz))
        Tz = basis.Tz
        for a in 1:R
            la = Λ[a]
            iszero(la) && continue
            # x kinetic (Landau-x)
            @inbounds for l in 1:Nz, j in 1:Ny, i in 1:Nx
                u_buf[i, j, l] = G_xy[i, j] * U[i, j, l, a]
            end
            mul!(u_buf, plan_fx, u_buf)
            wx = la * invNx
            @inbounds for l in 1:Nz, j in 1:Ny

                qB0_dy = qB0 * (basis.y[j] - ay)
                for i in 1:Nx
                    v1 = _wrap_brillouin(vx[i] + qB0_dy, Vmax_x)
                    w = wx * abs2(u_buf[i, j, l])
                    energy_kinetic += T(0.5) * w * (v1 * v1)
                    momentum_x += w * v1
                end
            end
            # y kinetic (Landau-y)
            @inbounds for l in 1:Nz, j in 1:Ny, i in 1:Nx
                u_buf[i, j, l] = U[i, j, l, a]
            end
            mul!(u_buf, plan_fy, u_buf)
            wy = la * invNy
            @inbounds for l in 1:Nz, j in 1:Ny

                vyj = vy[j]
                for i in 1:Nx
                    v2 = _wrap_brillouin(vyj - qB0 * (basis.x[i] - ax), Vmax_y)
                    w = wy * abs2(u_buf[i, j, l])
                    energy_kinetic += T(0.5) * w * (v2 * v2)
                    momentum_y += w * v2
                end
            end
            # z kinetic (periodic)
            @inbounds for l in 1:Nz, j in 1:Ny, i in 1:Nx
                u_buf[i, j, l] = U[i, j, l, a]
            end
            mul!(u_buf, plan_fz, u_buf)
            wz = la * invNz
            @inbounds for l in 1:Nz
                tzl = Tz[l]
                vzl = vz[l]
                for j in 1:Ny, i in 1:Nx

                    w = wz * abs2(u_buf[i, j, l])
                    energy_kinetic += w * tzl
                    momentum_z += w * vzl
                end
            end
        end
    end

    U_mat = reshape(U, Nx * Ny * Nz, R)
    G_ov = adjoint(U_mat) * U_mat
    purity_casimir, cubic_casimir = _casimirs_3d(G_ov, Λ, basis.hbar)
    max_orthonormality_error = _max_gram_error(G_ov)
    energy = energy_kinetic + energy_potential

    return (; mass, energy_kinetic, energy_potential, energy,
        momentum_x, momentum_y, momentum_z, purity_casimir, cubic_casimir,
        max_orthonormality_error)
end

struct _Fourier3DWorkspaceData{
    T <: Union{Float32, Float64}, PFU, PBU, PF3, PB3, PFXU, PBXU, PFYU, PBYU, PFZU, PBZU
}
    q::T
    B0::T
    G_xy::Matrix{Complex{T}}
    ϕ::Array{T, 3}
    n_c::Array{Complex{T}, 3}
    n_hat::Array{Complex{T}, 3}
    ϕ_hat::Array{Complex{T}, 3}
    ϕ_c::Array{Complex{T}, 3}
    phx::Vector{Complex{T}}
    phy::Vector{Complex{T}}
    phz::Vector{Complex{T}}
    plan_fft_U::PFU
    plan_ifft_U::PBU
    plan_fft_3d::PF3
    plan_ifft_3d::PB3
    plan_fx_U::PFXU
    plan_bx_U::PBXU
    plan_fy_U::PFYU
    plan_by_U::PBYU
    plan_fz_U::PFZU
    plan_bz_U::PBZU
end

function _build_workspace_data_3d(
        basis::CoadjointFourierBasis3D{T}, R::Int, q::T,
        B0::T) where {T <: Union{Float32, Float64}}
    Nx, Ny, Nz = basis.Nx, basis.Ny, basis.Nz
    G_xy = _build_landau_gauge_xy(
        T, basis.x, basis.y, first(basis.x_domain), first(basis.y_domain),
        q, B0, basis.hbar)
    ϕ = Array{T, 3}(undef, Nx, Ny, Nz)
    n_c = zeros(Complex{T}, Nx, Ny, Nz)
    n_hat = zeros(Complex{T}, Nx, Ny, Nz)
    ϕ_hat = zeros(Complex{T}, Nx, Ny, Nz)
    ϕ_c = zeros(Complex{T}, Nx, Ny, Nz)
    phx = Vector{Complex{T}}(undef, Nx)
    phy = Vector{Complex{T}}(undef, Ny)
    phz = Vector{Complex{T}}(undef, Nz)
    U_plan = zeros(Complex{T}, Nx, Ny, Nz, R)
    plan_fft_U = plan_fft!(U_plan, (1, 2, 3))
    plan_ifft_U = plan_ifft!(U_plan, (1, 2, 3))
    plan_fft_3d = plan_fft(n_c)
    plan_ifft_3d = plan_ifft(ϕ_hat)
    plan_fx_U = plan_fft!(U_plan, 1)
    plan_bx_U = plan_ifft!(U_plan, 1)
    plan_fy_U = plan_fft!(U_plan, 2)
    plan_by_U = plan_ifft!(U_plan, 2)
    plan_fz_U = plan_fft!(U_plan, 3)
    plan_bz_U = plan_ifft!(U_plan, 3)
    return _Fourier3DWorkspaceData(
        q, B0, G_xy, ϕ, n_c, n_hat, ϕ_hat, ϕ_c, phx, phy, phz,
        plan_fft_U, plan_ifft_U, plan_fft_3d, plan_ifft_3d,
        plan_fx_U, plan_bx_U, plan_fy_U, plan_by_U, plan_fz_U, plan_bz_U)
end

function CoadjointWorkspace(
        basis::CoadjointFourierBasis3D{T}, rank::Integer;
        q::Real = -one(T), B0::Real = zero(T)) where {T <: Union{Float32, Float64}}
    !(rank isa Bool) || throw(ArgumentError(
        "CoadjointWorkspace: rank must be an integer in 1:$(length(basis)), got Bool $rank"))
    r = _validate_workspace_rank(length(basis), rank)
    q_T = _validate_charge_2d(T, q, "CoadjointWorkspace")
    B0_T = _validate_magnetic_field_2d(
        T, basis.Lx, basis.Ly, basis.hbar, q_T, B0, "CoadjointWorkspace")
    data = _build_workspace_data_3d(basis, r, q_T, B0_T)
    return CoadjointWorkspace(basis, r, data)
end

function CoadjointWorkspace(
        d::CoadjointOrbitDistribution3D{T}) where {T <: Union{Float32, Float64}}
    _check_distribution_3d_shape(d, "CoadjointWorkspace")
    return CoadjointWorkspace(d.basis, size(d.U, 4); q = d.q, B0 = d.B0)
end

function _check_coadjoint_workspace_3d(d::CoadjointOrbitDistribution3D{TD},
        ws::CoadjointWorkspace{TW},
        context::AbstractString = "coadjoint_step!") where {TD, TW}
    _check_distribution_3d_shape(d, context)
    if !(ws.basis isa CoadjointFourierBasis3D)
        throw(ArgumentError(
            "$context: workspace basis kind ($(nameof(typeof(ws.basis)))) does not match " *
            "distribution basis kind (CoadjointFourierBasis3D)"))
    end
    ws.data isa _Fourier3DWorkspaceData || throw(ArgumentError(
        "$context: workspace data type ($(typeof(ws.data))) is incompatible with " *
        "CoadjointFourierBasis3D"))
    TD === TW || throw(ArgumentError(
        "$context: workspace element type $TW does not match distribution element type $TD"))
    (ws.basis.Nx == d.basis.Nx && ws.basis.Ny == d.basis.Ny && ws.basis.Nz == d.basis.Nz) ||
        throw(ArgumentError(
            "$context: workspace grid size ($(ws.basis.Nx), $(ws.basis.Ny), $(ws.basis.Nz)) " *
            "does not match distribution grid size ($(d.basis.Nx), $(d.basis.Ny), $(d.basis.Nz))"))
    ws.basis.x_domain == d.basis.x_domain || throw(ArgumentError(
        "$context: workspace x_domain $(ws.basis.x_domain) does not match " *
        "distribution x_domain $(d.basis.x_domain)"))
    ws.basis.y_domain == d.basis.y_domain || throw(ArgumentError(
        "$context: workspace y_domain $(ws.basis.y_domain) does not match " *
        "distribution y_domain $(d.basis.y_domain)"))
    ws.basis.z_domain == d.basis.z_domain || throw(ArgumentError(
        "$context: workspace z_domain $(ws.basis.z_domain) does not match " *
        "distribution z_domain $(d.basis.z_domain)"))
    ws.basis.hbar == d.basis.hbar || throw(ArgumentError(
        "$context: workspace hbar $(ws.basis.hbar) does not match " *
        "distribution hbar $(d.basis.hbar)"))
    ws.data.q == d.q || throw(ArgumentError(
        "$context: workspace charge q $(ws.data.q) does not match " *
        "distribution charge q $(d.q)"))
    ws.data.B0 == d.B0 || throw(ArgumentError(
        "$context: workspace magnetic field B0 $(ws.data.B0) does not match " *
        "distribution magnetic field B0 $(d.B0)"))
    R = size(d.U, 4)
    ws.rank == R || throw(ArgumentError(
        "$context: workspace rank $(ws.rank) does not match distribution rank $R"))
    return nothing
end

function _fourier_3d_density_potential!(data::_Fourier3DWorkspaceData{T},
        basis::CoadjointFourierBasis3D{T}, U::Array{Complex{T}, 4},
        Λ::Vector{T}) where {T <: Union{Float32, Float64}}
    Nx, Ny, Nz, R = size(U)
    ϕ = data.ϕ
    n_c = data.n_c
    n_hat = data.n_hat
    ϕ_hat = data.ϕ_hat
    ϕ_c = data.ϕ_c
    q = data.q
    inv_dV = inv(basis.dV)

    @inbounds for l in 1:Nz, j in 1:Ny, i in 1:Nx
        s = zero(T)
        for a in 1:R
            s += Λ[a] * abs2(U[i, j, l, a])
        end
        n_c[i, j, l] = Complex{T}(s * inv_dV)
    end
    mul!(n_hat, data.plan_fft_3d, n_c)
    G_hat = basis.G_hat
    @inbounds for l in 1:Nz, j in 1:Ny, i in 1:Nx
        ϕ_hat[i, j, l] = (q * G_hat[i, j, l]) * n_hat[i, j, l]
    end
    mul!(ϕ_c, data.plan_ifft_3d, ϕ_hat)
    @inbounds for l in 1:Nz, j in 1:Ny, i in 1:Nx
        ϕ[i, j, l] = real(ϕ_c[i, j, l])
    end
    return ϕ
end

@inline function _fill_kinetic_phases_3d!(ph::Vector{Complex{T}}, T_axis::Vector{T},
        hbar::T, τ_kin::T) where {T <: Union{Float32, Float64}}
    @inbounds for i in eachindex(ph, T_axis)
        ti = T_axis[i]
        if iszero(ti)
            ph[i] = one(Complex{T})
        else
            ph[i] = cis(-(τ_kin * ti) / hbar)
        end
    end
    return nothing
end

function _fourier_3d_magnetic_x_shear!(U::Array{Complex{T}, 4},
        basis::CoadjointFourierBasis3D{T}, data::_Fourier3DWorkspaceData{T},
        τ_x::T) where {T <: Union{Float32, Float64}}
    Nx, Ny, Nz, R = size(U)
    hbar = basis.hbar
    qB0 = data.q * data.B0
    ay = first(basis.y_domain)
    Vmax_x = (T(π) * hbar) / basis.hx
    vx = basis.vx
    y = basis.y
    G_xy = data.G_xy

    @inbounds for a in 1:R, l in 1:Nz, j in 1:Ny, i in 1:Nx
        U[i, j, l, a] *= G_xy[i, j]
    end
    mul!(U, data.plan_fx_U, U)
    @inbounds for j in 1:Ny
        qB0_dy = qB0 * (y[j] - ay)
        for i in 1:Nx
            v = _wrap_brillouin(vx[i] + qB0_dy, Vmax_x)
            iszero(v) && continue
            θ = -(τ_x * ((v * T(0.5)) * v)) / hbar
            p = cis(θ)
            for a in 1:R, l in 1:Nz

                U[i, j, l, a] *= p
            end
        end
    end
    mul!(U, data.plan_bx_U, U)
    @inbounds for a in 1:R, l in 1:Nz, j in 1:Ny, i in 1:Nx
        U[i, j, l, a] *= conj(G_xy[i, j])
    end
    return nothing
end

function _fourier_3d_magnetic_y_shear!(U::Array{Complex{T}, 4},
        basis::CoadjointFourierBasis3D{T}, data::_Fourier3DWorkspaceData{T},
        τ_y::T) where {T <: Union{Float32, Float64}}
    Nx, Ny, Nz, R = size(U)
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
            for a in 1:R, l in 1:Nz

                U[i, j, l, a] *= p
            end
        end
    end
    mul!(U, data.plan_by_U, U)
    return nothing
end

function _fourier_3d_kinetic_step!(U::Array{Complex{T}, 4},
        basis::CoadjointFourierBasis3D{T}, data::_Fourier3DWorkspaceData{T},
        τ_kin::T) where {T <: Union{Float32, Float64}}
    Nx, Ny, Nz, R = size(U)
    hbar = basis.hbar
    if iszero(data.B0)
        phx = data.phx
        phy = data.phy
        phz = data.phz

        _fill_kinetic_phases_3d!(phx, basis.Tx, hbar, τ_kin)
        _fill_kinetic_phases_3d!(phy, basis.Ty, hbar, τ_kin)
        _fill_kinetic_phases_3d!(phz, basis.Tz, hbar, τ_kin)

        mul!(U, data.plan_fft_U, U)
        @inbounds for a in 1:R
            for l in 1:Nz
                pzl = phz[l]
                for j in 1:Ny
                    pyz = phy[j] * pzl
                    for i in 1:Nx
                        U[i, j, l, a] *= phx[i] * pyz
                    end
                end
            end
        end
        mul!(U, data.plan_ifft_U, U)
        return nothing
    end

    # H_z commutes with H_{xy}^{mag}: the symmetric 3-shear Landau propagator in (x, y), which
    # approximates exp(-iτ H_xy^mag / ħ) on the finite grid with a local error O(τ³) (K210),
    # composed with the exact 1D Fourier kinetic step in z.
    qB0 = data.q * data.B0
    θ_tot = qB0 * τ_kin
    isfinite(θ_tot) || throw(ErrorException(
        "coadjoint_step!: 3D Fourier magnetic cyclotron angle overflowed in $T"))
    nsub_f = ceil(abs(θ_tot) / (T(π) / T(3)))
    (isfinite(nsub_f) && nsub_f < T(typemax(Int))) || throw(ErrorException(
        "coadjoint_step!: 3D Fourier magnetic cyclotron angle overflowed in $T"))
    nsub = max(1, Int(nsub_f))
    θ_sub = θ_tot / T(nsub)
    τ_x = tan(T(0.5) * θ_sub) / qB0
    τ_y = sin(θ_sub) / qB0
    (isfinite(τ_x) && isfinite(τ_y)) || throw(ErrorException(
        "coadjoint_step!: 3D Fourier magnetic cyclotron angle overflowed in $T"))
    _fourier_3d_magnetic_x_shear!(U, basis, data, τ_x)
    _fourier_3d_magnetic_y_shear!(U, basis, data, τ_y)
    if nsub > 1
        two_τ_x = T(2) * τ_x
        for _ in 2:nsub
            _fourier_3d_magnetic_x_shear!(U, basis, data, two_τ_x)
            _fourier_3d_magnetic_y_shear!(U, basis, data, τ_y)
        end
    end
    _fourier_3d_magnetic_x_shear!(U, basis, data, τ_x)

    phz = data.phz
    _fill_kinetic_phases_3d!(phz, basis.Tz, hbar, τ_kin)
    mul!(U, data.plan_fz_U, U)
    @inbounds for a in 1:R, l in 1:Nz

        pzl = phz[l]
        for j in 1:Ny, i in 1:Nx

            U[i, j, l, a] *= pzl
        end
    end
    mul!(U, data.plan_bz_U, U)
    return nothing
end

function _fourier_3d_potential_kick!(U::Array{Complex{T}, 4}, Λ::Vector{T},
        basis::CoadjointFourierBasis3D{T}, data::_Fourier3DWorkspaceData{T},
        τ_kick::T) where {T <: Union{Float32, Float64}}
    Nx, Ny, Nz, R = size(U)
    hbar = basis.hbar
    q = data.q
    ϕ = _fourier_3d_density_potential!(data, basis, U, Λ)

    @inbounds for l in 1:Nz, j in 1:Ny, i in 1:Nx
        ϕijl = ϕ[i, j, l]
        iszero(ϕijl) && continue
        θ = -(τ_kick * (q * ϕijl)) / hbar
        p = cis(θ)
        for a in 1:R
            U[i, j, l, a] *= p
        end
    end
    return nothing
end

# Symmetric Strang substep T(τ_sub / 2) ∘ V(τ_sub) ∘ T(τ_sub / 2).
function _fourier_3d_strang_substep!(U::Array{Complex{T}, 4}, Λ::Vector{T},
        basis::CoadjointFourierBasis3D{T}, data::_Fourier3DWorkspaceData{T},
        τ_sub::T) where {T <: Union{Float32, Float64}}
    half_τ = T(0.5) * τ_sub
    _fourier_3d_kinetic_step!(U, basis, data, half_τ)
    _fourier_3d_potential_kick!(U, Λ, basis, data, τ_sub)
    _fourier_3d_kinetic_step!(U, basis, data, half_τ)
    return nothing
end

function _coadjoint_step_3d_impl!(d::CoadjointOrbitDistribution3D{T},
        method::CoadjointSplitting,
        workspace::CoadjointWorkspace{T, CoadjointFourierBasis3D{T}},
        τ_T::T) where {T <: Union{Float32, Float64}}
    U = d.U
    Λ = d.Λ
    basis = d.basis
    data = workspace.data
    if method.order == 2
        _fourier_3d_strang_substep!(U, Λ, basis, data, τ_T)
    elseif iszero(data.B0)
        w1, w0 = _yoshida_weights(T)
        τ1 = w1 * τ_T
        τ0 = w0 * τ_T
        half_τ1 = T(0.5) * τ1
        τ_mid = T(0.5) * ((w1 + w0) * τ_T)
        _fourier_3d_kinetic_step!(U, basis, data, half_τ1)
        _fourier_3d_potential_kick!(U, Λ, basis, data, τ1)
        _fourier_3d_kinetic_step!(U, basis, data, τ_mid)
        _fourier_3d_potential_kick!(U, Λ, basis, data, τ0)
        _fourier_3d_kinetic_step!(U, basis, data, τ_mid)
        _fourier_3d_potential_kick!(U, Λ, basis, data, τ1)
        _fourier_3d_kinetic_step!(U, basis, data, half_τ1)
    else
        w1, w0 = _yoshida_weights(T)
        _fourier_3d_strang_substep!(U, Λ, basis, data, w1 * τ_T)
        _fourier_3d_strang_substep!(U, Λ, basis, data, w0 * τ_T)
        _fourier_3d_strang_substep!(U, Λ, basis, data, w1 * τ_T)
    end
    return d
end

function coadjoint_step!(d::CoadjointOrbitDistribution3D{T}, method::CoadjointSplitting,
        workspace::CoadjointWorkspace, τ::Real) where {T <: Union{Float32, Float64}}
    _check_coadjoint_workspace_3d(d, workspace, "coadjoint_step!")
    !(τ isa Bool) || throw(ArgumentError(
        "coadjoint_step!: τ must be a real number, got Bool $τ"))
    τ_T = _finite_step(τ, T)
    _resolve_coadjoint_tol(method.tol, T)
    all(isfinite, d.U) || throw(ArgumentError(
        "coadjoint_step!: d.U contains non-finite entries"))
    all(isfinite, d.Λ) || throw(ArgumentError(
        "coadjoint_step!: d.Λ contains non-finite entries"))
    all(>=(zero(T)), d.Λ) || throw(ArgumentError(
        "coadjoint_step!: d.Λ entries must be non-negative"))
    iszero(τ_T) && return d
    return _coadjoint_step_3d_impl!(d, method, workspace, τ_T)
end

function coadjoint_step!(
        d::CoadjointOrbitDistribution3D, method::CoadjointSplitting, τ::Real)
    return coadjoint_step!(d, method, CoadjointWorkspace(d), τ)
end
