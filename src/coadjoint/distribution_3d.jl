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
        hbar_T = _validate_basis_nd_hbar(T, hbar, "CoadjointFourierBasis3D")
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
        q_T, U_T, Λ_T = _validate_orbit_factors_nd(
            basis, U, Λ, q, "CoadjointOrbitDistribution3D")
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
    rtol_T = _validate_rtol_nd(T, rtol, "CoadjointOrbitDistribution3D")
    q_T = _validate_charge(T, q, "CoadjointOrbitDistribution3D")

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
        return CoadjointOrbitDistribution3D(basis, _canonical_unit_orbital_nd(basis),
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
        return CoadjointOrbitDistribution3D(basis, _canonical_unit_orbital_nd(basis),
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
    rtol_T = _validate_rtol_nd(T, rtol, "coadjoint_landau_distribution")
    q_T = _validate_charge(T, q, "coadjoint_landau_distribution")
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
    zero_state() = CoadjointOrbitDistribution3D(basis, _canonical_unit_orbital_nd(basis),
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
    _check_distribution_nd_shape(d, "coadjoint_invariants")
    mass, energy_potential = _invariants_nd_density_potential(d.basis, d.U, d.Λ, d.q)
    energy_kinetic, momentum_x, momentum_y, momentum_z = _invariants_nd_kinetic(
        d.basis, d.U, d.Λ, d.q, d.B0)
    purity_casimir, cubic_casimir, max_orthonormality_error = _invariants_nd_orbit(
        d.basis, d.U, d.Λ)
    energy = energy_kinetic + energy_potential

    return (; mass, energy_kinetic, energy_potential, energy,
        momentum_x, momentum_y, momentum_z, purity_casimir, cubic_casimir,
        max_orthonormality_error)
end
