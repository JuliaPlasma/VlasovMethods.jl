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
  - `U::Array{Complex{T}, 4}` (`const`): `Nx × Ny × Nz × R` orbital tensor;
  - `Λ::Vector{T}` (`const`): length-`R` vector of non-negative orbital weights;
  - `Ax::Array{T, 3}`, `Ay::Array{T, 3}`, `Az::Array{T, 3}` (`const`): `Nx × Ny × Nz`
    Coulomb-gauge vector potential components;
  - `Ex_perp::Array{T, 3}`, `Ey_perp::Array{T, 3}`, `Ez_perp::Array{T, 3}` (`const`):
    `Nx × Ny × Nz` solenoidal transverse electric field components;
  - `losses` (`const`): the shares `(; rank, clipped, outside)` of the profile, each of type `T`,
    that the constructor dropped, as [`CoadjointOrbitDistribution`](@ref) defines them.

The array fields cannot be rebound and are updated in place; each holds its own storage.

    CoadjointMaxwellState3D(basis, U, Λ, Ax, Ay, Az, Ex_perp, Ey_perp, Ez_perp;
        q = -one(T), B0 = zero(T), project_coulomb = false,
        losses = (; rank = 0, clipped = 0, outside = 0))

Direct constructor copying all mutable inputs into fresh typed arrays in `T` / `Complex{T}`.
Throws `DimensionMismatch` on shape mismatches and `ArgumentError` on non-1-based arrays,
`R ∉ 1:length(basis)`, zero, `Bool`, or non-finite `q`, `Bool` array, negative, or non-finite `Λ`,
`Bool` or `Complex{Bool}` array `U`, `Bool` array `Ax`, `Ay`, `Az`, `Ex_perp`, `Ey_perp`, or
`Ez_perp`, non-finite entries in `U`, `Ax`, `Ay`, `Az`, `Ex_perp`, `Ey_perp`, or `Ez_perp`, or a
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
``f_0(x, y, z, v_x, v_y, v_z) = f_x(x, v_x) f_y(y, v_y) f_z(z, v_z)`` and initial fields `Ax`,
`Ay`, `Az`, `Ex_perp`, `Ey_perp`, `Ez_perp` (each either an `AbstractArray{<:Real, 3}` of size
`(Nx, Ny, Nz)` or a callable `g(x, y, z)` sampled on `(basis.x[i], basis.y[j], basis.z[l])`).
When `project_coulomb = true` (default), applies the exact 3D Leray projection to `A` and `E_perp`,
which also removes the Nyquist mode of each component along its own axis. The factors take the
kinetic velocity ``v = p - q A``, with the projected `A` that the state stores.

Where each component of `q A` is uniform to round-off of the velocity lattice, zero included, the
shifted distribution stays separable: the constructor builds 1D positive square-root
factorisations along each axis in ``O(N_x^3 + N_y^3 + N_z^3)`` time and selects the top `R ≤ rmax` Kronecker product orbitals
``U_{i, j, l, r} = U_{x, i, a} U_{y, j, b} U_{z, l, c}`` with
``\lambda_{x,a} \lambda_{y,b} \lambda_{z,c} \ge \mathrm{rtol} \cdot \Lambda_1`` (at least one
mode). For any other `A` it takes the singular value decomposition of the dense
``N \times N`` positive factor, ``N = N_x N_y N_z``, in ``O(N^3)`` time. The factor alone holds
``N^2`` complex numbers, 268 MB on 16³ and 17 GB on 32³ modes in `Float64`, and the constructor
allocates about six to seven times as much (rising with `rmax`). Both keep the leading modes under the same `rmax` and `rtol`,
and rescale `Λ` to preserve total projected mass when `rescale_mass && R < length(basis)`.
Negative values of `fx`, `fy`, `fz` are clipped to zero independently per axis; non-real or
non-finite values on the lattice, and a velocity ``p - q A`` there that overflows in `T`, throw
`ArgumentError`. An identically zero or non-positive factor or underflowing weight product yields rank `1` with
`Λ = [zero(T)]` and a canonical unit orbital.

The constructor stores what it dropped in `losses`, with the factors at the same ``p - q A``, and
logs a warning for a loss above its bound. For a uniform `A` the losses ``l`` of the three axes join
to ``1 - \prod (1 - l)``. For any other `A` the sums take ``27 N^2`` calls of each factor, and a
product with a negative factor counts as clipped.

The constructors evaluate in plain `T` arithmetic without rescaling intermediate quantities
(FFTs, SVDs, orbital squares `abs2(U)`), so values near `floatmin(T)` or `floatmax(T)` can
underflow or overflow.
"""
mutable struct CoadjointMaxwellState3D{T <: Union{Float32, Float64}}
    const basis::CoadjointFourierBasis3D{T}
    const q::T
    const B0::T
    const U::Array{Complex{T}, 4}
    const Λ::Vector{T}
    const Ax::Array{T, 3}
    const Ay::Array{T, 3}
    const Az::Array{T, 3}
    const Ex_perp::Array{T, 3}
    const Ey_perp::Array{T, 3}
    const Ez_perp::Array{T, 3}
    const losses::_CoadjointLosses{T}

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
            project_coulomb::Bool = false,
            losses::NamedTuple = _no_losses(T)) where {T <: Union{Float32, Float64}}
        q_T, U_T, Λ_T, (Ax_T, Ay_T, Az_T, Ex_T, Ey_T, Ez_T) = _validate_maxwell_nd_state(
            basis, U, Λ, (Ax, Ay, Az, Ex_perp, Ey_perp, Ez_perp),
            ("Ax", "Ay", "Az", "Ex_perp", "Ey_perp", "Ez_perp"), q,
            "CoadjointMaxwellState3D")
        if project_coulomb
            _leray_project_nd_pair!(basis, (Ax_T, Ay_T, Az_T), (Ex_T, Ey_T, Ez_T))
            (all(isfinite, Ax_T) && all(isfinite, Ay_T) && all(isfinite, Az_T) &&
             all(isfinite, Ex_T) && all(isfinite, Ey_T) && all(isfinite, Ez_T)) ||
                throw(ArgumentError(
                    "CoadjointMaxwellState3D: Coulomb-gauge Leray projection produced non-finite entries in $T"))
        end
        B0_T = _validate_magnetic_field_2d(
            T, basis.Lx, basis.Ly, basis.hbar, q_T, B0, "CoadjointMaxwellState3D")
        losses_T = _validate_losses(T, losses, "CoadjointMaxwellState3D")
        return new{T}(
            basis, q_T, B0_T, U_T, Λ_T, Ax_T, Ay_T, Az_T, Ex_T, Ey_T, Ez_T, losses_T)
    end
end

Base.eltype(::Type{CoadjointMaxwellState3D{T}}) where {T} = T
Base.eltype(::CoadjointMaxwellState3D{T}) where {T} = T
Base.size(st::CoadjointMaxwellState3D) = size(st.U)
Base.size(st::CoadjointMaxwellState3D, dim::Integer) = size(st.U, dim)

# The value of `f` at `args` in `T`, with a negative value clipped to zero
function _profile_value_3d(::Type{T}, @nospecialize(f), args::Tuple, name::AbstractString,
        caller::AbstractString) where {T <: Union{Float32, Float64}}
    f_raw = f(args...)
    f_raw isa Real || throw(ArgumentError(
        "$caller: $name must return a real number, got $(typeof(f_raw)) $f_raw"))
    fv = convert(T, f_raw)
    isfinite(fv) || throw(ArgumentError(
        "$caller: $name returned non-finite value $f_raw at $args"))
    return fv > zero(T) ? fv : zero(T)
end

# Fourier mode m of an axis of N nodes at the node i
@inline function _axis_mode(::Type{T}, i::Int, m::Int, N::Int) where {T}
    return cispi(T(2 * mod((i - 1) * (m - 1), N)) / T(N))
end

function _build_maxwell_positive_factor_1d_3d(::Type{T}, grid::Vector{T},
        v::Vector{T}, h::T, hv::T, @nospecialize(f1d),
        axis_name::AbstractString) where {T <: Union{Float32, Float64}}
    N = length(grid)
    sqrt_hhv = sqrt(h) * sqrt(hv)
    A = zeros(Complex{T}, N, N)
    @inbounds for m in 1:N
        for i in 1:N
            fv = _profile_value_3d(
                T, f1d, (grid[i], v[m]), "f$axis_name", "CoadjointMaxwellState3D")
            if fv > zero(T)
                A[i, m] = (sqrt_hhv * sqrt(fv)) * _axis_mode(T, i, m, N)
            end
        end
    end
    return A
end

# Whether each component of q A is uniform to within round-off of its velocity lattice
function _is_uniform_potential_3d(basis::CoadjointFourierBasis3D{T}, q::T,
        Ax::Array{T, 3}, Ay::Array{T, 3},
        Az::Array{T, 3}) where {T <: Union{Float32, Float64}}
    abs_q = abs(q)
    sx = maximum(Ax) - minimum(Ax)
    sy = maximum(Ay) - minimum(Ay)
    sz = maximum(Az) - minimum(Az)
    return abs_q * sx <= 16 * eps(T) * maximum(abs, basis.vx) &&
           abs_q * sy <= 16 * eps(T) * maximum(abs, basis.vy) &&
           abs_q * sz <= 16 * eps(T) * maximum(abs, basis.vz)
end

# Whether each component of q A is zero to within round-off of its velocity lattice
function _is_zero_potential_3d(basis::CoadjointFourierBasis3D{T}, q::T,
        Ax::Array{T, 3}, Ay::Array{T, 3},
        Az::Array{T, 3}) where {T <: Union{Float32, Float64}}
    abs_q = abs(q)
    return abs_q * maximum(abs, Ax) <= 16 * eps(T) * maximum(abs, basis.vx) &&
           abs_q * maximum(abs, Ay) <= 16 * eps(T) * maximum(abs, basis.vy) &&
           abs_q * maximum(abs, Az) <= 16 * eps(T) * maximum(abs, basis.vz)
end

# Profiles f(I, v) at a node I of the 3D grid. The type parameters make the closures concrete: their
# callers take the factors as `@nospecialize` arguments, and a closure there would call each factor
# with run-time dispatch.
function _axis_profile_3d(basis::CoadjointFourierBasis3D,
        fx::FX, fy::FY, fz::FZ) where {FX, FY, FZ}
    return (I, v) -> _clipped_product(eltype(basis),
        fx(basis.x[I[1]], v[1]), fy(basis.y[I[2]], v[2]), fz(basis.z[I[3]], v[3]))
end

function _landau_profile_3d(basis::CoadjointFourierBasis3D{T}, g_xyz::G, F_perp::FP,
        F_vz::FZ, u::NTuple{2, T}) where {T, G, FP, FZ}
    return (I, v) -> _clipped_product(
        eltype(basis), g_xyz(basis.x[I[1]], basis.y[I[2]], basis.z[I[3]]),
        F_perp(_perpendicular_energy(v[1], v[2], u)), F_vz(v[3]))
end

# Losses of the profile f(I, v) at v = p - q A, with the index I of a node of the 3D grid
function _maxwell_lattice_losses_3d(basis::CoadjointFourierBasis3D{T}, f::F, q::T,
        Ax::Array{T, 3}, Ay::Array{T, 3},
        Az::Array{T, 3}) where {F, T <: Union{Float32, Float64}}
    kinetic = (I, p) -> f(I, (p[1] - q * Ax[I], p[2] - q * Ay[I], p[3] - q * Az[I]))
    return _lattice_losses(T, kinetic, CartesianIndices(size(basis)),
        (basis.vx, basis.vy, basis.vz), _velocity_periods(basis))
end

# Square root of h hv f(x, p - q A) e^{ikx} along one axis, one row per node of the 3D grid and
# one column per momentum of the axis
function _build_maxwell_axis_factor_3d(basis::CoadjointFourierBasis3D{T}, q::T,
        A::Array{T, 3}, grid::Vector{T}, h::T, hv::T, @nospecialize(f1d),
        axis::Val) where {T <: Union{Float32, Float64}}
    p = _axis_v(basis, axis)
    name = "f$(_axis_name(axis))"
    N = length(p)
    sqrt_hhv = sqrt(h) * sqrt(hv)
    C = Matrix{Complex{T}}(undef, length(A), N)
    for m in 1:N, (row, I) in enumerate(CartesianIndices(A))

        i = _axis_index(axis, Tuple(I)...)
        fv = _profile_value_3d(
            T, f1d, (grid[i], p[m] - q * A[I]), name, "CoadjointMaxwellState3D")
        C[row, m] = (sqrt_hhv * sqrt(fv)) * _axis_mode(T, i, m, N)
    end
    return C
end

# Positive factor of fx(x, vx) fy(y, vy) fz(z, vz) at v = p - q A(x), one column per momentum
function _build_maxwell_positive_factor_3d(basis::CoadjointFourierBasis3D{T}, q::T,
        Ax::Array{T, 3}, Ay::Array{T, 3}, Az::Array{T, 3}, @nospecialize(fx),
        @nospecialize(fy), @nospecialize(fz)) where {T <: Union{Float32, Float64}}
    Cx = _build_maxwell_axis_factor_3d(
        basis, q, Ax, basis.x, basis.hx, basis.hvx, fx, Val(1))
    Cy = _build_maxwell_axis_factor_3d(
        basis, q, Ay, basis.y, basis.hy, basis.hvy, fy, Val(2))
    Cz = _build_maxwell_axis_factor_3d(
        basis, q, Az, basis.z, basis.hz, basis.hvz, fz, Val(3))
    N_tot = length(basis)
    B = Matrix{Complex{T}}(undef, N_tot, N_tot)
    for (col, I) in enumerate(CartesianIndices(Ax))
        m, n, o = Tuple(I)
        @views B[:, col] .= Cx[:, m] .* Cy[:, n] .* Cz[:, o]
    end
    return B
end

# Leading orbitals and weights of B B', at most `rmax`, with the weights at or above `rtol` times
# the largest; the rank-1 zero state for B = 0. Also returns the trace of these modes before the
# rescaling and that of all modes.
function _truncated_orbitals_3d(basis::CoadjointFourierBasis3D{T}, B::Matrix{Complex{T}},
        rmax::Int, rtol::T, rescale_mass::Bool) where {T <: Union{Float32, Float64}}
    F = svd!(B)
    Λ_all = F.S .^ 2
    iszero(Λ_all[1]) &&
        return _canonical_unit_orbital_nd(basis), zeros(T, 1), zero(T), zero(T)
    R = min(rmax, max(1, count(>=(rtol * Λ_all[1]), Λ_all)))
    U = reshape(view(F.U, :, 1:R), basis.Nx, basis.Ny, basis.Nz, R)
    Λ = Λ_all[1:R]
    kept, total = sum(Λ), sum(Λ_all)
    if rescale_mass && R < length(Λ_all)
        Λ .*= total / kept
    end
    return U, Λ, kept, total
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
    q_T = _validate_charge(T, q, "CoadjointMaxwellState3D")

    Ax = _init_maxwell_nd_field(basis, Ax_init, "Ax_init")
    Ay = _init_maxwell_nd_field(basis, Ay_init, "Ay_init")
    Az = _init_maxwell_nd_field(basis, Az_init, "Az_init")
    Ex_perp = _init_maxwell_nd_field(basis, Ex_perp_init, "Ex_perp_init")
    Ey_perp = _init_maxwell_nd_field(basis, Ey_perp_init, "Ey_perp_init")
    Ez_perp = _init_maxwell_nd_field(basis, Ez_perp_init, "Ez_perp_init")

    if project_coulomb
        _leray_project_nd_pair!(basis, (Ax, Ay, Az), (Ex_perp, Ey_perp, Ez_perp))
        (all(isfinite, Ax) && all(isfinite, Ay) && all(isfinite, Az) &&
         all(isfinite, Ex_perp) && all(isfinite, Ey_perp) && all(isfinite, Ez_perp)) ||
            throw(ArgumentError(
                "CoadjointMaxwellState3D: Coulomb-gauge Leray projection produced non-finite entries in $T"))
    end

    for (f1d, grid, p, A, name) in ((fx, basis.x, basis.vx, Ax, "x"),
        (fy, basis.y, basis.vy, Ay, "y"), (fz, basis.z, basis.vz, Az, "z"))
        applicable(f1d, grid[1], p[1]) || throw(ArgumentError(
            "CoadjointMaxwellState3D: f$name must be callable as f(coord, vel), got $(typeof(f1d))"))
        lo, hi = extrema(p)
        all(a -> isfinite(lo - q_T * a) && isfinite(hi - q_T * a), A) ||
            throw(ArgumentError(
                "CoadjointMaxwellState3D: kinetic velocity p - q * A overflowed in $T"))
    end

    if !_is_uniform_potential_3d(basis, q_T, Ax, Ay, Az)
        B = _build_maxwell_positive_factor_3d(basis, q_T, Ax, Ay, Az, fx, fy, fz)
        U, Λ, kept, total = _truncated_orbitals_3d(
            basis, B, Int(rmax), rtol_T, rescale_mass)
        f = _axis_profile_3d(basis, fx, fy, fz)
        lattice = _maxwell_lattice_losses_3d(basis, f, q_T, Ax, Ay, Az)
        return CoadjointMaxwellState3D(
            basis, U, Λ, Ax, Ay, Az, Ex_perp, Ey_perp, Ez_perp;
            q = q_T, project_coulomb = false,
            losses = _report_losses(T, "CoadjointMaxwellState3D", kept, total, lattice))
    end

    # A uniform potential shifts the velocity lattice of each axis, so the state stays separable
    vx, vy, vz = basis.vx .- q_T * Ax[1], basis.vy .- q_T * Ay[1], basis.vz .- q_T * Az[1]
    Ax_f = _build_maxwell_positive_factor_1d_3d(
        T, basis.x, vx, basis.hx, basis.hvx, fx, "x")
    Ay_f = _build_maxwell_positive_factor_1d_3d(
        T, basis.y, vy, basis.hy, basis.hvy, fy, "y")
    Az_f = _build_maxwell_positive_factor_1d_3d(
        T, basis.z, vz, basis.hz, basis.hvz, fz, "z")

    Fx = svd!(Ax_f)
    Fy = svd!(Ay_f)
    Fz = svd!(Az_f)
    Λx_all = Fx.S .^ 2
    Λy_all = Fy.S .^ 2
    Λz_all = Fz.S .^ 2

    lattice_axes = _separable_losses_3d(basis, (fx, fy, fz), (vx, vy, vz))
    report(kept) = _report_losses(T, "CoadjointMaxwellState3D", kept,
        (sum(Λx_all) * sum(Λy_all)) * sum(Λz_all), lattice_axes...)

    if iszero(Λx_all[1]) || iszero(Λy_all[1]) || iszero(Λz_all[1])
        return CoadjointMaxwellState3D(
            basis, _canonical_unit_orbital_nd(basis), zeros(T, 1),
            Ax, Ay, Az, Ex_perp, Ey_perp, Ez_perp;
            q = q_T, project_coulomb = false, losses = report(zero(T)))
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
            basis, _canonical_unit_orbital_nd(basis), zeros(T, 1),
            Ax, Ay, Az, Ex_perp, Ey_perp, Ez_perp;
            q = q_T, project_coulomb = false, losses = report(zero(T)))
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
    return CoadjointMaxwellState3D(
        basis, U_sel, Λ_sel, Ax, Ay, Az, Ex_perp, Ey_perp, Ez_perp;
        q = q_T, project_coulomb = false, losses)
end

@doc raw"""
    coadjoint_landau_maxwell_state(basis::CoadjointFourierBasis3D{T}, g_xyz, F_perp, F_vz,
        Ax_init, Ay_init, Az_init, Ex_perp_init, Ey_perp_init, Ez_perp_init;
        q = -one(T), B0 = zero(T), drift = (zero(T), zero(T)),
        rmax = length(basis), rtol = T(1e-10), rescale_mass = true,
        project_coulomb = true)

Construct a positive rank-`R` 3D3V [`CoadjointMaxwellState3D`](@ref) from the profiles `F_perp` of
the perpendicular energy and `F_vz` of the velocity along `z`, coupled to initial 3D Coulomb-gauge
electromagnetic fields under a uniform external magnetic field
``\mathbf{B}_0 = B_0 \hat{\mathbf{z}}``.

The profiles take the kinetic velocity ``\mathbf{v} = \mathbf{p} - q \mathbf{A}``, with the
potential ``\mathbf{A}`` that the state stores, after the projection where
`project_coulomb = true`. Where that ``q \mathbf{A}`` is zero to round-off of the velocity lattice,
the orbitals and weights are those of [`coadjoint_landau_distribution`](@ref), in the exact discrete
Landau–Fourier eigenbasis. Otherwise the state is ``B B^\dagger`` with the dense factor

```math
B = (2\pi\hbar)^{3/2} \sqrt{g} \, \sqrt{F_\perp(\hat{H}_\perp)} \, \sqrt{F_{v_z}(\hat{v}_z)} .
```

``\hat{H}_\perp`` is the discrete perpendicular kinetic Hamiltonian with ``(A_x, A_y)`` and `drift`
at each `z` node, and ``\hat{v}_z`` the discrete velocity along `z` with ``A_z`` at each `(x, y)`
node. Negative values of the profiles are clipped to zero. The singular value decomposition of the
``N \times N`` factor ``B``, ``N = N_x N_y N_z``, takes ``O(N^3)`` time, also for a uniform
potential that is not zero. ``B`` alone holds 268 MB on 16³ and 17 GB on 32³ modes in `Float64`, and
the constructor allocates about six to eight times as much (rising with `rmax`). Throws `ArgumentError` where the kinetic energy
of ``\mathbf{p} - q \mathbf{A}`` overflows in `T`.

The field `losses` of the state is that of [`coadjoint_landau_distribution`](@ref) with
``\mathbf{v} = \mathbf{p} - q \mathbf{A}``, and a loss above its bound gives a warning.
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
    caller = "coadjoint_landau_maxwell_state"
    q_T = _validate_charge(T, q, caller)
    Ax = _init_maxwell_nd_field(basis, Ax_init, "Ax_init")
    Ay = _init_maxwell_nd_field(basis, Ay_init, "Ay_init")
    Az = _init_maxwell_nd_field(basis, Az_init, "Az_init")
    Ex_perp = _init_maxwell_nd_field(basis, Ex_perp_init, "Ex_perp_init")
    Ey_perp = _init_maxwell_nd_field(basis, Ey_perp_init, "Ey_perp_init")
    Ez_perp = _init_maxwell_nd_field(basis, Ez_perp_init, "Ez_perp_init")
    if project_coulomb
        _leray_project_nd_pair!(basis, (Ax, Ay, Az), (Ex_perp, Ey_perp, Ez_perp))
        (all(isfinite, Ax) && all(isfinite, Ay) && all(isfinite, Az) &&
         all(isfinite, Ex_perp) && all(isfinite, Ey_perp) && all(isfinite, Ez_perp)) ||
            throw(ArgumentError(
                "coadjoint_landau_maxwell_state: Coulomb-gauge Leray projection produced non-finite entries in $T"))
    end
    if _is_zero_potential_3d(basis, q_T, Ax, Ay, Az)
        d = _landau_distribution_3d(basis, g_xyz, F_perp, F_vz, q_T, B0, drift, rmax, rtol,
            rescale_mass, caller)
        return CoadjointMaxwellState3D(
            basis, d.U, d.Λ, Ax, Ay, Az, Ex_perp, Ey_perp, Ez_perp;
            q = d.q, B0 = d.B0, project_coulomb = false, d.losses)
    end
    N_tot = length(basis)
    !(rmax isa Bool) && 1 <= rmax <= N_tot || throw(ArgumentError(
        "$caller: rmax = $rmax must be an integer in 1:$N_tot"))
    rtol_T = _validate_rtol_nd(T, rtol, caller)
    B0_T = _validate_magnetic_field_2d(
        T, basis.Lx, basis.Ly, basis.hbar, q_T, B0, caller)
    ux, uy = _validate_drift_2d(T, drift, caller)
    B = _build_landau_factor_3d(
        basis, g_xyz, F_perp, F_vz, q_T .* Ax, q_T .* Ay, q_T .* Az, q_T, B0_T, ux, uy, caller)
    U, Λ, kept, total = _truncated_orbitals_3d(basis, B, Int(rmax), rtol_T, rescale_mass)
    f = _landau_profile_3d(basis, g_xyz, F_perp, F_vz, (ux, uy))
    lattice = _maxwell_lattice_losses_3d(basis, f, q_T, Ax, Ay, Az)
    return CoadjointMaxwellState3D(
        basis, U, Λ, Ax, Ay, Az, Ex_perp, Ey_perp, Ez_perp;
        q = q_T, B0 = B0_T, project_coulomb = false,
        losses = _report_losses(T, caller, kept, total, lattice))
end

# Positive factor √g √F_perp(H_perp) √F_vz(v̂_z) of a Landau state with a vector potential, up to
# a unitary matrix on the right. `qAx`, `qAy` and `qAz` hold q A. H_perp is one 2D kinetic
# Hamiltonian per z node, and v̂_z = Gz (p_z - q Āz) Gz' one operator per (x, y) node, with the
# Peierls decomposition (Āz, Gz) of A_z along z. The two do not commute in general.
function _build_landau_factor_3d(basis::CoadjointFourierBasis3D{T}, @nospecialize(g_xyz),
        @nospecialize(F_perp), @nospecialize(F_vz), qAx::Array{T, 3}, qAy::Array{T, 3},
        qAz::Array{T, 3}, q::T, B0::T, ux::T, uy::T,
        caller::AbstractString) where {T <: Union{Float32, Float64}}
    Nx, Ny, Nz = basis.Nx, basis.Ny, basis.Nz
    N_xy = Nx * Ny
    _check_kinetic_energy(basis.vx, qAx, caller)
    _check_kinetic_energy(basis.vy, qAy, caller)
    _check_kinetic_energy(basis.vz, qAz, caller)
    qAx_bar, Gx = _peierls_decompose(basis, one(T), qAx, Val(1))
    qAy_bar, Gy = _peierls_decompose(basis, one(T), qAy, Val(2))
    qAz_bar, Gz = _peierls_decompose(basis, one(T), qAz, Val(3))

    # The weight (2π ħ)³ F_perp F_vz: (2π ħ)² goes to the root of F_perp, and 2π ħ = Lz hvz to
    # the root of F_vz, on the normalised z modes
    planck = (T(2) * T(π)) * basis.hbar
    Z = Array{Complex{T}, 3}(undef, N_xy, Nz, Nz) # √(planck F_vz) of v̂_z: (x, y), z, p_z
    for m in 1:Nz, j in 1:Ny, i in 1:Nx
        vz = basis.vz[m] - qAz_bar[i, j]
        fz = _profile_value_3d(T, F_vz, (vz,), "F_vz", caller)
        amp = sqrt(planck * fz) / sqrt(T(Nz))
        xy = (j - 1) * Nx + i
        for l in 1:Nz
            Z[xy, l, m] = amp * (Gz[i, j, l] * _axis_mode(T, l, m, Nz))
        end
    end

    B = Matrix{Complex{T}}(undef, N_xy * Nz, N_xy * Nz)
    for l in 1:Nz
        V, f_perp = _build_landau_modes_2d(
            T, basis.x, basis.y, first(basis.x_domain), first(basis.y_domain),
            basis.hx, basis.hy, basis.vx, basis.vy, basis.hbar, q, B0, ux, uy, F_perp, caller,
            qAx_bar[:, l], Gx[:, :, l], qAy_bar[:, l], Gy[:, :, l])
        S = (V .* (planck .* sqrt.(f_perp))') * V'
        for j in 1:Ny, i in 1:Nx

            g = _profile_value_3d(
                T, g_xyz, (basis.x[i], basis.y[j], basis.z[l]), "g_xyz", caller)
            @views S[(j - 1) * Nx + i, :] .*= sqrt(g)
        end
        rows = ((l - 1) * N_xy + 1):(l * N_xy)
        for m in 1:Nz
            cols = ((m - 1) * N_xy + 1):(m * N_xy)
            @views B[rows, cols] .= S .* transpose(Z[:, l, m])
        end
    end
    return B
end

# Adds the canonical momentum current of orbital `a` along the axis, `fac` Re(conj(U) p U), to
# `J`, with the velocity lattice `v` of the axis and in-place 1D FFT plans along it.
function _weyl_current_axis_3d!(J::Array{T, 3}, u_buf::Array{Complex{T}, 3},
        U::Array{Complex{T}, 4}, a::Int, fac::T, v::Vector{T}, plan_f, plan_b,
        axis::Val) where {T <: Union{Float32, Float64}}
    @inbounds for l in axes(J, 3), j in axes(J, 2), i in axes(J, 1)
        u_buf[i, j, l] = U[i, j, l, a]
    end
    mul!(u_buf, plan_f, u_buf)
    @inbounds for l in axes(J, 3), j in axes(J, 2), i in axes(J, 1)
        u_buf[i, j, l] *= v[_axis_index(axis, i, j, l)]
    end
    mul!(u_buf, plan_b, u_buf)
    @inbounds for l in axes(J, 3), j in axes(J, 2), i in axes(J, 1)
        J[i, j, l] += fac * real(conj(U[i, j, l, a]) * u_buf[i, j, l])
    end
    return nothing
end

# With B0 ≠ 0, adds the kinetic current of orbital `a` along x (`Val(1)`) or y (`Val(2)`),
# `fac` Re(conj(Ũ) v Ũ), to `J`: Ũ = conj(G) U, times the Landau-x gauge factor `G_xy` along x,
# and v the kinetic velocity of the magnetic substeps, v - (q A_bar + the Landau shift), wrapped
# into the Brillouin zone. `G` and `A_bar` are the Peierls decomposition of A along the axis.
function _landau_current_axis_3d!(J::Array{T, 3}, u_buf::Array{Complex{T}, 3},
        U::Array{Complex{T}, 4}, a::Int, fac::T, G::Array{Complex{T}, 3}, A_bar::Matrix{T},
        G_xy::Matrix{Complex{T}}, basis::CoadjointFourierBasis3D{T}, q::T, qB0::T,
        plan_f, plan_b, axis::Val{d}) where {T <: Union{Float32, Float64}, d}
    v_grid = _axis_v(basis, axis)
    Vmax = _axis_vmax(basis, axis)
    @inbounds for l in axes(J, 3), j in axes(J, 2), i in axes(J, 1)
        g = d == 1 ? conj(G[i, j, l]) * G_xy[i, j] : conj(G[i, j, l])
        u_buf[i, j, l] = g * U[i, j, l, a]
    end
    mul!(u_buf, plan_f, u_buf)
    @inbounds for l in axes(J, 3), j in axes(J, 2), i in axes(J, 1)
        t1, t2 = _across(axis, i, j, l)
        qAb = q * A_bar[t1, t2] + _landau_shift(basis, qB0, axis, t1)
        u_buf[i, j, l] *= _wrap_brillouin(v_grid[_axis_index(axis, i, j, l)] - qAb, Vmax)
    end
    mul!(u_buf, plan_b, u_buf)
    @inbounds for l in axes(J, 3), j in axes(J, 2), i in axes(J, 1)
        g = d == 1 ? conj(G[i, j, l]) * G_xy[i, j] : conj(G[i, j, l])
        J[i, j, l] += fac * real(conj(g * U[i, j, l, a]) * u_buf[i, j, l])
    end
    return nothing
end

# Longitudinal field -∂ϕ along the axis from `ϕ_hat`, with the Nyquist-zeroed first-derivative
# wavenumbers, and the total field E_long + E_perp; `buf` is scratch for the inverse 3D FFT.
function _longitudinal_field_3d(buf::Array{Complex{T}, 3}, ϕ_hat::Array{Complex{T}, 3},
        E_perp::Array{T, 3}, plan_b3, basis::CoadjointFourierBasis3D{T},
        axis::Val) where {T <: Union{Float32, Float64}}
    k_d1 = _axis_k_d1(basis, axis)
    @inbounds for l in axes(buf, 3), j in axes(buf, 2), i in axes(buf, 1)
        ph = ϕ_hat[i, j, l]
        k = k_d1[_axis_index(axis, i, j, l)]
        buf[i, j, l] = Complex{T}(k * imag(ph), -k * real(ph))
    end
    mul!(buf, plan_b3, buf)
    E_long = Array{T, 3}(undef, size(E_perp))
    E = Array{T, 3}(undef, size(E_perp))
    @inbounds for l in axes(buf, 3), j in axes(buf, 2), i in axes(buf, 1)
        el = real(buf[i, j, l])
        E_long[i, j, l] = el
        E[i, j, l] = el + E_perp[i, j, l]
    end
    return E_long, E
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
    # With no active orbital the currents are zero; the Peierls phases are not formed, as for B0 == 0
    all(iszero, Λ) && return Jx, Jy, Jz
    plan_fx = plan_fft!(u_buf, 1)
    plan_bx = plan_ifft!(u_buf, 1)
    plan_fy = plan_fft!(u_buf, 2)
    plan_by = plan_ifft!(u_buf, 2)
    plan_fz = plan_fft!(u_buf, 3)
    plan_bz = plan_ifft!(u_buf, 3)

    has_B0 = !iszero(st.B0)
    qB0 = q * st.B0
    G_xy = has_B0 ?
           _build_landau_gauge_xy(T, basis.x, basis.y, first(basis.x_domain),
        first(basis.y_domain), q, st.B0, basis.hbar) :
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
        _peierls_decompose!(Gx_phase, Ax_bar, plan_fx, plan_bx, basis, q, st.Ax, Val(1))
        _peierls_decompose!(Gy_phase, Ay_bar, plan_fy, plan_by, basis, q, st.Ay, Val(2))
    end

    for a in 1:R
        la = Λ[a]
        iszero(la) && continue
        fac = (q * la) * inv_dV
        if has_B0
            _landau_current_axis_3d!(Jx, u_buf, U, a, fac, Gx_phase, Ax_bar, G_xy, basis,
                q, qB0, plan_fx, plan_bx, Val(1))
            _landau_current_axis_3d!(Jy, u_buf, U, a, fac, Gy_phase, Ay_bar, G_xy, basis,
                q, qB0, plan_fy, plan_by, Val(2))
        else
            _weyl_current_axis_3d!(Jx, u_buf, U, a, fac, vx, plan_fx, plan_bx, Val(1))
            _weyl_current_axis_3d!(Jy, u_buf, U, a, fac, vy, plan_fy, plan_by, Val(2))
        end
        _weyl_current_axis_3d!(Jz, u_buf, U, a, fac, vz, plan_fz, plan_bz, Val(3))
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

Throws `DimensionMismatch` if `st.Λ` has been resized away from the rank of `st.U`. Every field
evaluates in plain `T` arithmetic without rescaling intermediates
(density sums, FFTs, the Poisson product `q * G_hat`, derivative and current products), so a state
or basis whose values approach `floatmin(T)` or `floatmax(T)` can underflow or overflow.
"""
function coadjoint_maxwell_fields(
        st::CoadjointMaxwellState3D{T}) where {T <: Union{Float32, Float64}}
    _check_maxwell_nd_shape(st, "coadjoint_maxwell_fields")
    basis = st.basis
    Nx, Ny, Nz = basis.Nx, basis.Ny, basis.Nz

    n = Array{T, 3}(undef, Nx, Ny, Nz)
    buf1 = Array{Complex{T}, 3}(undef, Nx, Ny, Nz)
    buf2 = Array{Complex{T}, 3}(undef, Nx, Ny, Nz)
    buf3 = Array{Complex{T}, 3}(undef, Nx, Ny, Nz)
    plan_f3 = plan_fft!(buf1)
    plan_b3 = plan_ifft!(buf1)

    _maxwell_nd_density_poisson!(n, buf1, buf2, plan_f3, plan_b3, st)
    ϕ = Array{T, 3}(undef, Nx, Ny, Nz)
    @inbounds for l in 1:Nz, j in 1:Ny, i in 1:Nx
        ϕ[i, j, l] = real(buf1[i, j, l])
    end

    Ex_long, Ex = _longitudinal_field_3d(buf1, buf2, st.Ex_perp, plan_b3, basis, Val(1))
    Ey_long, Ey = _longitudinal_field_3d(buf1, buf2, st.Ey_perp, plan_b3, basis, Val(2))
    Ez_long, Ez = _longitudinal_field_3d(buf1, buf2, st.Ez_perp, plan_b3, basis, Val(3))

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
`cubic_casimir`, `div_B_error`, `div_A_error`, `div_E_perp_error`, and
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
  - solenoidal magnetic divergence residual `div_B_error = max|∇ · (∇ × A)|`, Coulomb-gauge
    divergence residuals `div_A_error` and `div_E_perp_error`, and orbital overlap residual
    `max_orthonormality_error = max_{a,b} |(U_mat' * U_mat - I_R)[a, b]|`.

`div_B_error` is a structural identity: `B` is the spectral curl of `A`, and its divergence
applies the same `kx_d1`, `ky_d1`, `kz_d1` to the same array, so the residual measures the
round-off of an algebraic zero for every state and detects no magnetic monopole. A charge mode at
a Nyquist index has no potential, no longitudinal field and no share of `energy_E_long`.

Throws `DimensionMismatch` if `st.Λ` has been resized away from the rank of `st.U`. Every
quantity evaluates in plain `T` arithmetic without rescaling intermediates (density sums, FFTs,
field squares, Peierls gauge phases, `Λ^2`, `Λ^3`, `ħ^3`, `ħ^6`), so a state or basis whose
values approach `floatmin(T)` or `floatmax(T)` can underflow or overflow.
"""
function coadjoint_maxwell_invariants(
        st::CoadjointMaxwellState3D{T}) where {T <: Union{Float32, Float64}}
    _check_maxwell_nd_shape(st, "coadjoint_maxwell_invariants")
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

    _maxwell_nd_density_poisson!(n, buf1, buf2, plan_f3, plan_b3, st)
    k2 = basis.k2

    mass = dV * sum(n)
    n_bar = ((mass / basis.Lx) / basis.Ly) / basis.Lz
    s_ep = zero(T)
    @inbounds for l in 1:Nz, j in 1:Ny, i in 1:Nx
        s_ep += (n[i, j, l] - n_bar) * real(buf1[i, j, l])
    end
    energy_E_long = (T(0.5) * q) * dV * s_ep

    # Exact Peierls gauge-covariant kinetic energies along x, y, and z (reusing buf1 and buf2)
    # (with B0 ≠ 0 along x and y in the Landau gauges of the magnetic substeps)
    G_xy = iszero(st.B0) ? Matrix{Complex{T}}(undef, 0, 0) :
           _build_landau_gauge_xy(T, basis.x, basis.y, first(basis.x_domain),
        first(basis.y_domain), q, st.B0, basis.hbar)
    energy_kinetic_x = _peierls_kinetic_energy!(buf1, buf2, st, G_xy, Val(1))
    energy_kinetic_y = _peierls_kinetic_energy!(buf1, buf2, st, G_xy, Val(2))
    energy_kinetic_z = _peierls_kinetic_energy!(buf1, buf2, st, G_xy, Val(3))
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

    div_A_error = _div_nd_hat_max!(buf4, (buf1, buf2, buf3), plan_b3, basis)
    _curl_3d_hat!(buf1, buf2, buf3, basis)
    div_B_error = _div_nd_hat_max!(buf4, (buf1, buf2, buf3), plan_b3, basis)

    @inbounds for l in 1:Nz, j in 1:Ny, i in 1:Nx
        buf1[i, j, l] = Complex{T}(st.Ex_perp[i, j, l])
        buf2[i, j, l] = Complex{T}(st.Ey_perp[i, j, l])
        buf3[i, j, l] = Complex{T}(st.Ez_perp[i, j, l])
    end
    mul!(buf1, plan_f3, buf1)
    mul!(buf2, plan_f3, buf2)
    mul!(buf3, plan_f3, buf3)
    div_E_perp_error = _div_nd_hat_max!(buf4, (buf1, buf2, buf3), plan_b3, basis)

    U_mat = reshape(U, Nx * Ny * Nz, R)
    G_ov = adjoint(U_mat) * U_mat
    purity_casimir, cubic_casimir = _casimirs_nd(Val(3), G_ov, Λ, basis.hbar)
    max_orthonormality_error = _max_gram_error(G_ov)

    return (; mass, energy_kinetic_x, energy_kinetic_y, energy_kinetic_z, energy_kinetic,
        energy_E_long, energy_E_perp, energy_B, energy,
        purity_casimir, cubic_casimir,
        div_B_error, div_A_error, div_E_perp_error, max_orthonormality_error)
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

Before any write, validates the length of `st.Λ`, workspace compatibility (basis kind, element
type, workspace data type, grid size, domains, `hbar`, charge `q`, external magnetic field `B0`,
and rank), finiteness and non-`Bool` type of `τ`, finiteness of `method.tol` in `T = eltype(st)`,
finiteness of `st.U`, `st.Λ`, `st.Ax`, `st.Ay`, `st.Az`, `st.Ex_perp`, `st.Ey_perp`, `st.Ez_perp`,
and non-negativity of `st.Λ`. Throws `DimensionMismatch` if `st.Λ` has been resized and
`ArgumentError` on all other invalid inputs. A zero step (`τ == 0`) returns `st` unchanged;
negative `τ` steps backward in time.

Recomputes ``\omega_p^2 = q^2 \sum \Lambda / (L_x L_y L_z)`` dynamically from `st.Λ` on each step,
uses the full `basis.k2` (including Nyquist modes) in ``\Phi_{\mathrm{EM}}``, and applies the exact
3D Leray projection to the summed substep discrete continuity current
``(\Delta Q_x, \Delta Q_y, \Delta Q_z)`` onto ``\nabla \cdot E_\perp = 0`` with the
projection of the kinetic constructor, which keeps the Nyquist mode of each component of
`E_perp` along its own axis out of the currents; a state without these modes and without the
x-Nyquist mode of `Ax`, the y-Nyquist mode of `Ay`, and the z-Nyquist mode of `Az` keeps none of
them.

With `B0 ≠ 0`, each Strang substep of length `τ_s` runs the x and y sweeps on each side of the
z sweep as `max(1, ⌈|q B0| τ_s⌉)` cyclotron subcycles, so the cost of a step grows linearly with
`|q B0| τ`, without a bound (throwing `ErrorException` if the subcycle count exceeds `typemax(Int)`).

Every substep evaluates in plain `T` arithmetic without rescaling intermediate quantities and
without pre-step rollback backups: each phase is `θ = -(τ * value) / ħ` with the Yoshida weight
folded into `τ`, and ``\omega_p^2``, the Poisson product `q * G_hat`, the currents, FFTs, and
density sums are plain `T` products. A step, state, or basis whose values approach `floatmin(T)`
or `floatmax(T)` can therefore underflow or overflow (with ``O(1)`` throws on ``\omega_p^2``,
Yoshida substep weight, or cyclotron subcycle overflow).
"""
function coadjoint_maxwell_step!(st::CoadjointMaxwellState3D{T},
        method::CoadjointMaxwellSplitting, ws::CoadjointMaxwellWorkspace,
        τ::Real) where {T <: Union{Float32, Float64}}
    return _coadjoint_maxwell_step_nd!(st, method, ws, τ)
end

function coadjoint_maxwell_step!(
        st::CoadjointMaxwellState3D, method::CoadjointMaxwellSplitting, τ::Real)
    return coadjoint_maxwell_step!(st, method, CoadjointMaxwellWorkspace(st), τ)
end
