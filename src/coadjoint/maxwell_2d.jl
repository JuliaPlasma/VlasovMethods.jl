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
    field components;
  - `losses` (`const`): the shares `(; rank, clipped, outside)` of the profile, each of type `T`,
    that the constructor dropped, as [`CoadjointOrbitDistribution`](@ref) defines them.

The array fields cannot be rebound and are updated in place; each holds its own storage.

    CoadjointMaxwellState2D(basis, U, Λ, Ax, Ay, Ex_perp, Ey_perp; q = -one(T), B0 = zero(T),
        losses = (; rank = 0, clipped = 0, outside = 0))

Direct constructor copying all mutable inputs into fresh typed arrays in `T` / `Complex{T}`.
Throws `DimensionMismatch` on shape mismatches and `ArgumentError` on non-1-based arrays,
`R ∉ 1:length(basis)`, zero, `Bool`, or non-finite `q`, `Bool` array, negative, or non-finite `Λ`,
`Bool` or `Complex{Bool}` array `U`, `Bool` array `Ax`, `Ay`, `Ex_perp`, or `Ey_perp`, non-finite
entries in `U`, `Ax`, `Ay`, `Ex_perp`, or `Ey_perp`, or a `B0` that is `Bool`, non-finite, nonzero
but zero in `T`, or not verifiably flux-quantised in `T`. It does not check or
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
kinetic velocity shift ``(v_x, v_y) = (p_x - q A_x, p_y - q A_y)`` during positive square-root
factorisation. Negative values of `f0` are clipped to zero; an identically zero or non-positive
`f0` yields rank `1` with `Λ = [zero(T)]` and a canonical unit orbital. Keeps
`R = min(rmax, r_tol)` modes with ``\Lambda_a \ge \mathrm{rtol} \cdot \Lambda_1`` (at least one
mode) and rescales `Λ` to preserve total projected mass when `rescale_mass && R < length(basis)`.
Stores what it dropped in `losses`, with `f0` at the same ``p - q A``, and logs a warning for a loss
above its bound; the sums for `losses` take ``9 (N_x N_y)^2`` calls of `f0`.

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
    const losses::_CoadjointLosses{T}

    function CoadjointMaxwellState2D(basis::CoadjointFourierBasis2D{T},
            U::AbstractArray{<:Number, 3}, Λ::AbstractVector{<:Real},
            Ax::AbstractMatrix{<:Real}, Ay::AbstractMatrix{<:Real},
            Ex_perp::AbstractMatrix{<:Real}, Ey_perp::AbstractMatrix{<:Real};
            q::Real = -one(T), B0::Real = zero(T),
            losses::NamedTuple = _no_losses(T)) where {T <: Union{Float32, Float64}}
        q_T, U_T, Λ_T, (Ax_T, Ay_T, Ex_T, Ey_T) = _validate_maxwell_nd_state(
            basis, U, Λ, (Ax, Ay, Ex_perp, Ey_perp),
            ("Ax", "Ay", "Ex_perp", "Ey_perp"), q, "CoadjointMaxwellState2D")
        B0_T = _validate_magnetic_field_2d(
            T, basis.Lx, basis.Ly, basis.hbar, q_T, B0, "CoadjointMaxwellState2D")
        losses_T = _validate_losses(T, losses, "CoadjointMaxwellState2D")
        return new{T}(basis, q_T, B0_T, U_T, Λ_T, Ax_T, Ay_T, Ex_T, Ey_T, losses_T)
    end
end

Base.eltype(::Type{CoadjointMaxwellState2D{T}}) where {T} = T
Base.eltype(::CoadjointMaxwellState2D{T}) where {T} = T
Base.size(st::CoadjointMaxwellState2D) = size(st.U)
Base.size(st::CoadjointMaxwellState2D, dim::Integer) = size(st.U, dim)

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
                        "CoadjointMaxwellState2D: kinetic velocity p - q * A overflowed in $T"))
                    f_raw = f0(x[i], yj, vx, vy)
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

# Losses of the profile f0(x, y, p - q A)
function _maxwell_lattice_losses_2d(basis::CoadjointFourierBasis2D{T}, f0, q::T,
        Ax::Matrix{T}, Ay::Matrix{T}) where {T <: Union{Float32, Float64}}
    f = (I, p) -> f0(basis.x[I[1]], basis.y[I[2]], p[1] - q * Ax[I], p[2] - q * Ay[I])
    return _lattice_losses(T, f, CartesianIndices(size(basis)), (basis.vx, basis.vy),
        _velocity_periods(basis))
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
    q_T = _validate_charge(T, q, "CoadjointMaxwellState2D")

    Ax = _init_maxwell_nd_field(basis, Ax_init, "Ax_init")
    Ay = _init_maxwell_nd_field(basis, Ay_init, "Ay_init")
    Ex_perp = _init_maxwell_nd_field(basis, Ex_perp_init, "Ex_perp_init")
    Ey_perp = _init_maxwell_nd_field(basis, Ey_perp_init, "Ey_perp_init")

    if project_coulomb
        _leray_project_nd_pair!(basis, (Ax, Ay), (Ex_perp, Ey_perp))
        (all(isfinite, Ax) && all(isfinite, Ay) &&
         all(isfinite, Ex_perp) && all(isfinite, Ey_perp)) ||
            throw(ArgumentError(
                "CoadjointMaxwellState2D: Coulomb-gauge Leray projection produced non-finite entries in $T"))
    end

    A = _build_maxwell_positive_factor_2d(basis, f0, q_T, Ax, Ay)
    F = svd!(A)
    Λ_all = Vector{T}(F.S .^ 2)

    lattice = _maxwell_lattice_losses_2d(basis, f0, q_T, Ax, Ay)
    report(kept) = _report_losses(T, "CoadjointMaxwellState2D", kept, sum(Λ_all), lattice)

    if iszero(Λ_all[1])
        return CoadjointMaxwellState2D(
            basis, _canonical_unit_orbital_nd(basis), zeros(T, 1),
            Ax, Ay, Ex_perp, Ey_perp; q = q_T, losses = report(zero(T)))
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
    return CoadjointMaxwellState2D(
        basis, U_sel, Λ_sel, Ax, Ay, Ex_perp, Ey_perp; q = q_T, losses)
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

The field `losses` of the state is that of [`coadjoint_landau_distribution`](@ref) with
``\mathbf{v} = \mathbf{p} - q \mathbf{A}``, and a loss above its bound gives a warning.
"""
function coadjoint_landau_maxwell_state(basis::CoadjointFourierBasis2D{T},
        g_xy, F_perp, Ax_init, Ay_init, Ex_perp_init, Ey_perp_init;
        q::Real = -one(T), B0::Real = zero(T),
        drift::Tuple{Real, Real} = (zero(T), zero(T)),
        rmax::Integer = length(basis), rtol::Real = T(1e-10),
        rescale_mass::Bool = true,
        project_coulomb::Bool = true) where {T <: Union{Float32, Float64}}
    Ax = _init_maxwell_nd_field(basis, Ax_init, "Ax_init")
    Ay = _init_maxwell_nd_field(basis, Ay_init, "Ay_init")
    Ex_perp = _init_maxwell_nd_field(basis, Ex_perp_init, "Ex_perp_init")
    Ey_perp = _init_maxwell_nd_field(basis, Ey_perp_init, "Ey_perp_init")
    if project_coulomb
        _leray_project_nd_pair!(basis, (Ax, Ay), (Ex_perp, Ey_perp))
        (all(isfinite, Ax) && all(isfinite, Ay) &&
         all(isfinite, Ex_perp) && all(isfinite, Ey_perp)) ||
            throw(ArgumentError(
                "coadjoint_landau_maxwell_state: Coulomb-gauge Leray projection produced non-finite entries in $T"))
    end
    U, Λ, q_T, B0_T, losses = _landau_orbitals_2d(
        basis, g_xy, F_perp, q, B0, drift, rmax, rtol, rescale_mass,
        "coadjoint_landau_maxwell_state", (Ax, Ay))
    return CoadjointMaxwellState2D(
        basis, U, Λ, Ax, Ay, Ex_perp, Ey_perp; q = q_T, B0 = B0_T, losses)
end

# Peierls terms of the kinetic Hamiltonian with the potential (Ax, Ay), in the argument order of
# `_build_landau_hamiltonian_2d`. The decomposition is that of q A.
function _landau_peierls_2d(basis::CoadjointFourierBasis2D{T}, q::T, Ax::Matrix{T},
        Ay::Matrix{T}, caller::AbstractString) where {T <: Union{Float32, Float64}}
    qAx, qAy = q .* Ax, q .* Ay
    _check_kinetic_energy(basis.vx, qAx, caller)
    _check_kinetic_energy(basis.vy, qAy, caller)
    return (_peierls_decompose(basis, one(T), qAx, Val(1))...,
        _peierls_decompose(basis, one(T), qAy, Val(2))...)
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
    _check_maxwell_nd_shape(st, "coadjoint_maxwell_fields")
    basis = st.basis
    Nx, Ny = basis.Nx, basis.Ny
    n = Matrix{T}(undef, Nx, Ny)
    buf1 = Matrix{Complex{T}}(undef, Nx, Ny)
    ϕ_hat = Matrix{Complex{T}}(undef, Nx, Ny)
    plan_f2 = plan_fft!(buf1)
    plan_b2 = plan_ifft!(buf1)
    _maxwell_nd_density_poisson!(n, buf1, ϕ_hat, plan_f2, plan_b2, st)
    ϕ = real.(buf1)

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
    mul!(Ex_l_hat, plan_b2, Ex_l_hat)
    mul!(Ey_l_hat, plan_b2, Ey_l_hat)
    Ex = Matrix{T}(undef, Nx, Ny)
    Ey = Matrix{T}(undef, Nx, Ny)
    @inbounds for j in 1:Ny, i in 1:Nx

        Ex[i, j] = real(Ex_l_hat[i, j]) + st.Ex_perp[i, j]
        Ey[i, j] = real(Ey_l_hat[i, j]) + st.Ey_perp[i, j]
    end

    Ahx = Matrix{Complex{T}}(st.Ax)
    Ahy = Matrix{Complex{T}}(st.Ay)
    mul!(Ahx, plan_f2, Ahx)
    mul!(Ahy, plan_f2, Ahy)
    @inbounds for j in 1:Ny
        kyj = ky_d1[j]
        for i in 1:Nx
            s = kx_d1[i] * Ahy[i, j] - kyj * Ahx[i, j]
            Ahx[i, j] = Complex{T}(-imag(s), real(s))
        end
    end
    mul!(Ahx, plan_b2, Ahx)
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
    `energy_E_long = T(0.5) * q * hx * hy * sum((n - n_bar) * ϕ)` and transverse electric energy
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
    _check_maxwell_nd_shape(st, "coadjoint_maxwell_invariants")
    basis = st.basis
    U = st.U
    Λ = st.Λ
    q = st.q
    Nx, Ny, R = size(U)
    hxy = basis.hx * basis.hy
    invN = inv(T(Nx) * T(Ny))

    n = Matrix{T}(undef, Nx, Ny)
    buf1 = Matrix{Complex{T}}(undef, Nx, Ny)
    buf2 = Matrix{Complex{T}}(undef, Nx, Ny)
    buf3 = Matrix{Complex{T}}(undef, Nx, Ny)
    plan_f2 = plan_fft!(buf1)
    plan_b2 = plan_ifft!(buf1)

    _maxwell_nd_density_poisson!(n, buf1, buf2, plan_f2, plan_b2, st)

    mass = hxy * sum(n)
    n_bar = (mass / basis.Lx) / basis.Ly
    s_ep = zero(T)
    @inbounds for j in 1:Ny, i in 1:Nx

        s_ep += (n[i, j] - n_bar) * real(buf1[i, j])
    end
    energy_E_long = (T(0.5) * q) * hxy * s_ep

    # Exact Peierls gauge-covariant kinetic energies along x and y (reusing buf1 and buf2)
    G_xy = iszero(st.B0) ? Matrix{Complex{T}}(undef, 0, 0) :
           _build_landau_gauge_xy(T, basis.x, basis.y, first(basis.x_domain),
        first(basis.y_domain), q, st.B0, basis.hbar)
    energy_kinetic_x = _peierls_kinetic_energy!(buf1, buf2, st, G_xy, Val(1))
    energy_kinetic_y = _peierls_kinetic_energy!(buf1, buf2, st, G_xy, Val(2))

    # Field energies (energy_B includes Nyquist modes via full basis.k2)
    energy_E_perp = T(0.5) * hxy * (sum(abs2, st.Ex_perp) + sum(abs2, st.Ey_perp))
    @inbounds for j in 1:Ny, i in 1:Nx

        buf1[i, j] = Complex{T}(st.Ax[i, j])
        buf2[i, j] = Complex{T}(st.Ay[i, j])
    end
    mul!(buf1, plan_f2, buf1)
    mul!(buf2, plan_f2, buf2)
    eb_sum = zero(T)
    k2 = basis.k2
    @inbounds for j in 1:Ny, i in 1:Nx

        eb_sum += k2[i, j] * (abs2(buf1[i, j]) + abs2(buf2[i, j]))
    end
    energy_B = (T(0.5) * (hxy * invN)) * eb_sum
    energy = energy_kinetic_x + energy_kinetic_y + energy_E_long + energy_E_perp + energy_B

    div_A_error = _div_nd_hat_max!(buf3, (buf1, buf2), plan_b2, basis)
    @inbounds for j in 1:Ny, i in 1:Nx

        buf1[i, j] = Complex{T}(st.Ex_perp[i, j])
        buf2[i, j] = Complex{T}(st.Ey_perp[i, j])
    end
    mul!(buf1, plan_f2, buf1)
    mul!(buf2, plan_f2, buf2)
    div_E_perp_error = _div_nd_hat_max!(buf3, (buf1, buf2), plan_b2, basis)

    U_mat = reshape(U, Nx * Ny, R)
    G_ov = Matrix{Complex{T}}(adjoint(U_mat) * U_mat)
    purity_casimir, cubic_casimir = _casimirs_nd(Val(2), G_ov, Λ, basis.hbar)
    max_orthonormality_error = _max_gram_error(G_ov)

    return (; mass, energy_kinetic_x, energy_kinetic_y, energy_E_long, energy_E_perp,
        energy_B, energy, purity_casimir, cubic_casimir, div_A_error, div_E_perp_error,
        max_orthonormality_error)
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
type, workspace data type, grid size, domains, `hbar`, charge `q`, external magnetic field `B0`,
and rank), finiteness and non-`Bool` type of `τ`, finiteness of `method.tol` in `T = eltype(st)`,
finiteness of `st.U`, `st.Λ`, `st.Ax`, `st.Ay`, `st.Ex_perp`, `st.Ey_perp`, and non-negativity of
`st.Λ`. Throws `DimensionMismatch` if `st.Λ` has been resized and `ArgumentError` on all other
invalid inputs. A zero step (`τ == 0`) returns `st` unchanged; negative `τ` steps backward in
time.

Recomputes ``\omega_p^2 = q^2 \sum \Lambda / (L_x L_y)`` dynamically from `st.Λ` on each step,
uses the full `basis.k2` (including Nyquist modes) in ``\Phi_{\mathrm{EM}}``, and Leray-projects
the summed substep discrete continuity current ``(\Delta Q_x, \Delta Q_y)`` onto
``\nabla \cdot E_\perp = 0`` with the projection of the kinetic constructor, which keeps the
x-Nyquist mode of `Ex_perp` and the y-Nyquist mode of `Ey_perp` out of the currents; a state
without these modes and without the x-Nyquist mode of `Ax` and the y-Nyquist mode of `Ay` keeps
none of them.

With `B0 ≠ 0`, each Strang substep of length `τ_s` runs its x and y sweeps as
`max(1, ⌈2 |q B0| τ_s⌉)` cyclotron subcycles, so the cost of a step grows linearly with
`|q B0| τ`, without a bound (throwing `ErrorException` if the subcycle count exceeds `typemax(Int)`).

Every substep evaluates in plain `T` arithmetic without rescaling intermediate quantities and
without pre-step rollback backups: each phase is `θ = -(τ * value) / ħ` with the Yoshida weight
folded into `τ`, and ``\omega_p^2``, the Poisson product `q * G_hat`, the currents, FFTs and
density sums are plain `T` products. A step, state, or basis whose values approach `floatmin(T)`
or `floatmax(T)` can therefore underflow or overflow (with ``O(1)`` throws on ``\omega_p^2``,
Yoshida substep weight, or cyclotron subcycle overflow).
"""
function coadjoint_maxwell_step!(st::CoadjointMaxwellState2D{T},
        method::CoadjointMaxwellSplitting, ws::CoadjointMaxwellWorkspace,
        τ::Real) where {T <: Union{Float32, Float64}}
    return _coadjoint_maxwell_step_nd!(st, method, ws, τ)
end

function coadjoint_maxwell_step!(
        st::CoadjointMaxwellState2D, method::CoadjointMaxwellSplitting, τ::Real)
    return coadjoint_maxwell_step!(st, method, CoadjointMaxwellWorkspace(st), τ)
end
