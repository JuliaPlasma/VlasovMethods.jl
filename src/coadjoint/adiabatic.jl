function _validate_band_cutoff(m::Union{Nothing, Integer}, name::AbstractString,
        caller::AbstractString)
    m === nothing && return nothing
    !(m isa Bool) && m >= 0 || throw(ArgumentError(
        "$caller: $name must be nothing or a non-negative integer, got $m"))
    return Int(m)
end

@inline function _signed_fourier_mode_index(idx::Int, N::Int)
    k = idx - 1
    return k <= N ÷ 2 ? k : k - N
end

# `true` for `zonal = :zero`, `false` for `zonal = :adiabatic`.
function _validate_zonal(zonal::Symbol, caller::AbstractString)
    zonal === :adiabatic && return false
    zonal === :zero && return true
    throw(ArgumentError("$caller: zonal must be :adiabatic or :zero, got :$zonal"))
end

@doc raw"""
    coadjoint_adiabatic_electrons!(basis::CoadjointFourierBasis2D{T};
        C_Te::Real = one(T), zonal::Symbol = :adiabatic,
        mx_max::Union{Nothing, Integer} = nothing,
        my_max::Union{Nothing, Integer} = nothing)
    coadjoint_adiabatic_electrons!(basis::CoadjointFourierBasis3D{T};
        C_Te::Real = one(T), zonal::Symbol = :adiabatic,
        mx_max::Union{Nothing, Integer} = nothing,
        my_max::Union{Nothing, Integer} = nothing,
        mz_max::Union{Nothing, Integer} = nothing)

Replace the Fourier Green multiplier `basis.G_hat` in place with the quasineutral
adiabatic-electron closure ``\phi = q C_{Te} (n - \bar{n})``. The keyword `zonal` selects the
treatment of the zonal modes (``k_y = 0`` in 2D, ``k_y = k_z = 0`` in 3D):

  - `:adiabatic` (default): the zonal modes follow the closure, and the mean ``k = 0`` mode has
    the multiplier zero;
  - `:zero`: the multiplier of every zonal mode is zero as well, so ``\phi`` has no zonal
    component. This removes the electron response to the zonal density, as the modified adiabatic
    closure does, but it does not determine the zonal potential from the ion constraint of that
    closure, which no Fourier multiplier can express: the zonal potential, and with it any zonal
    flow, stays zero.

Any other `Symbol` throws an `ArgumentError`.

Every distribution, workspace and Vlasov–Maxwell state on `basis` reads `basis.G_hat`, so the
closure applies to all of them. Use a separate basis for a Poisson or Vlasov–Maxwell run.

Optional non-negative integer cutoffs `mx_max`, `my_max`, and `mz_max` apply a symmetric
Hamiltonian low-pass filter on `basis.G_hat` (`|m_d| ≤ m_max`) to suppress high-``k``
Bohm–Strang parametric resonances (``\hbar |\mathbf{k}_{\max}|^2 \Delta t / 2 \lesssim 1``)
while preserving full velocity-space resolution. Nyquist modes remain zeroed.

The resulting coadjoint dynamics stays strictly Hamiltonian with potential energy
``\mathcal{E}_{\mathrm{pot}} = \frac{1}{2} q \int (n - \bar{n})\,\phi\,d\mathbf{x}`` and
exact mass, orthonormality, and Casimir conservation under [`coadjoint_step!`](@ref).
"""
function coadjoint_adiabatic_electrons!(basis::CoadjointFourierBasis2D{T};
        C_Te::Real = one(T), zonal::Symbol = :adiabatic,
        mx_max::Union{Nothing, Integer} = nothing,
        my_max::Union{Nothing, Integer} = nothing) where {T <: Union{Float32, Float64}}
    zero_zonal = _validate_zonal(zonal, "coadjoint_adiabatic_electrons!")
    !(C_Te isa Bool) || throw(ArgumentError(
        "coadjoint_adiabatic_electrons!: C_Te must be a real number, not Bool"))
    cT = convert(T, C_Te)
    isfinite(cT) && cT > zero(T) || throw(ArgumentError(
        "coadjoint_adiabatic_electrons!: C_Te must be finite and positive in $T, got $C_Te"))
    mxm = _validate_band_cutoff(mx_max, "mx_max", "coadjoint_adiabatic_electrons!")
    mym = _validate_band_cutoff(my_max, "my_max", "coadjoint_adiabatic_electrons!")

    Nx, Ny = basis.Nx, basis.Ny
    nyq_x, nyq_y = Nx ÷ 2 + 1, Ny ÷ 2 + 1
    G_hat = basis.G_hat
    @inbounds for j in 1:Ny
        is_nyq_y = j == nyq_y
        my = abs(_signed_fourier_mode_index(j, Ny))
        ok_y = !is_nyq_y && (mym === nothing || my <= mym)
        for i in 1:Nx
            is_nyq_x = i == nyq_x
            is_zero = zero_zonal ? (j == 1) : (i == 1 && j == 1)
            mx = abs(_signed_fourier_mode_index(i, Nx))
            ok_x = !is_nyq_x && (mxm === nothing || mx <= mxm)
            G_hat[i, j] = (!is_zero && ok_x && ok_y) ? cT : zero(T)
        end
    end
    return basis
end

function coadjoint_adiabatic_electrons!(basis::CoadjointFourierBasis3D{T};
        C_Te::Real = one(T), zonal::Symbol = :adiabatic,
        mx_max::Union{Nothing, Integer} = nothing,
        my_max::Union{Nothing, Integer} = nothing,
        mz_max::Union{Nothing, Integer} = nothing) where {T <: Union{Float32, Float64}}
    zero_zonal = _validate_zonal(zonal, "coadjoint_adiabatic_electrons!")
    !(C_Te isa Bool) || throw(ArgumentError(
        "coadjoint_adiabatic_electrons!: C_Te must be a real number, not Bool"))
    cT = convert(T, C_Te)
    isfinite(cT) && cT > zero(T) || throw(ArgumentError(
        "coadjoint_adiabatic_electrons!: C_Te must be finite and positive in $T, got $C_Te"))
    mxm = _validate_band_cutoff(mx_max, "mx_max", "coadjoint_adiabatic_electrons!")
    mym = _validate_band_cutoff(my_max, "my_max", "coadjoint_adiabatic_electrons!")
    mzm = _validate_band_cutoff(mz_max, "mz_max", "coadjoint_adiabatic_electrons!")

    Nx, Ny, Nz = basis.Nx, basis.Ny, basis.Nz
    nyq_x, nyq_y, nyq_z = Nx ÷ 2 + 1, Ny ÷ 2 + 1, Nz ÷ 2 + 1
    G_hat = basis.G_hat
    @inbounds for l in 1:Nz
        is_nyq_z = l == nyq_z
        mz = abs(_signed_fourier_mode_index(l, Nz))
        ok_z = !is_nyq_z && (mzm === nothing || mz <= mzm)
        for j in 1:Ny
            is_nyq_y = j == nyq_y
            my = abs(_signed_fourier_mode_index(j, Ny))
            ok_yz = ok_z && !is_nyq_y && (mym === nothing || my <= mym)
            for i in 1:Nx
                is_nyq_x = i == nyq_x
                is_zero = zero_zonal ? (j == 1 && l == 1) : (i == 1 && j == 1 && l == 1)
                mx = abs(_signed_fourier_mode_index(i, Nx))
                ok_x = !is_nyq_x && (mxm === nothing || mx <= mxm)
                G_hat[i, j, l] = (!is_zero && ok_x && ok_yz) ? cT : zero(T)
            end
        end
    end
    return basis
end

@inline function _wrap_unit_angle(λ::ComplexF64)
    twopi = 2.0 * Float64(π)
    θ = mod(angle(λ), twopi)
    return θ >= twopi - 1e-12 ? 0.0 : θ
end

# Signed Dirac flux quantum number q B0 Lx Ly / (2π ħ), evaluated in Float64 and rounded to the
# integer that _validate_magnetic_field_2d has verified in T.
function _guiding_center_flux_number(q::T, B0::T, Lx::T, Ly::T,
        hbar::T) where {T <: Union{Float32, Float64}}
    return round(Int,
        (Float64(q) * Float64(B0) * Float64(Lx) * Float64(Ly)) /
        (2.0 * Float64(π) * Float64(hbar)))
end

# Build the exact discrete guiding-center joint eigenbasis of (H_mag, W_Rx = exp(i k0 R_x))
# in Landau-y gauge on the periodic 2D magnetic torus, where R_x = x + wrap(v_y - q B0 x)/(q B0).
# Computed in Float64 for numerical accuracy of degenerate Landau-shell Schur factorisations,
# then converted to precision T.
function _build_guiding_center_basis_2d(Nx::Int, Ny::Int, ax::T, ay::T, Lx::T, Ly::T,
        hbar::T, q::T, B0::T) where {T <: Union{Float32, Float64}}
    Nxy = Nx * Ny
    ax64 = Float64(ax)
    ay64 = Float64(ay)
    Lx64 = Float64(Lx)
    Ly64 = Float64(Ly)
    hx64 = Lx64 / Nx
    hy64 = Ly64 / Ny
    x64 = Float64[ax64 + (i - 1) * hx64 for i in 1:Nx]
    y64 = Float64[ay64 + (j - 1) * hy64 for j in 1:Ny]
    hbar64 = Float64(hbar)
    kx64, _ = _fourier_wavenumbers(Float64, Nx, Lx64)
    ky64, _ = _fourier_wavenumbers(Float64, Ny, Ly64)
    vx64 = hbar64 .* kx64
    vy64 = hbar64 .* ky64
    # Snap q * B0 to the exact validated integer Dirac flux in Float64 so Float32 rounding in
    # Lx, Ly, and hbar never splits degenerate magnetic Landau shells.
    n_phi = _guiding_center_flux_number(q, B0, Lx, Ly, hbar)
    qB0 = n_phi * (2.0 * Float64(π) * hbar64) / (Lx64 * Ly64)
    k0 = 2.0 * Float64(π) / Lx64
    Vmax_y = (Float64(π) * hbar64) / hy64

    H_mag = _build_landau_hamiltonian_2d(
        Float64, x64, y64, ax64, ay64, hx64, hy64, vx64, vy64,
        hbar64, 1.0, qB0, 0.0, 0.0)

    W_Rx = zeros(ComplexF64, Nxy, Nxy)
    buf_y = zeros(ComplexF64, Ny)
    pfy = plan_fft!(buf_y)
    pby = plan_ifft!(buf_y)
    @inbounds for j0 in 1:Ny, i0 in 1:Nx

        col = (j0 - 1) * Nx + i0
        fill!(buf_y, zero(ComplexF64))
        buf_y[j0] = one(ComplexF64)
        mul!(buf_y, pfy, buf_y)
        xi = x64[i0] - ax64
        for j in 1:Ny
            vy_kin = _wrap_brillouin(vy64[j] - qB0 * xi, Vmax_y)
            Rx_val = xi + vy_kin / qB0
            buf_y[j] *= cis(k0 * Rx_val)
        end
        mul!(buf_y, pby, buf_y)
        for j in 1:Ny
            W_Rx[(j - 1) * Nx + i0, col] = buf_y[j]
        end
    end

    evH = eigen(Hermitian(H_mag))
    E_raw = Vector{Float64}(evH.values)
    V_raw = Matrix{ComplexF64}(evH.vectors)

    V_joint = Matrix{ComplexF64}(undef, Nxy, Nxy)
    E_joint = Vector{Float64}(undef, Nxy)
    Rx_joint = Vector{Float64}(undef, Nxy)

    base_shell_tol = 1e-6 * max(1.0, abs(qB0) * hbar64)
    idx = 1
    while idx <= Nxy
        shell_tol = max(base_shell_tol, 1e-6 * abs(E_raw[idx]))
        jend = idx
        while jend < Nxy && abs(E_raw[jend + 1] - E_raw[idx]) <= shell_tol
            jend += 1
        end
        cols = idx:jend
        Vs = V_raw[:, cols]
        if length(cols) == 1
            V_joint[:, idx] .= Vs[:, 1]
            E_joint[idx] = E_raw[idx]
            λw = dot(Vs[:, 1], W_Rx * Vs[:, 1])
            Rx_joint[idx] = ax64 + _wrap_unit_angle(λw) / k0
        else
            Ws = Vs' * (W_Rx * Vs)
            S_fac = schur(Ws)
            V_sub = Vs * S_fac.Z
            for (k, c) in enumerate(cols)
                V_joint[:, c] .= V_sub[:, k]
                E_joint[c] = real(dot(V_sub[:, k], H_mag * V_sub[:, k]))
                Rx_joint[c] = ax64 + _wrap_unit_angle(S_fac.values[k]) / k0
            end
        end
        idx = jend + 1
    end

    return V_joint, E_joint, Rx_joint
end

function _validate_guiding_center_args(::Type{T}, Lx::T, Ly::T, hbar::T,
        N_tot::Int, Ny::Int, q::Real, B0::Real, mass_fraction::Real, rmax::Integer,
        caller::AbstractString) where {T <: Union{Float32, Float64}}
    !(rmax isa Bool) && 1 <= rmax <= N_tot || throw(ArgumentError(
        "$caller: rmax = $rmax must be an integer in 1:$N_tot"))
    !(mass_fraction isa Bool) || throw(ArgumentError(
        "$caller: mass_fraction must be a real number in (0, 1], got Bool $mass_fraction"))
    mf = convert(Float64, mass_fraction)
    isfinite(mf) && 0.0 < mf <= 1.0 || throw(ArgumentError(
        "$caller: mass_fraction must be finite and in (0, 1], got $mass_fraction"))
    q_T = _validate_charge_2d(T, q, caller)
    B0_T = _validate_magnetic_field_2d(T, Lx, Ly, hbar, q_T, B0, caller)
    !iszero(B0_T) || throw(ArgumentError(
        "$caller: requires nonzero external magnetic field B0, got $B0"))
    # The guiding-center unitary wraps with v_y, whose zone spans Lx Ny / N_Φ in R_x, so it
    # commutes with the magnetic Hamiltonian only when N_Φ divides Ny. The N_Φ columns that it
    # then splits the basis into each need one of the rmax modes.
    n_phi = abs(_guiding_center_flux_number(q_T, B0_T, Lx, Ly, hbar))
    Ny % n_phi == 0 || throw(ArgumentError(
        "$caller: the flux quantum number N_Φ = $n_phi must divide Ny = $Ny"))
    rmax >= n_phi || throw(ArgumentError(
        "$caller: rmax = $rmax must be at least the number of guiding-center columns N_Φ = $n_phi"))
    return q_T, B0_T, mf, Int(rmax)
end

function _cluster_guiding_centers(Rx_joint::Vector{Float64}, ax64::Float64, Lx64::Float64)
    Nxy = length(Rx_joint)
    k0 = 2.0 * Float64(π) / Lx64
    angles = Float64[mod(k0 * (Rx_joint[α] - ax64), 2.0 * Float64(π)) for α in 1:Nxy]
    used = falses(Nxy)
    clusters = Vector{Vector{Int}}()
    for α in 1:Nxy
        used[α] && continue
        cl = Int[]
        a0 = angles[α]
        for β in α:Nxy
            used[β] && continue
            da = abs(mod(angles[β] - a0 + Float64(π), 2.0 * Float64(π)) - Float64(π))
            if da < 1e-4
                push!(cl, β)
                used[β] = true
            end
        end
        push!(clusters, cl)
    end
    return clusters
end

function _eval_positive_profile(f, rx::Float64, name::AbstractString,
        caller::AbstractString; allow_zero::Bool = false)
    raw = f(rx)
    raw isa Real || throw(ArgumentError(
        "$caller: $name must return a real number, got $(typeof(raw)) $raw"))
    val = Float64(raw)
    if allow_zero
        isfinite(val) && val >= 0.0 || throw(ArgumentError(
            "$caller: $name must be finite and non-negative, got $raw at R_x = $rx"))
    else
        isfinite(val) && val > 0.0 || throw(ArgumentError(
            "$caller: $name must be finite and positive, got $raw at R_x = $rx"))
    end
    return val
end

@doc raw"""
    coadjoint_guiding_center_distribution(basis::CoadjointFourierBasis2D{T}, n_rx, T_rx;
        q = one(T), B0 = one(T), mass_fraction = T(0.995),
        rmax = length(basis), normalize_density = true)
    coadjoint_guiding_center_distribution(basis::CoadjointFourierBasis3D{T}, n_rx, T_rx;
        q = one(T), B0 = one(T), T_par_rx = T_rx, mass_fraction = T(0.995),
        rmax = length(basis), normalize_density = true)

Construct a positive stationary guiding-center Maxwellian equilibrium on the periodic magnetic
torus for nonzero uniform ``\mathbf{B}_0 = B_0 \hat{\mathbf{z}}``:

```math
f_0(\mathbf{x}, \mathbf{v}) =
\frac{n(R_x)}{2\pi T_\perp(R_x)\sqrt{2\pi T_\parallel(R_x)}}
\exp\!\left(-\frac{v_\perp^2}{2 T_\perp(R_x)} - \frac{v_z^2}{2 T_\parallel(R_x)}\right),
\qquad R_x = x + \frac{v_y}{q B_0},
```

(or its 2D2V analogue without ``v_z``). Uses the joint unitary eigenbasis of the discrete
2D magnetic Hamiltonian ``\hat{H}_{\mathrm{mag}}`` and discrete guiding-center unitary
``\hat{W}_{R_x} = \exp(i (2\pi / L_x) \hat{R}_x)``, which commute to machine precision when
the Dirac flux quantum ``N_\Phi = |q B_0| L_x L_y / (2\pi \hbar)`` divides `Ny`; otherwise the
function throws an `ArgumentError`. The basis is a dense Float64 eigendecomposition of the
``N_x N_y \times N_x N_y`` magnetic Hamiltonian, with cost ``O((N_x N_y)^3)`` in time and
``O((N_x N_y)^2)`` in memory.

The discrete ``R_x`` takes the ``N_\Phi`` values ``a_x + c L_x / N_\Phi``,
``c = 0, \dots, N_\Phi - 1``, so `n_rx`, `T_rx` and `T_par_rx` are sampled at these points,
and the density varies in ``x`` on the scale ``L_x / N_\Phi`` even for a uniform `n_rx`.

``f_0`` depends only on the magnetic energy and ``R_x``, so the magnetic kinetic flow leaves it
invariant. Under [`coadjoint_step!`](@ref), its density has no ``k_y \neq 0`` mode, so with
`coadjoint_adiabatic_electrons!(basis; zonal = :zero)` the potential vanishes and the state is
stationary up to the second-order splitting error of the magnetic substep. A closure
that gives the density ripple in ``x`` a potential, such as `zonal = :adiabatic`, moves it.

The charge `q` defaults to `+one(T)`, unlike the other state constructors, whose default is
`-one(T)`: the kinetic species of an adiabatic-electron model is the ions.

Modes are truncated per guiding-center column up to `mass_fraction ∈ (0, 1]`, and each column
keeps at most `rmax ÷ N_Φ` modes, so hotter columns with lower peak phase-space density are never
selectively clipped relative to colder columns. `rmax` must be at least ``N_\Phi``. When
`normalize_density = true`, each guiding-center column is renormalised to match its target mass
``n(R_x) |\Omega| / N_\Phi``.

In the field `losses` of the state (see [`CoadjointOrbitDistribution`](@ref)), `rank` is the share
of the weights that the truncation drops before the renormalisation, and `outside` comes from the
Maxwellians of the columns on the velocity lattice. The default `mass_fraction` drops at most
`5e-3` and gives no warning for `rank`, unless `rmax` cuts a column further.
"""
function coadjoint_guiding_center_distribution(basis::CoadjointFourierBasis2D{T},
        n_rx, T_rx; q::Real = one(T), B0::Real = one(T),
        mass_fraction::Real = T(0.995), rmax::Integer = length(basis),
        normalize_density::Bool = true) where {T <: Union{Float32, Float64}}
    caller = "coadjoint_guiding_center_distribution"
    N_tot = length(basis)
    q_T, B0_T, mf, rmax_int = _validate_guiding_center_args(
        T, basis.Lx, basis.Ly, basis.hbar, N_tot,
        basis.Ny, q, B0, mass_fraction, rmax, caller)

    Nx, Ny = basis.Nx, basis.Ny
    ax = first(basis.x_domain)
    ay = first(basis.y_domain)
    V_xy, E_xy, Rx_xy = _build_guiding_center_basis_2d(
        Nx, Ny, ax, ay, basis.Lx, basis.Ly, basis.hbar, q_T, B0_T)

    planck2 = (2.0 * Float64(π) * Float64(basis.hbar))^2
    W_raw = Vector{Float64}(undef, N_tot)
    n_vals = Vector{Float64}(undef, N_tot)
    T_vals = Vector{Float64}(undef, N_tot)
    for α in 1:N_tot
        rx = Rx_xy[α]
        n_loc = _eval_positive_profile(n_rx, rx, "n_rx", caller; allow_zero = true)
        T_loc = _eval_positive_profile(T_rx, rx, "T_rx", caller; allow_zero = false)
        n_vals[α] = n_loc
        T_vals[α] = T_loc
        W_raw[α] = (planck2 * n_loc / (2.0 * Float64(π) * T_loc)) * exp(-E_xy[α] / T_loc)
    end

    clusters = _cluster_guiding_centers(Rx_xy, Float64(ax), Float64(basis.Lx))
    lattice = _lattice_losses(
        T, (α, v) -> n_vals[α] / T_vals[α] * exp(-(v[1]^2 + v[2]^2) / (2 * T_vals[α])),
        first.(clusters), (basis.vx, basis.vy), _velocity_periods(basis))
    total_raw = sum(W_raw)
    kept_raw = zero(total_raw)

    if iszero(total_raw)
        return CoadjointOrbitDistribution2D(
            basis, _canonical_unit_orbital_2d(basis), zeros(T, 1); q = q_T, B0 = B0_T,
            losses = _report_losses(T, caller, kept_raw, total_raw, lattice))
    end

    area = Float64(basis.Lx) * Float64(basis.Ly)
    selected = Tuple{Float64, Int}[]

    for cl in clusters
        col_pairs = Tuple{Float64, Int}[]
        for α in cl
            w = W_raw[α]
            w > 0.0 && push!(col_pairs, (w, α))
        end
        isempty(col_pairs) && continue
        sort!(col_pairs; by = p -> (-p[1], p[2]))
        col_tot = sum(first, col_pairs)
        acc = zero(col_tot)
        n_keep = length(col_pairs)
        for (idx, p) in enumerate(col_pairs)
            acc += p[1]
            if acc / col_tot >= mf
                n_keep = idx
                break
            end
        end
        per_col_cap = max(1, div(rmax_int * length(cl), N_tot))
        n_keep = min(n_keep, per_col_cap)
        kept = col_pairs[1:n_keep]
        kept_raw += sum(first, kept)
        if normalize_density
            target_mass = n_vals[cl[1]] * area * (length(cl) / N_tot)
            col_scale = target_mass / sum(first, kept)
            for (w, α) in kept
                push!(selected, (w * col_scale, α))
            end
        else
            append!(selected, kept)
        end
    end

    losses = _report_losses(T, caller, kept_raw, total_raw, lattice)
    isempty(selected) && return CoadjointOrbitDistribution2D(
        basis, _canonical_unit_orbital_2d(basis), zeros(T, 1); q = q_T, B0 = B0_T, losses)
    sort!(selected; by = p -> (-p[1], p[2]))
    R = min(rmax_int, length(selected))

    U_sel = Array{Complex{T}, 3}(undef, Nx, Ny, R)
    Λ_sel = Vector{T}(undef, R)
    @inbounds for c in 1:R
        w, α = selected[c]
        Λ_sel[c] = convert(T, w)
        for j in 1:Ny
            row_off = (j - 1) * Nx
            for i in 1:Nx
                U_sel[i, j, c] = convert(Complex{T}, V_xy[row_off + i, α])
            end
        end
    end
    return CoadjointOrbitDistribution2D(basis, U_sel, Λ_sel; q = q_T, B0 = B0_T, losses)
end

function coadjoint_guiding_center_distribution(basis::CoadjointFourierBasis3D{T},
        n_rx, T_rx; q::Real = one(T), B0::Real = one(T), T_par_rx = T_rx,
        mass_fraction::Real = T(0.995), rmax::Integer = length(basis),
        normalize_density::Bool = true) where {T <: Union{Float32, Float64}}
    caller = "coadjoint_guiding_center_distribution"
    N_tot = length(basis)
    q_T, B0_T, mf, rmax_int = _validate_guiding_center_args(
        T, basis.Lx, basis.Ly, basis.hbar, N_tot,
        basis.Ny, q, B0, mass_fraction, rmax, caller)

    Nx, Ny, Nz = basis.Nx, basis.Ny, basis.Nz
    Nxy = Nx * Ny
    ax = first(basis.x_domain)
    ay = first(basis.y_domain)
    V_xy, E_xy, Rx_xy = _build_guiding_center_basis_2d(
        Nx, Ny, ax, ay, basis.Lx, basis.Ly, basis.hbar, q_T, B0_T)

    planck2 = (2.0 * Float64(π) * Float64(basis.hbar))^2
    z_fac = Float64(basis.Lz) * Float64(basis.hvz)
    Tz64 = Float64.(basis.Tz)
    W_raw = Matrix{Float64}(undef, Nxy, Nz)
    n_vals = Vector{Float64}(undef, Nxy)
    Tp_vals = Vector{Float64}(undef, Nxy)
    Tz_vals = Vector{Float64}(undef, Nxy)
    for α in 1:Nxy
        rx = Rx_xy[α]
        n_loc = _eval_positive_profile(n_rx, rx, "n_rx", caller; allow_zero = true)
        Tp_loc = _eval_positive_profile(T_rx, rx, "T_rx", caller; allow_zero = false)
        Tz_loc = _eval_positive_profile(
            T_par_rx, rx, "T_par_rx", caller; allow_zero = false)
        n_vals[α] = n_loc
        Tp_vals[α] = Tp_loc
        Tz_vals[α] = Tz_loc
        pref = planck2 * z_fac * n_loc /
               ((2.0 * Float64(π) * Tp_loc) * sqrt(2.0 * Float64(π) * Tz_loc))
        e_perp = E_xy[α]
        inv_Tp = inv(Tp_loc)
        inv_Tz = inv(Tz_loc)
        @inbounds for m in 1:Nz
            W_raw[α, m] = pref * exp(-(e_perp * inv_Tp + Tz64[m] * inv_Tz))
        end
    end

    clusters = _cluster_guiding_centers(Rx_xy, Float64(ax), Float64(basis.Lx))
    lattice = _lattice_losses(
        T, (α, v) -> n_vals[α] / (Tp_vals[α] * sqrt(Tz_vals[α])) *
                     exp(-(v[1]^2 + v[2]^2) / (2 * Tp_vals[α]) - v[3]^2 / (2 * Tz_vals[α])),
        first.(clusters), (basis.vx, basis.vy, basis.vz), _velocity_periods(basis))
    total_raw = sum(W_raw)
    kept_raw = zero(total_raw)

    if iszero(total_raw)
        return CoadjointOrbitDistribution3D(
            basis, _canonical_unit_orbital_3d(basis), zeros(T, 1); q = q_T, B0 = B0_T,
            losses = _report_losses(T, caller, kept_raw, total_raw, lattice))
    end

    vol = Float64(basis.Lx) * Float64(basis.Ly) * Float64(basis.Lz)
    selected = Tuple{Float64, Int, Int}[]

    for cl in clusters
        col_pairs = Tuple{Float64, Int, Int}[]
        for m in 1:Nz, α in cl

            w = W_raw[α, m]
            w > 0.0 && push!(col_pairs, (w, α, m))
        end
        isempty(col_pairs) && continue
        sort!(col_pairs; by = p -> (-p[1], p[2], p[3]))
        col_tot = sum(first, col_pairs)
        acc = zero(col_tot)
        n_keep = length(col_pairs)
        for (idx, p) in enumerate(col_pairs)
            acc += p[1]
            if acc / col_tot >= mf
                n_keep = idx
                break
            end
        end
        per_col_cap = max(1, div(rmax_int * length(cl), Nxy))
        n_keep = min(n_keep, per_col_cap)
        kept = col_pairs[1:n_keep]
        kept_raw += sum(first, kept)
        if normalize_density
            target_mass = n_vals[cl[1]] * vol * (length(cl) / Nxy)
            col_scale = target_mass / sum(first, kept)
            for (w, α, m) in kept
                push!(selected, (w * col_scale, α, m))
            end
        else
            append!(selected, kept)
        end
    end

    losses = _report_losses(T, caller, kept_raw, total_raw, lattice)
    isempty(selected) && return CoadjointOrbitDistribution3D(
        basis, _canonical_unit_orbital_3d(basis), zeros(T, 1); q = q_T, B0 = B0_T, losses)
    sort!(selected; by = p -> (-p[1], p[2], p[3]))
    R = min(rmax_int, length(selected))

    inv_sqrt_Nz = inv(sqrt(Float64(Nz)))
    cz = Matrix{ComplexF64}(undef, Nz, Nz)
    @inbounds for m in 1:Nz, l in 1:Nz

        cz[l, m] = cispi(2.0 * mod((l - 1) * (m - 1), Nz) / Nz) * inv_sqrt_Nz
    end

    U_sel = Array{Complex{T}, 4}(undef, Nx, Ny, Nz, R)
    Λ_sel = Vector{T}(undef, R)
    @inbounds for c in 1:R
        w, α, m = selected[c]
        Λ_sel[c] = convert(T, w)
        for l in 1:Nz
            cz_lm = cz[l, m]
            for j in 1:Ny
                row_off = (j - 1) * Nx
                for i in 1:Nx
                    U_sel[i, j, l, c] = convert(Complex{T}, V_xy[row_off + i, α] * cz_lm)
                end
            end
        end
    end
    return CoadjointOrbitDistribution3D(basis, U_sel, Λ_sel; q = q_T, B0 = B0_T, losses)
end

function _seed_density_qr_svd!(U_mat::AbstractMatrix{Complex{T}}, Λ::Vector{T},
        sg::Vector{T}, tol_val::Float64) where {T <: Union{Float32, Float64}}
    N_tot, R = size(U_mat)
    A = Matrix{Complex{T}}(undef, N_tot, R)
    @inbounds for a in 1:R
        sw = sqrt(max(Λ[a], zero(T)))
        for k in 1:N_tot
            A[k, a] = U_mat[k, a] * (sg[k] * sw)
        end
    end
    F_qr = qr!(A)
    F_svd = svd!(Matrix{ComplexF64}(F_qr.R))
    fill!(U_mat, zero(Complex{T}))
    @inbounds for b in 1:R, a in 1:R

        U_mat[a, b] = convert(Complex{T}, F_svd.U[a, b])
    end
    lmul!(F_qr.Q, U_mat)
    @inbounds for a in 1:R
        v = F_svd.S[a]^2
        Λ[a] = v > tol_val ? convert(T, v) : zero(T)
    end
    return nothing
end

function _validate_seed_tol(tol::Real, caller::AbstractString)
    !(tol isa Bool) || throw(ArgumentError(
        "$caller: tol must be a non-negative real number, got Bool $tol"))
    t64 = Float64(tol)
    isfinite(t64) && t64 >= 0.0 || throw(ArgumentError(
        "$caller: tol must be finite and non-negative, got $tol"))
    return t64
end

@doc raw"""
    coadjoint_seed_density!(d::CoadjointOrbitDistribution2D{T}, g; tol = zero(T))
    coadjoint_seed_density!(d::CoadjointOrbitDistribution3D{T}, g; tol = zero(T))

Apply a positive spatial density modulation ``\hat{\rho}' = \sqrt{g}\,\hat{\rho}\,\sqrt{g}``
in place via the thin QR factorisation of
``A = \operatorname{Diag}(\sqrt{g})\,U\,\operatorname{Diag}(\sqrt{\Lambda})`` followed by the
exact ``R \times R`` SVD of its upper-triangular factor, updating `d.U` and `d.Λ` while
preserving exact orthonormality ``U^\dagger U = I`` and non-negativity ``\Lambda \ge 0``
without squaring the condition number. A new weight at or below the non-negative `tol` is set
to zero.

`g` may be a real array of size `(Nx, Ny)` (2D) or `(Nx, Ny, Nz)` (3D) (throwing `ArgumentError`
if `eltype(g) === Bool`, including `BitArray`, or if any entry is non-real, non-finite, or
negative), or a callable `g(x, y)` / `g(x, y, z)` returning finite non-negative real values.
Unlike a unitary phase kick, pure density seeding imparts zero initial velocity kick so
high-frequency cyclotron/Bernstein waves are not artificially excited at ``t = 0``.
"""
function coadjoint_seed_density!(d::CoadjointOrbitDistribution2D{T}, g;
        tol::Real = zero(T)) where {T <: Union{Float32, Float64}}
    caller = "coadjoint_seed_density!"
    _check_distribution_2d_shape(d, caller)
    tol_val = _validate_seed_tol(tol, caller)
    basis = d.basis
    Nx, Ny, R = size(d.U)
    N_tot = Nx * Ny
    sg = Vector{T}(undef, N_tot)
    if g isa AbstractArray
        Base.require_one_based_indexing(g)
        size(g) == (Nx, Ny) || throw(DimensionMismatch(
            "$caller: modulation array size $(size(g)) does not match grid size ($Nx, $Ny)"))
        eltype(g) !== Bool || throw(ArgumentError(
            "$caller: modulation entries must be real numbers, got Bool"))
        idx = 0
        @inbounds for j in 1:Ny, i in 1:Nx

            idx += 1
            raw = g[i, j]
            raw isa Real || throw(ArgumentError(
                "$caller: modulation entries must be real numbers, got $(typeof(raw))"))
            gv = convert(T, raw)
            isfinite(gv) && gv >= zero(T) || throw(ArgumentError(
                "$caller: modulation must be finite and non-negative, got $raw at ($i, $j)"))
            sg[idx] = sqrt(gv)
        end
    else
        idx = 0
        @inbounds for j in 1:Ny
            yj = basis.y[j]
            for i in 1:Nx
                idx += 1
                raw = g(basis.x[i], yj)
                raw isa Real || throw(ArgumentError(
                    "$caller: modulation callable must return a real number, got $(typeof(raw))"))
                gv = convert(T, raw)
                isfinite(gv) && gv >= zero(T) || throw(ArgumentError(
                    "$caller: modulation must be finite and non-negative, got $raw at ($(basis.x[i]), $yj)"))
                sg[idx] = sqrt(gv)
            end
        end
    end
    _seed_density_qr_svd!(reshape(d.U, N_tot, R), d.Λ, sg, tol_val)
    return d
end

function coadjoint_seed_density!(d::CoadjointOrbitDistribution3D{T}, g;
        tol::Real = zero(T)) where {T <: Union{Float32, Float64}}
    caller = "coadjoint_seed_density!"
    _check_distribution_3d_shape(d, caller)
    tol_val = _validate_seed_tol(tol, caller)
    basis = d.basis
    Nx, Ny, Nz, R = size(d.U)
    N_tot = Nx * Ny * Nz
    sg = Vector{T}(undef, N_tot)
    if g isa AbstractArray
        Base.require_one_based_indexing(g)
        size(g) == (Nx, Ny, Nz) || throw(DimensionMismatch(
            "$caller: modulation array size $(size(g)) does not match grid size ($Nx, $Ny, $Nz)"))
        eltype(g) !== Bool || throw(ArgumentError(
            "$caller: modulation entries must be real numbers, got Bool"))
        idx = 0
        @inbounds for l in 1:Nz, j in 1:Ny, i in 1:Nx
            idx += 1
            raw = g[i, j, l]
            raw isa Real || throw(ArgumentError(
                "$caller: modulation entries must be real numbers, got $(typeof(raw))"))
            gv = convert(T, raw)
            isfinite(gv) && gv >= zero(T) || throw(ArgumentError(
                "$caller: modulation must be finite and non-negative, got $raw at ($i, $j, $l)"))
            sg[idx] = sqrt(gv)
        end
    else
        idx = 0
        @inbounds for l in 1:Nz
            zl = basis.z[l]
            for j in 1:Ny
                yj = basis.y[j]
                for i in 1:Nx
                    idx += 1
                    raw = g(basis.x[i], yj, zl)
                    raw isa Real || throw(ArgumentError(
                        "$caller: modulation callable must return a real number, got $(typeof(raw))"))
                    gv = convert(T, raw)
                    isfinite(gv) && gv >= zero(T) || throw(ArgumentError(
                        "$caller: modulation must be finite and non-negative, got $raw at ($(basis.x[i]), $yj, $zl)"))
                    sg[idx] = sqrt(gv)
                end
            end
        end
    end
    _seed_density_qr_svd!(reshape(d.U, N_tot, R), d.Λ, sg, tol_val)
    return d
end
