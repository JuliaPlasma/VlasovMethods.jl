@doc raw"""
    coadjoint_magnetic_hbar(Lx::Real, Ly::Real, B0::Real, V_eff::Real, rank::Integer; q::Real = -1)

Return a semiclassical parameter ``\hbar > 0`` near the target value
``\sqrt{L_x L_y} \, V_{\mathrm{eff}} / (\pi \sqrt{\mathrm{rank}})`` that satisfies the periodic
2D Dirac flux quantisation condition

```math
N_\Phi = \frac{q B_0 L_x L_y}{2 \pi \hbar} \in \mathbb{Z} \setminus \{0\}
```

whenever `B0 ≠ 0`. When `B0 == 0`, returns the unquantised target value
``\sqrt{L_x L_y} \, V_{\mathrm{eff}} / (\pi \sqrt{\mathrm{rank}})``.

`rank` is the number of orbitals of a 2D2V state, or of the perpendicular part of a 3D3V state.
Because a 3D3V state selects pairs of perpendicular orbitals and `z` modes by joint weight or
singular value, its total rank is not in general a product of the perpendicular count and the
number of `z` modes. At the target value,
`rank` orbitals fill the phase-space volume ``\mathrm{rank} \, (2 \pi \hbar)^2`` of the box and the
velocities ``|v_x|, |v_y| \le V_{\mathrm{eff}}``, which is ``L_x L_y (2 V_{\mathrm{eff}})^2``.

Evaluates in `T = float(promote_type(typeof(Lx), typeof(Ly), typeof(B0), typeof(V_eff),
typeof(q)))`. Throws `ArgumentError` on `Bool` inputs,
non-finite or non-positive `Lx`, `Ly`, or `V_eff`, `rank < 1`, non-finite `B0`, zero or
non-finite `q`, a flux quantum number ``N_\Phi`` with ``16 \, \mathrm{eps}(T) \, N_\Phi \ge 1/4``,
which the constructors cannot verify in `T`, or a resulting `hbar` that overflows or falls below
`floatmin(T)`, the smallest `hbar` that [`CoadjointFourierBasis2D`](@ref) and
[`CoadjointFourierBasis3D`](@ref) accept.
"""
function coadjoint_magnetic_hbar(Lx::Real, Ly::Real, B0::Real, V_eff::Real,
        rank::Integer; q::Real = -1)
    !(Lx isa Bool) && !(Ly isa Bool) && !(B0 isa Bool) &&
    !(V_eff isa Bool) && !(rank isa Bool) && !(q isa Bool) ||
        throw(ArgumentError(
            "coadjoint_magnetic_hbar: all arguments must be numeric, not Bool"))
    T = float(promote_type(
        typeof(Lx), typeof(Ly), typeof(B0), typeof(V_eff), typeof(q)))
    Lx_T = convert(T, Lx)
    Ly_T = convert(T, Ly)
    B0_T = convert(T, B0)
    V_T = convert(T, V_eff)
    q_T = convert(T, q)
    isfinite(Lx_T) && Lx_T > zero(T) || throw(ArgumentError(
        "coadjoint_magnetic_hbar: Lx must be finite and positive in $T, got $Lx"))
    isfinite(Ly_T) && Ly_T > zero(T) || throw(ArgumentError(
        "coadjoint_magnetic_hbar: Ly must be finite and positive in $T, got $Ly"))
    isfinite(B0_T) || throw(ArgumentError(
        "coadjoint_magnetic_hbar: B0 must be finite in $T, got $B0"))
    isfinite(V_T) && V_T > zero(T) || throw(ArgumentError(
        "coadjoint_magnetic_hbar: V_eff must be finite and positive in $T, got $V_eff"))
    isfinite(q_T) && !iszero(q_T) || throw(ArgumentError(
        "coadjoint_magnetic_hbar: q must be finite and nonzero in $T, got $q"))
    rank >= 1 || throw(ArgumentError(
        "coadjoint_magnetic_hbar: rank must be ≥ 1, got $rank"))

    r_T = convert(T, rank)
    sqrt_rank = isfinite(r_T) ? sqrt(r_T) : convert(T, sqrt(float(rank)))
    hbar_target = (sqrt(Lx_T) * sqrt(Ly_T) * V_T) / (T(π) * sqrt_rank)
    isfinite(hbar_target) && hbar_target >= floatmin(T) || throw(ArgumentError(
        "coadjoint_magnetic_hbar: target hbar = $hbar_target is not finite and ≥ floatmin($T)"))
    iszero(B0_T) && return hbar_target

    flux_num = abs(q_T * B0_T) * (Lx_T * Ly_T)
    flux_raw = flux_num / ((T(2) * T(π)) * hbar_target)
    isfinite(flux_raw) && flux_raw < T(typemax(Int)) || throw(ArgumentError(
        "coadjoint_magnetic_hbar: flux quantum number $flux_raw overflows Int in $T"))
    n_phi = max(1, round(Int, flux_raw))
    T(16) * eps(T) * T(n_phi) < T(0.25) || throw(ArgumentError(
        "coadjoint_magnetic_hbar: flux quantum number $n_phi is too large to verify periodic " *
        "Dirac flux quantisation in $T"))
    hbar = flux_num / ((T(2) * T(π)) * T(n_phi))
    isfinite(hbar) && hbar >= floatmin(T) || throw(ArgumentError(
        "coadjoint_magnetic_hbar: resulting hbar = $hbar is not finite and ≥ floatmin($T)"))
    return hbar
end

function _validate_magnetic_field_2d(::Type{T}, Lx::T, Ly::T, hbar::T, q::T,
        B0::Real, caller::AbstractString) where {T <: Union{Float32, Float64}}
    !(B0 isa Bool) || throw(ArgumentError(
        "$caller: B0 must be a real number, got Bool $B0"))
    B0_T = convert(T, B0)
    isfinite(B0_T) || throw(ArgumentError(
        "$caller: B0 must be finite in $T, got $B0 (converted to $B0_T)"))
    if iszero(B0_T)
        iszero(B0) || throw(ArgumentError(
            "$caller: B0 = $B0 is nonzero but rounds to zero in $T"))
        return zero(T)
    end
    flux = ((q * B0_T) * (Lx * Ly)) / ((T(2) * T(π)) * hbar)
    n_phi = round(flux)
    # The evaluation of flux in T has a relative rounding error below 16 eps(T). Where that bound
    # reaches a quarter flux quantum, T cannot tell an integer flux from a half-integer one.
    (!isfinite(flux) || T(16) * eps(T) * abs(flux) < T(0.25)) || throw(ArgumentError(
        "$caller: flux = $flux of B0 = $B0_T is too large to verify periodic Dirac flux " *
        "quantisation in $T"))
    tol = min(sqrt(eps(T)) * max(one(T), abs(flux)), T(0.25))
    (isfinite(flux) && abs(n_phi) >= one(T) && abs(flux - n_phi) <= tol) ||
        throw(ArgumentError(
            "$caller: external magnetic field B0 = $B0_T violates periodic Dirac flux " *
            "quantisation q * B0 * Lx * Ly / (2π * ħ) ∈ ℤ \\ {0} (got flux = $flux); " *
            "use coadjoint_magnetic_hbar to choose a quantised ħ"))
    return B0_T
end

# Wrap a kinetic velocity into the periodic Brillouin zone [-Vmax, Vmax). The signed remainder is
# exact, and so is the shift by 2 Vmax that centres it (Sterbenz), so the result stays below Vmax;
# a velocity already in the zone is returned unchanged.
@inline function _wrap_brillouin(v::T, Vmax::T) where {T <: Union{Float32, Float64}}
    -Vmax <= v < Vmax && return v
    P = T(2) * Vmax
    r = rem(v, P)
    return r >= Vmax ? r - P : r < -Vmax ? r + P : r
end

# Error-free transformations: a - b and a * b as the rounded result plus its rounding error. The
# error of a * b can lose bits where it is subnormal (K215).
@inline function _two_diff(a::Float64, b::Float64)
    s = a - b
    t = s - a
    return s, (a - (s - t)) - (b + t)
end
@inline function _two_prod(a::Float64, b::Float64)
    p = a * b
    return p, fma(a, b, -p)
end

# Unitary Landau-y -> Landau-x gauge factor G_xy(x, y) = exp(-i q B0 (x - ax) (y - ay) / ħ).
# The phase grows to 2π times the flux number, so a phase rounded in T has an error that grows with
# the flux. Each phase is evaluated in Float64 from the stored T inputs as an unevaluated sum
# θ_hi + θ_lo of error-free differences and products; rem2pi reduces θ_hi without intermediate
# rounding, θ_lo is added after the reduction, and only the phasor is converted to Complex{T}.
function _build_landau_gauge_xy(::Type{T}, x::Vector{T}, y::Vector{T},
        ax::T, ay::T, q::T, B0::T, hbar::T) where {T <: Union{Float32, Float64}}
    Nx = length(x)
    Ny = length(y)
    G_xy = Matrix{Complex{T}}(undef, Nx, Ny)
    if iszero(B0)
        fill!(G_xy, one(Complex{T}))
        return G_xy
    end
    h = Float64(hbar)
    c, c_lo = _two_prod(Float64(q), Float64(B0))
    @inbounds for j in 1:Ny
        dy, dy_lo = _two_diff(Float64(y[j]), Float64(ay))
        for i in 1:Nx
            dx, dx_lo = _two_diff(Float64(x[i]), Float64(ax))
            p, p_lo = _two_prod(dx, dy)
            p_lo += dx * dy_lo + dx_lo * dy
            s, s_lo = _two_prod(c, p)
            s_lo += c * p_lo + c_lo * p
            θ_hi = s / h
            isfinite(θ_hi) || throw(ArgumentError(
                "external magnetic gauge phase overflowed in Float64 for B0 = $B0"))
            θ_lo = (fma(-θ_hi, h, s) + s_lo) / h
            G_xy[i, j] = Complex{T}(cis(-(rem2pi(θ_hi, RoundNearest) + θ_lo)))
        end
    end
    return G_xy
end

# Exact Hermitian shifted magnetic kinetic Hamiltonian on the periodic 2D grid,
# H_mag(u) = (1/2) * (D_x' * (v_x - u_x)^2 * D_x + D_y' * (v_y - u_y)^2 * D_y),
# D_x = conj(Gx) * G_xy, D_y = conj(Gy). A vector potential A enters through its Peierls
# decomposition along each axis: the line means `qAx_bar` (one per y node) and `qAy_bar` (one per
# x node) of q A, which shift v_x and v_y, and the gauge factors `Gx` and `Gy`. These are the
# terms of `coadjoint_maxwell_invariants`; the defaults are those of A = 0.
function _build_landau_hamiltonian_2d(::Type{T}, x::Vector{T}, y::Vector{T},
        ax::T, ay::T, hx::T, hy::T, vx_grid::Vector{T}, vy_grid::Vector{T},
        hbar::T, q::T, B0::T, ux::T, uy::T,
        qAx_bar::Vector{T} = zeros(T, length(y)),
        Gx::Matrix{Complex{T}} = ones(Complex{T}, length(x), length(y)),
        qAy_bar::Vector{T} = zeros(T, length(x)),
        Gy::Matrix{Complex{T}} = ones(Complex{T}, size(Gx))) where {T <: Union{
        Float32, Float64}}
    Nx = length(x)
    Ny = length(y)
    N_tot = Nx * Ny
    Vmax_x = (T(π) * hbar) / hx
    Vmax_y = (T(π) * hbar) / hy
    qB0 = q * B0
    D_x = conj.(Gx) .* _build_landau_gauge_xy(T, x, y, ax, ay, q, B0, hbar)
    has_B0 = !iszero(B0)

    H = zeros(Complex{T}, N_tot, N_tot)
    buf_x = zeros(Complex{T}, Nx)
    buf_y = zeros(Complex{T}, Ny)
    plan_fx = plan_fft!(buf_x)
    plan_bx = plan_ifft!(buf_x)
    plan_fy = plan_fft!(buf_y)
    plan_by = plan_ifft!(buf_y)

    @inbounds for j0 in 1:Ny
        y0 = y[j0] - ay
        row_j0 = (j0 - 1) * Nx
        for i0 in 1:Nx
            col = row_j0 + i0
            x0 = x[i0] - ax

            # y kinetic energy in Landau-y gauge (acts along column i0)
            fill!(buf_y, zero(Complex{T}))
            buf_y[j0] = conj(Gy[i0, j0])
            mul!(buf_y, plan_fy, buf_y)
            for j in 1:Ny
                vy_raw = vy_grid[j] - (qAy_bar[i0] + qB0 * x0)
                vy = (has_B0 ? _wrap_brillouin(vy_raw, Vmax_y) : vy_raw) - uy
                buf_y[j] *= T(0.5) * (vy * vy)
            end
            mul!(buf_y, plan_by, buf_y)
            for j in 1:Ny
                H[(j - 1) * Nx + i0, col] += Gy[i0, j] * buf_y[j]
            end

            # x kinetic energy in Landau-x gauge (acts along row j0)
            fill!(buf_x, zero(Complex{T}))
            buf_x[i0] = D_x[i0, j0]
            mul!(buf_x, plan_fx, buf_x)
            for i in 1:Nx
                vx_raw = vx_grid[i] - (qAx_bar[j0] - qB0 * y0)
                vx = (has_B0 ? _wrap_brillouin(vx_raw, Vmax_x) : vx_raw) - ux
                buf_x[i] *= T(0.5) * (vx * vx)
            end
            mul!(buf_x, plan_bx, buf_x)
            for i in 1:Nx
                H[row_j0 + i, col] += conj(D_x[i, j0]) * buf_x[i]
            end
        end
    end
    return H
end

function _validate_drift_2d(::Type{T}, drift::Tuple{Real, Real},
        caller::AbstractString) where {T <: Union{Float32, Float64}}
    !(drift[1] isa Bool) && !(drift[2] isa Bool) || throw(ArgumentError(
        "$caller: drift entries must be real numbers, not Bool"))
    ux = convert(T, drift[1])
    uy = convert(T, drift[2])
    isfinite(ux) && isfinite(uy) || throw(ArgumentError(
        "$caller: drift must be finite in $T, got $drift"))
    return ux, uy
end

# Refuse a potential where the kinetic energy of p - q A is not finite for the momenta `p` of the
# lattice. `qA` holds q A.
function _check_kinetic_energy(p::Vector{T}, qA::Array{T},
        caller::AbstractString) where {T <: Union{Float32, Float64}}
    lo, hi = extrema(p)
    all(a -> isfinite(abs2(lo - a)) && isfinite(abs2(hi - a)), qA) || throw(ArgumentError(
        "$caller: kinetic energy of p - q * A overflowed in $T"))
    return nothing
end

# Eigenvectors of the kinetic Hamiltonian and the clipped values of `F_perp` at its eigenvalues.
# `peierls` holds the terms `(qAx_bar, Gx, qAy_bar, Gy)` of a vector potential, or nothing.
function _build_landau_modes_2d(::Type{T}, x::Vector{T}, y::Vector{T},
        ax::T, ay::T, hx::T, hy::T, vx::Vector{T}, vy::Vector{T},
        hbar::T, q::T, B0::T, ux::T, uy::T, F_perp,
        caller::AbstractString, peierls...) where {T <: Union{Float32, Float64}}
    H = _build_landau_hamiltonian_2d(
        T, x, y, ax, ay, hx, hy, vx, vy, hbar, q, B0, ux, uy, peierls...)
    ev = eigen(Hermitian(H))
    E_vals = Vector{T}(ev.values)
    V = Matrix{Complex{T}}(ev.vectors)
    N_tot = length(E_vals)
    f = Vector{T}(undef, N_tot)
    for α in 1:N_tot
        e_raw = E_vals[α]
        f_raw = F_perp(e_raw)
        (f_raw isa Real && !(f_raw isa Bool)) || throw(ArgumentError(
            "$caller: F_perp must return a real number, got $(typeof(f_raw)) $f_raw"))
        fv = convert(T, f_raw)
        isfinite(fv) || throw(ArgumentError(
            "$caller: F_perp returned non-finite value $f_raw at E = $e_raw"))
        f[α] = fv > zero(T) ? fv : zero(T)
    end
    return V, f
end

# Product of positive finite factors that under- or overflows only where the product itself does:
# the significands are multiplied in [2^-n, 1), each step rounded as in a plain product, and the
# summed exponents are applied once at the end. A Landau weight (2π ħ)^k F is representable where
# its factor (2π ħ)^k alone underflows.
@inline function _scaled_prod(
        x1::T, xs::Vararg{T, N}) where {T <: Union{Float32, Float64}, N}
    m = one(T)
    e = 0
    for x in (x1, xs...)
        s, k = frexp(x)
        m *= s
        e += k
    end
    return ldexp(m, e)
end
