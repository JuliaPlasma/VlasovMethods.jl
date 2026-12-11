# Prototype: a matrix-free solve of the implicit plasma substep of `CoadjointMaxwellSplitting`
# with `diamagnetic = true` (1D2V, `_maxwell_implicit_plasma_step!`).
#
# The package forms, per Picard iteration and per p2 slice, the dense Fourier-space Cayley matrix
#     S = diag(eph) + i a diag(cfac) Ŵ,     Ŵ = F G F⁻¹,
# with F = fft, F⁻¹ = ifft and G the potential V - V̄ (diagonal on the Fourier grid, the Galerkin
# matrix with the sparsity of M on the spline basis), and factors it with LAPACK. Here S is
# applied through FFTs,
#     S x = eph ⊙ x + i a cfac ⊙ F[G (F⁻¹ x)],
# in O(N log N) time and O(N) memory per product, and S x = b is solved per column by restarted
# GMRES with right preconditioning by diag(eph). S = I + i K with K self-adjoint in the metric of
# the basis, so the spectrum of S lies on the line Re z = 1 and |z| ≥ 1.
#
# Everything here reuses the package's internals (`VlasovMethods._…`); `src/` is unchanged.
# `variant_step!(st, method, data, mf, τ; dense)` is a copy of `_coadjoint_maxwell_step_impl!`
# whose implicit plasma substep is `plasma_step!`, a copy of `_maxwell_implicit_plasma_step!` with
# the dense solve (`dense = true`, identical to the package) or the matrix-free solve
# (`dense = false`).
#
# Run as a script for the equivalence checks (section "Equivalence"):
#     julia --startup-file=no --project=. scripts/maxwell_matrix_free_prototype.jl

using VlasovMethods
using LinearAlgebra
using SparseArrays
using FFTW
using Printf

const VM = VlasovMethods

# ---------------------------------------------------------------------------------------------
# Buffers of the matrix-free solve: O(N (m + 1 + R_tot)) complex numbers for restart length m.

struct MFBuffers{T <: AbstractFloat}
    Vd::Vector{T}               # Fourier: V - V̄ on the grid
    z::Vector{Complex{T}}       # F⁻¹ x, then G F⁻¹ x
    z2::Vector{Complex{T}}      # spline: G applied to z
    zh::Vector{Complex{T}}      # F G F⁻¹ x
    t::Vector{Complex{T}}       # D⁻¹ v
    b::Vector{Complex{T}}       # right-hand side
    y::Vector{Complex{T}}       # preconditioned unknown D x
    r::Vector{Complex{T}}       # residual
    w::Vector{Complex{T}}       # Arnoldi vector
    Q::Matrix{Complex{T}}       # Arnoldi basis, N × (m + 1)
    H::Matrix{Complex{T}}       # Hessenberg matrix, (m + 1) × m
    cs::Vector{T}
    sn::Vector{Complex{T}}
    g::Vector{Complex{T}}
    X::Matrix{Complex{T}}       # last solution of each column (warm start), N × R_tot
    restart::Int
    maxiter::Int
    precondition::Bool
end

function MFBuffers(::Type{T}, N::Int, R_tot::Int; restart::Int = 30, maxiter::Int = 600,
        precondition::Bool = true) where {T}
    c(n...) = zeros(Complex{T}, n...)
    return MFBuffers{T}(zeros(T, N), c(N), c(N), c(N), c(N), c(N), c(N), c(N), c(N),
        c(N, restart + 1), c(restart + 1, restart), zeros(T, restart), c(restart),
        c(restart + 1), c(N, R_tot), restart, maxiter, precondition)
end

# Statistics, kept apart from the buffers so that they do not enter the memory figures.
mutable struct MFStats
    krylov::Vector{Int}         # Krylov iterations per solve (first `nsolve` entries)
    nsolve::Int
    picard::Vector{Int}         # Picard iterations per implicit substep
    npicard::Int
    max_relres::Float64         # largest true relative residual ‖b - S x‖ / ‖b‖
    floor_hits::Int             # solves ended by the round-off floor rule of mf_gmres!
end
MFStats(cap::Int = 200_000) = MFStats(zeros(Int, cap), 0, zeros(Int, cap), 0, 0.0, 0)
function reset!(s::MFStats)
    s.nsolve = 0
    s.npicard = 0
    s.max_relres = 0.0
    s.floor_hits = 0
    return s
end
krylov_counts(s::MFStats) = s.krylov[1:(s.nsolve)]
picard_counts(s::MFStats) = s.picard[1:(s.npicard)]

@inline function _record!(v::Vector{Int}, n::Int, k::Int)
    n < length(v) || return n
    @inbounds v[n + 1] = k
    return n + 1
end

# ---------------------------------------------------------------------------------------------
# Potential of slice p2l without the N × N matrix: the package's fill, minus the matrix.

# Fourier: V - V̄ on the grid in mf.Vd; returns V̄ (as `_maxwell_implicit_fill_potential!`).
function mf_fill_potential!(mf::MFBuffers{T},
        st::CoadjointMaxwellState{T, <:CoadjointFourierBasis{T}},
        ::VM._MaxwellFourierWorkspaceData{T}, ϕ::Vector{T}, p2l::T) where {T}
    q = st.q
    A2 = st.A2
    N = length(ϕ)
    Vd = mf.Vd
    V̄ = zero(T)
    @inbounds for j in 1:N
        v2 = p2l - q * A2[j]
        Vj = q * ϕ[j] + (v2 * T(0.5)) * v2
        isfinite(Vj) || VM._throw_maxwell_overflow("Fourier implicit potential energy", T)
        Vd[j] = Vj
        V̄ += Vj
    end
    V̄ /= T(N)
    isfinite(V̄) || VM._throw_maxwell_overflow("Fourier implicit potential energy", T)
    @inbounds for j in 1:N
        Vd[j] -= V̄
    end
    return V̄
end

# Spline: the Galerkin entries of V - V̄ on the sparsity of M in data.V_nz; returns V̄.
function mf_fill_potential!(::MFBuffers{T},
        st::CoadjointMaxwellState{T, <:CoadjointSplineBasis{T}},
        data::VM._MaxwellSplineWorkspaceData{T}, ϕ::Vector{T}, p2l::T) where {T}
    basis = st.basis
    q = st.q
    A2_q = data.A2_q
    ϕ_q = data.ϕ_q
    V_q = data.V_q
    wq = basis.wq
    mul!(A2_q, basis.B0T, st.A2)
    mul!(ϕ_q, basis.B0T, ϕ)
    V̄ = zero(T)
    @inbounds for i in eachindex(V_q)
        v2 = p2l - q * A2_q[i]
        vq = q * ϕ_q[i] + (v2 * T(0.5)) * v2
        isfinite(vq) || VM._throw_maxwell_overflow("spline implicit potential energy", T)
        V_q[i] = vq
        V̄ += wq[i] * vq
    end
    V̄ /= basis.L
    isfinite(V̄) || VM._throw_maxwell_overflow("spline implicit potential energy", T)
    @inbounds for i in eachindex(V_q)
        V_q[i] -= V̄
    end
    VM._assemble_maxwell_spline_potential!(data)
    return V̄
end

# G z in place on mf.z: diagonal on the Fourier grid, banded (sparsity of M) on splines.
@inline function _apply_G!(
        mf::MFBuffers{T}, ::CoadjointMaxwellState{T, <:CoadjointFourierBasis{T}},
        ::VM._MaxwellFourierWorkspaceData{T}) where {T}
    z = mf.z
    Vd = mf.Vd
    @inbounds for j in eachindex(z)
        z[j] *= Vd[j]
    end
    return z
end

@inline function _apply_G!(
        mf::MFBuffers{T}, st::CoadjointMaxwellState{T, <:CoadjointSplineBasis{T}},
        data::VM._MaxwellSplineWorkspaceData{T}) where {T}
    M = st.basis.M
    rv = rowvals(M)
    V_nz = data.V_nz
    z = mf.z
    z2 = mf.z2
    fill!(z2, zero(Complex{T}))
    @inbounds for j in axes(M, 2)
        zj = z[j]
        for k in nzrange(M, j)
            z2[rv[k]] += V_nz[k] * zj
        end
    end
    copyto!(z, z2)
    return z
end

# zh = F G F⁻¹ x (Ŵ x), with the package's out-of-place 1D plans.
@inline function _apply_What!(mf::MFBuffers, x::AbstractVector, st, data)
    copyto!(mf.t, x)
    mul!(mf.z, data.plan_ifft_1d, mf.t)
    _apply_G!(mf, st, data)
    mul!(mf.zh, data.plan_fft_1d, mf.z)
    return mf.zh
end

# out = S D⁻¹ v (precondition = true) or S v, with S = diag(eph) + i a diag(cfac) Ŵ.
function _apply_op!(out::AbstractVector{Complex{T}}, mf::MFBuffers{T}, v::AbstractVector,
        eph, cfac, ia, st, data) where {T}
    t = mf.t
    if mf.precondition
        @inbounds for m in eachindex(t)
            t[m] = v[m] / eph[m]
        end
    else
        copyto!(t, v)
    end
    mul!(mf.z, data.plan_ifft_1d, t)
    _apply_G!(mf, st, data)
    mul!(mf.zh, data.plan_fft_1d, mf.z)
    zh = mf.zh
    @inbounds for m in eachindex(out)
        out[m] = eph[m] * t[m] + (ia * cfac[m]) * zh[m]
    end
    return out
end

# Restarted GMRES(m) for S x = b, right-preconditioned by D = diag(eph) when mf.precondition
# (A = S D⁻¹, y = D x), modified Gram–Schmidt Arnoldi, complex Givens rotations. Starts from x
# and overwrites it. A cycle ends when the Givens estimate of ‖b - A y‖ is ≤ rtol ‖b‖; the
# solve stops when the true residual of the update is ≤ rtol ‖b‖ too. Near rtol = O(eps) the true
# residual can stall at the round-off floor eps · cond while the estimate keeps falling: when a
# cycle's estimate converged but its true residual did not, the solve accepts a true residual
# ≤ floor_rtol ‖b‖ (and counts it in `floor_hits`). Returns the number of products with A, the
# true relative residual, and whether the floor rule ended it. Throws when maxiter is exceeded.
function mf_gmres!(x::AbstractVector{Complex{T}}, mf::MFBuffers{T}, b::Vector{Complex{T}},
        eph, cfac, ia, st, data, rtol::T, floor_rtol::T) where {T}
    Q, H, cs, sn, g = mf.Q, mf.H, mf.cs, mf.sn, mf.g
    y, r, w = mf.y, mf.r, mf.w
    m = mf.restart
    bn = norm(b)
    if iszero(bn)
        fill!(x, zero(Complex{T}))
        return 0, zero(T), false
    end
    if mf.precondition
        @inbounds for i in eachindex(y)
            y[i] = eph[i] * x[i]
        end
    else
        copyto!(y, x)
    end
    total = 0
    converged = false
    floor_hit = false
    estimate_converged = false
    while true
        _apply_op!(r, mf, y, eph, cfac, ia, st, data)
        @inbounds for i in eachindex(r)
            r[i] = b[i] - r[i]
        end
        β = norm(r)
        if β <= rtol * bn
            converged = true
            break
        end
        if estimate_converged && β <= floor_rtol * bn
            converged = true
            floor_hit = true
            break
        end
        total >= mf.maxiter && break
        estimate_converged = false
        q1 = view(Q, :, 1)
        @inbounds for i in eachindex(r)
            q1[i] = r[i] / β
        end
        fill!(g, zero(Complex{T}))
        g[1] = β
        k = 0
        for j in 1:m
            k = j
            _apply_op!(w, mf, view(Q, :, j), eph, cfac, ia, st, data)
            total += 1
            for i in 1:j
                qi = view(Q, :, i)
                hij = dot(qi, w)
                H[i, j] = hij
                axpy!(-hij, qi, w)
            end
            hn = norm(w)
            H[j + 1, j] = hn
            qn = view(Q, :, j + 1)
            if hn > zero(T)
                @inbounds for i in eachindex(w)
                    qn[i] = w[i] / hn
                end
            end
            for i in 1:(j - 1)
                hi = H[i, j]
                hi1 = H[i + 1, j]
                H[i, j] = cs[i] * hi + sn[i] * hi1
                H[i + 1, j] = -conj(sn[i]) * hi + cs[i] * hi1
            end
            a = H[j, j]
            ρ = hypot(abs(a), hn)
            if iszero(abs(a))
                cs[j] = zero(T)
                sn[j] = one(Complex{T})
            else
                cs[j] = abs(a) / ρ
                sn[j] = (a / abs(a)) * (hn / ρ)
            end
            H[j, j] = cs[j] * a + sn[j] * hn
            H[j + 1, j] = zero(Complex{T})
            g[j + 1] = -conj(sn[j]) * g[j]
            g[j] = cs[j] * g[j]
            if abs(g[j + 1]) <= rtol * bn
                estimate_converged = true
                break
            end
            total >= mf.maxiter && break
        end
        # y += Q[:, 1:k] H[1:k, 1:k] \ g[1:k], back substitution in place on g
        for i in k:-1:1
            s = g[i]
            for l in (i + 1):k
                s -= H[i, l] * g[l]
            end
            g[i] = s / H[i, i]
        end
        for i in 1:k
            axpy!(g[i], view(Q, :, i), y)
        end
    end
    converged || throw(ErrorException(
        "mf_gmres!: no convergence to rtol = $rtol in $(mf.maxiter) iterations " *
        "(true relative residual $(norm(r) / bn))"))
    if mf.precondition
        @inbounds for i in eachindex(x)
            x[i] = y[i] / eph[i]
        end
    else
        copyto!(x, y)
    end
    # The last residual of the loop is the true residual of y.
    return total, norm(r) / bn, floor_hit
end

# ---------------------------------------------------------------------------------------------
# Copy of `_maxwell_implicit_plasma_step!` with the dense (dense = true, as in the package) or the
# matrix-free (dense = false) solve. Returns the Picard iteration count.

function plasma_step!(st::CoadjointMaxwellState{T}, data, mf, stats::MFStats,
        τ_sub::T, ωp2::T, tol_T::T, max_iterations::Int, dense::Bool,
        rtol_K::T, floor_rtol_K::T) where {T <: AbstractFloat}
    imp = data.imp
    basis = st.basis
    U = st.U
    Λ = st.Λ
    q = st.q
    hbar = basis.hbar
    N = size(U, 1)
    label = VM._maxwell_basis_label(data)

    a = τ_sub / (T(2) * hbar)
    isfinite(a) || VM._throw_maxwell_overflow("$label implicit scaled substep τ/hbar", T)
    λ = imp.λ
    gain = imp.gain
    VM._maxwell_kinetic_frequencies!(λ, gain, st, data)
    g0 = (ωp2 * (T(0.5) * τ_sub)) * (T(0.5) * τ_sub)
    isfinite(g0) || VM._throw_maxwell_overflow("$label implicit plasma gain", T)
    λ_min = minimum(λ)
    eph = imp.eph
    cfac = imp.cfac
    @inbounds for m in 1:N
        θ = τ_sub * (λ[m] - λ_min)
        isfinite(θ) || VM._throw_maxwell_phase_overflow("$label implicit kinetic", T)
        eph[m] = Complex{T}(one(T), VM._maxwell_cayley_argument(θ))
        cfac[m] = inv(VM._maxwell_metric_symbol(basis, m))
        θ_ε = τ_sub * gain[m]
        isfinite(θ_ε) || VM._throw_maxwell_phase_overflow("$label implicit kinetic", T)
        x_ε = VM._maxwell_cayley_argument(θ_ε)
        r_ε = iszero(θ_ε) ? one(T) : (T(2) * x_ε) / θ_ε
        gain[m] = one(T) + (g0 * r_ε) / (one(T) + x_ε * x_ε)
    end

    Uhat0 = imp.Uhat0
    Uhat1 = imp.Uhat1
    U1 = imp.U1
    copyto!(Uhat0, U)
    mul!(Uhat0, data.plan_fft_U, Uhat0)
    P0 = VM._maxwell_kinetic_momentum(st, Uhat0, data)
    ϕ0 = imp.ϕ0
    ϕ1 = imp.ϕ1
    ϕbar = imp.ϕbar
    ϕres = imp.ϕres
    VM._maxwell_implicit_potential!(ϕ0, st, data, U)
    VM._maxwell_implicit_current!(imp.J2_0, st, data, U)
    copyto!(ϕbar, ϕ0)

    c_floor = sqrt(T(N)) / (T(4) * T(π) * T(π))
    phi_floor = ((abs(q) * abs(sum(Λ))) * basis.L) * c_floor
    isfinite(phi_floor) || VM._throw_maxwell_overflow("$label Picard floor", T)

    ia = Complex{T}(zero(T), a)
    last_res = T(Inf)
    for it in 1:max_iterations
        for (l, rng) in enumerate(st.slice_ranges)
            if dense
                S = imp.S
                W = imp.W
                V̄ = VM._maxwell_implicit_fill_potential!(W, st, data, ϕbar, st.p2_nodes[l])
                θ_ref = τ_sub * λ_min + (T(2) * a) * V̄
                isfinite(θ_ref) ||
                    VM._throw_maxwell_phase_overflow("$label implicit reference", T)
                p_ref = cis(-θ_ref)
                mul!(W, imp.plan_fft_W, W)
                mul!(W, imp.plan_ifft_W, W)
                @inbounds for n in 1:N, m in 1:N

                    S[m, n] = (ia * cfac[m]) * W[m, n]
                end
                @inbounds for m in 1:N
                    S[m, m] += eph[m]
                end
                all(isfinite, S) ||
                    VM._throw_maxwell_overflow("$label implicit Cayley matrix", T)
                r_l = length(rng)
                RHS_l = view(imp.RHS, :, 1:r_l)
                Uhat0_l = view(Uhat0, :, rng)
                mul!(RHS_l, W, Uhat0_l)
                @inbounds for j in 1:r_l, m in 1:N

                    RHS_l[m, j] = conj(eph[m]) * Uhat0_l[m, j] -
                                  (ia * cfac[m]) * RHS_l[m, j]
                end
                _, _, info = LAPACK.getrf!(S, imp.ipiv; check = false)
                iszero(info) || throw(ErrorException(
                    "coadjoint_maxwell_step!: $label implicit Cayley matrix is singular in $T"))
                LAPACK.getrs!('N', S, imp.ipiv, RHS_l)
                Uhat1_l = view(Uhat1, :, rng)
                @inbounds for j in 1:r_l, m in 1:N

                    Uhat1_l[m, j] = p_ref * RHS_l[m, j]
                end
            else
                V̄ = mf_fill_potential!(mf, st, data, ϕbar, st.p2_nodes[l])
                θ_ref = τ_sub * λ_min + (T(2) * a) * V̄
                isfinite(θ_ref) ||
                    VM._throw_maxwell_phase_overflow("$label implicit reference", T)
                p_ref = cis(-θ_ref)
                b = mf.b
                for c in rng
                    u0 = view(Uhat0, :, c)
                    zh = _apply_What!(mf, u0, st, data)
                    @inbounds for m in 1:N
                        b[m] = conj(eph[m]) * u0[m] - (ia * cfac[m]) * zh[m]
                    end
                    all(isfinite, b) ||
                        VM._throw_maxwell_overflow("$label implicit Cayley matrix", T)
                    x = view(mf.X, :, c)
                    if it == 1   # free-streaming start: the solution for V = V̄
                        @inbounds for m in 1:N
                            x[m] = conj(eph[m]) * u0[m] / eph[m]
                        end
                    end
                    k, relres, fl = mf_gmres!(
                        x, mf, b, eph, cfac, ia, st, data, rtol_K, floor_rtol_K)
                    stats.nsolve = _record!(stats.krylov, stats.nsolve, k)
                    stats.floor_hits += fl
                    stats.max_relres = max(stats.max_relres, Float64(relres))
                    u1 = view(Uhat1, :, c)
                    @inbounds for m in 1:N
                        u1[m] = p_ref * x[m]
                    end
                end
            end
        end
        all(isfinite, Uhat1) || throw(ErrorException(
            "coadjoint_maxwell_step!: $label Picard iteration produced non-finite orbitals"))
        copyto!(U1, Uhat1)
        mul!(U1, data.plan_ifft_U, U1)

        VM._maxwell_implicit_potential!(ϕ1, st, data, U1)
        @inbounds for i in 1:N
            ϕres[i] = (T(0.5) * (ϕ0[i] + ϕ1[i])) - ϕbar[i]
        end
        res = norm(ϕres)
        scale = max(norm(ϕbar), phi_floor)
        last_res = res
        if isfinite(res) && isfinite(scale) && (iszero(res) || res / scale <= tol_T)
            VM._maxwell_implicit_fields!(st, data, τ_sub, ωp2, P0)
            copyto!(U, U1)
            stats.npicard = _record!(stats.picard, stats.npicard, it)
            return it
        end

        buf1_c = data.buf1_c
        hat1 = data.hat1
        @inbounds for i in 1:N
            buf1_c[i] = Complex{T}(ϕres[i])
        end
        mul!(hat1, data.plan_fft_1d, buf1_c)
        @inbounds for m in 1:N
            hat1[m] /= gain[m]
        end
        mul!(buf1_c, data.plan_ifft_1d, hat1)
        @inbounds for i in 1:N
            imp.aa_f[i] = real(buf1_c[i])
        end
        VM._maxwell_anderson_update!(ϕbar, imp, it)
        all(isfinite, ϕbar) || throw(ErrorException(
            "coadjoint_maxwell_step!: $label Picard iteration produced non-finite potential"))
    end
    throw(ErrorException(
        "coadjoint_maxwell_step!: $label Picard iteration failed to converge in " *
        "$max_iterations iterations (residual = $last_res, tol = $tol_T)"))
end

# Krylov tolerance: 16 times below the Picard tolerance, but not below 4 eps(T); at the round-off
# floor, a true residual 4 times below the Picard tolerance (but not below 16 eps(T)) is accepted.
krylov_rtol(tol_T::T) where {T} = max(tol_T / T(16), T(4) * eps(T))
krylov_floor_rtol(tol_T::T) where {T} = max(tol_T / T(4), T(16) * eps(T))

# Copy of `_coadjoint_maxwell_step_impl!` (diamagnetic = true, ωp ≠ 0 path) with plasma_step!.
function variant_step!(st::CoadjointMaxwellState{T}, method::CoadjointMaxwellSplitting,
        data, mf, stats::MFStats, τ::Real; dense::Bool) where {T}
    τ_T = T(τ)
    tol_T = VM._resolve_coadjoint_tol(method.tol, T, "variant_step!")
    rtol_K = krylov_rtol(tol_T)
    floor_rtol_K = krylov_floor_rtol(tol_T)
    method.diamagnetic || error("variant_step!: diamagnetic = true only")
    ωp2, ωp = VM._maxwell_plasma_freq(st)
    iszero(ωp2) && error("variant_step!: ωp ≠ 0 only")
    max_it = method.max_iterations
    sub!(τs) = begin
        half = T(0.5) * τs
        VM._maxwell_step_EM!(st, data, half, ωp, true)
        plasma_step!(
            st, data, mf, stats, τs, ωp2, tol_T, max_it, dense, rtol_K, floor_rtol_K)
        VM._maxwell_step_EM!(st, data, half, ωp, true)
    end
    if method.order == 2
        sub!(τ_T)
    else
        w1, w0 = VM._yoshida_weights(T)
        sub!(w1 * τ_T)
        sub!(w0 * τ_T)
        sub!(w1 * τ_T)
    end
    return st
end

# ---------------------------------------------------------------------------------------------
# Workspace data without the N × N buffers: a copy of `_build_maxwell_workspace_data` whose
# implicit buffers hold 0 × 0 matrices in place of S and W (and no pivots, RHS or 2D plans).

function lean_implicit_buffers(::Type{T}, N::Int, R_tot::Int) where {T}
    m = min(N, VM._MAXWELL_ANDERSON_DEPTH)
    e = zeros(Complex{T}, 0, 0)
    return VM._MaxwellImplicitBuffers(
        zeros(Complex{T}, N, R_tot), zeros(Complex{T}, N, R_tot), zeros(Complex{T}, N, R_tot),
        e, e, zeros(Complex{T}, 0, 0), LinearAlgebra.BlasInt[], zeros(Complex{T}, N),
        zeros(T, N), zeros(T, N), zeros(T, N), zeros(T, N), zeros(T, N), zeros(T, N),
        zeros(T, N), zeros(T, N), zeros(T, N),
        zeros(T, N, m), zeros(T, N, m), zeros(T, N, m), zeros(T, m, m), zeros(T, m),
        zeros(T, N), zeros(T, N), zeros(T, N), zeros(T, N), nothing, nothing)
end

function lean_workspace_data(basis::CoadjointFourierBasis{T}, R_tot::Int, r_max::Int) where {T}
    N = basis.N
    buf1_c = zeros(Complex{T}, N)
    hat1 = zeros(Complex{T}, N)
    U_backup, A2_backup, E2_backup, pfu, piu, pf1, pi1 = VM._build_maxwell_backup_and_plans(
        T, N, R_tot, buf1_c, hat1)
    return VM._MaxwellFourierWorkspaceData(
        abs.(basis.k), Vector{T}(undef, N), Vector{T}(undef, N), Vector{T}(undef, N),
        buf1_c, zeros(Complex{T}, N), hat1, zeros(Complex{T}, N),
        U_backup, A2_backup, E2_backup, pfu, piu, pf1, pi1,
        lean_implicit_buffers(T, N, R_tot))
end

function lean_workspace_data(basis::CoadjointSplineBasis{T}, R_tot::Int, r_max::Int) where {T}
    N = basis.N
    Nq = length(basis.xq)
    M = basis.M
    nnz_M = length(nonzeros(M))
    D_imag = Vector{T}(imag.(fft(Vector{T}(basis.D[:, 1]))))
    D_imag[1] = zero(T)
    ω_em = T[m == 1 ? zero(T) : sqrt(max(zero(T), basis.K_eig[m])) / sqrt(basis.M_eig[m])
             for m in 1:N]
    buf1_c = zeros(Complex{T}, N)
    hat1 = zeros(Complex{T}, N)
    U_backup, A2_backup, E2_backup, pfu, piu, pf1, pi1 = VM._build_maxwell_backup_and_plans(
        T, N, R_tot, buf1_c, hat1)
    q_nz_ptr, q_nz_idx, q_nz_wt = VM._build_spline_potential_table(basis)
    sp(v) = SparseMatrixCSC(N, N, copy(M.colptr), copy(M.rowval), v)
    A1 = sp(ComplexF64.(nonzeros(M)))
    A2 = sp(ComplexF64.(nonzeros(M)))
    return VM._MaxwellSplineWorkspaceData(
        D_imag, ω_em, Matrix{Complex{T}}(undef, Nq, R_tot),
        Vector{T}(undef, Nq), Vector{T}(undef, Nq), Vector{T}(undef, Nq),
        Vector{T}(undef, Nq), Vector{T}(undef, N), Vector{T}(undef, N),
        Vector{T}(undef, N), Vector{T}(undef, N), Vector{T}(undef, N), Vector{T}(undef, N),
        Vector{T}(undef, Nq), Vector{T}(undef, Nq),
        buf1_c, zeros(Complex{T}, N), hat1, zeros(Complex{T}, N),
        U_backup, A2_backup, E2_backup,
        Matrix{Complex{T}}(undef, N, R_tot), Matrix{Complex{T}}(undef, N, r_max),
        Matrix{Complex{T}}(undef, N, r_max), Matrix{ComplexF64}(undef, N, r_max),
        Matrix{ComplexF64}(undef, N, r_max),
        q_nz_ptr, q_nz_idx, q_nz_wt, zeros(T, nnz_M), A1, A2,
        sp(zeros(Complex{T}, nnz_M)), sp(zeros(Complex{T}, nnz_M)), lu(A1), lu(A2),
        pfu, piu, pf1, pi1, lean_implicit_buffers(T, N, R_tot))
end

function lean_workspace_data(st::CoadjointMaxwellState)
    return lean_workspace_data(
        st.basis, size(st.U, 2), maximum(length, st.slice_ranges))
end

function copy_state(st::CoadjointMaxwellState)
    CoadjointMaxwellState(
        st.basis, copy(st.U), copy(st.Λ), copy(st.p2_nodes), copy(st.p2_weights),
        copy(st.slice_ranges), copy(st.A2), copy(st.E2);
        q = st.q, A1_bar = st.A1_bar, E1_bar = st.E1_bar)
end

function restore!(st::CoadjointMaxwellState, st0::CoadjointMaxwellState)
    copyto!(st.U, st0.U)
    copyto!(st.A2, st0.A2)
    copyto!(st.E2, st0.E2)
    st.A1_bar = st0.A1_bar
    st.E1_bar = st0.E1_bar
    return st
end

# ---------------------------------------------------------------------------------------------
# Equivalence: the fixtures of test/coadjoint/maxwell_integrator.jl that run the implicit plasma
# substep (diamagnetic = true, ωp ≠ 0), one step and 10 steps, both variants from one state.

function perturbed_state(basis; rmax = 4, Np2 = 4, q = -1.3, rtol = 1e-10)
    L = basis.L
    T = typeof(L)
    k0 = T(2) * T(π) / L
    α, d1, d2, σ1, σ2 = T(0.2), T(0.3), T(-0.2), T(0.9), T(1.1)
    inv_norm = inv(T(2) * T(π) * σ1 * σ2)
    f0 = (x, v1, v2) -> (one(T) + α * cos(k0 * T(x)) + T(0.1) * sin(T(2) * k0 * T(x))) *
                        exp(-T(0.5) * (((T(v1) - d1) / σ1)^2 + ((T(v2) - d2) / σ2)^2)) *
                        inv_norm
    A2_init = x -> T(0.22) * sin(k0 * T(x)) + T(0.08) * cos(T(2) * k0 * T(x))
    E2_init = x -> T(-0.15) * cos(k0 * T(x)) + T(0.07) * sin(T(2) * k0 * T(x))
    return CoadjointMaxwellState(basis, f0, (T(-3.2), T(3.6)), Np2, A2_init, E2_init;
        q = T(q), A1_bar = T(0.18), E1_bar = T(-0.14), rmax, rtol = T(rtol))
end

function k196_state(::Type{T}, spline::Bool, seed::Symbol; ε::T = T(1e-10)) where {T}
    L = T(4π)
    N = 16
    hbar = coadjoint_hbar(L, T(0.8), 4)
    basis = spline ? CoadjointSplineBasis((zero(T), L), N, 3; hbar) :
            CoadjointFourierBasis((zero(T), L), N; hbar)
    pert = T[cos(2 * T(π) * (j - 1) / N) for j in 1:N]
    u = seed === :orbital ? Complex{T}.(one(T) .+ ε .* pert) : fill(one(Complex{T}), N)
    u ./= spline ? sqrt(real(dot(u, basis.M * u))) : sqrt(real(dot(u, u)))
    A2 = seed === :A2 ? fill(T(0.05), N) .+ ε .* pert : fill(T(0.05), N)
    return CoadjointMaxwellState(
        basis, reshape(u, N, 1), T[L], T[zero(T)], T[one(T)], [1:1],
        A2, fill(T(0.03), N); q = T(-2.0), A1_bar = T(0.05), E1_bar = T(0.03))
end

function weibel_state()
    σ1 = 0.02 / sqrt(2.0)
    σ2 = sqrt(12.0) * σ1
    k = 1.25
    L = 2π / k
    hbar = coadjoint_hbar(L, 6.0 * σ1, 16)
    fb = CoadjointFourierBasis((0.0, L), 32; hbar)
    inv_norm = inv(2π * σ1 * σ2)
    f0(x, v1, v2) = exp(-0.5 * ((v1 / σ1)^2 + (v2 / σ2)^2)) * inv_norm
    return CoadjointMaxwellState(
        fb, f0, (-6.0 * σ2, 6.0 * σ2), 16, x -> (-1e-4 / k) * sin(k * x),
        x -> 0.0; q = -1.0, rmax = 16, rtol = 0.0)
end

ωp_of(st) = sqrt(st.q^2 * sum(st.Λ) / st.basis.L)

# The fixtures: (name, T -> state, dt(st), methods); the time steps are those of the tests.
function fixtures(::Type{T}) where {T}
    L = T(4π)
    h4 = coadjoint_hbar(L, T(4.0), 4)
    fx = Any[]
    for (bname, basis) in ((
        "Fourier N=64", CoadjointFourierBasis((zero(T), L), 64; hbar = h4)),
        ("spline N=32 p=3", CoadjointSplineBasis((zero(T), L), 32, 3; hbar = h4)))
        push!(fx, ("CFL-free c dt/hx=10, $bname", () -> perturbed_state(basis),
            st -> T(10) * st.basis.hx, 40))
    end
    for (bname, basis) in ((
        "Fourier N=16", CoadjointFourierBasis((zero(T), L), 16; hbar = h4)),
        ("spline N=12 p=3", CoadjointSplineBasis((zero(T), L), 12, 3; hbar = h4)))
        push!(fx,
            ("non-uniform convergence fixture, $bname, dt=0.6/16",
                () -> perturbed_state(basis), st -> T(0.6 / 16), 20))
    end
    # ε = 1e-3, the seed of the rollback and 0 B fixtures; the 1e-10 seed of the stability sweep
    # leaves V - V̄ at round-off, where every solve is trivial.
    for spline in (false, true), seed in (:A2, :orbital), ωpdt in (1.2, 3.5)
        push!(fx,
            (
                "issue #196 $(spline ? "spline" : "Fourier") N=16 seed=$seed ε=1e-3, ωp dt=$ωpdt",
                () -> k196_state(T, spline, seed; ε = T(1e-3)), st -> T(ωpdt) / ωp_of(st), 20))
    end
    T === Float64 && push!(fx, ("GEMPIC Weibel Fourier N=32 r=16 Np2=16, dt=0.25",
        weibel_state, st -> 0.25, 20))
    return fx
end

maxdiff(a, b) = maximum(abs, a .- b; init = zero(real(eltype(a))))
function state_diff(s1, s2)
    return (U = maxdiff(s1.U, s2.U), E1 = abs(s1.E1_bar - s2.E1_bar),
        E2 = maxdiff(s1.E2, s2.E2))
end

function equivalence(; nsteps = 10)
    rows = NamedTuple[]
    for T in (Float64, Float32), (name, mk, dtf, maxit) in fixtures(T), ord in (2, 4)
        st0 = mk()
        dt = dtf(st0)
        method = CoadjointMaxwellSplitting(ord; diamagnetic = true, max_iterations = maxit)
        data_d = CoadjointMaxwellWorkspace(st0).data
        data_m = lean_workspace_data(st0)
        mf = MFBuffers(T, size(st0.U, 1), size(st0.U, 2))
        sd, sm = MFStats(), MFStats()
        st_pkg = copy_state(st0)
        st_d = copy_state(st0)
        st_m = copy_state(st0)
        # Sensitivity control: the dense step from st0 with U perturbed by 2 eps(T) relative;
        # its distance from the dense run after n steps is what round-off alone does.
        st_p = copy_state(st0)
        st_p.U .*= reshape(1 .+ 2 .* eps(T) .* sign.(sin.(1:length(st_p.U))), size(st_p.U))
        stage = "package step 1"
        try
            # Package reference, to show that the dense copy is the package's step.
            coadjoint_maxwell_step!(st_pkg, method, CoadjointMaxwellWorkspace(st0), dt)
            stage = "dense step 1"
            variant_step!(st_d, method, data_d, mf, sd, dt; dense = true)
            variant_step!(st_p, method, data_d, mf, MFStats(), dt; dense = true)
            stage = "matrix-free step 1"
            variant_step!(st_m, method, data_m, mf, sm, dt; dense = false)
            stage = "steps 2..$nsteps"
            d_pkg = state_diff(st_pkg, st_d)
            d1 = state_diff(st_d, st_m)
            p1 = state_diff(st_d, st_p)
            for s in 2:nsteps
                stage = "dense step $s"
                variant_step!(st_d, method, data_d, mf, sd, dt; dense = true)
                stage = "matrix-free step $s"
                variant_step!(st_m, method, data_m, mf, sm, dt; dense = false)
                stage = "dense control step $s"
                variant_step!(st_p, method, data_d, mf, MFStats(), dt; dense = true)
            end
            dn = state_diff(st_d, st_m)
            pn = state_diff(st_d, st_p)
            kc = krylov_counts(sm)
            ks = sort(kc)
            pd, pm = picard_counts(sd), picard_counts(sm)
            row = (; T, name, ord, ωpdt = Float64(ωp_of(st0) * dt), dpkg = max(d_pkg...),
                d1, dn, p1, pn, pic_d = pd, pic_m = pm,
                pic_differ = length(pd) == length(pm) ? count(pd .!= pm) : -1,
                kmin = ks[1], kmed = ks[(length(ks) + 1) ÷ 2], kmax = ks[end],
                nsolve = length(ks), relres = sm.max_relres, floor_hits = sm.floor_hits)
            push!(rows, row)
            @printf("%-7s ord %d %-62s ωpdt %.2f | pkg-dense %.1e | 1 step ΔU %.1e ΔE1 %.1e ΔE2 %.1e | %d steps ΔU %.1e ΔE1 %.1e ΔE2 %.1e | control 1 step ΔU %.1e, %d steps ΔU %.1e ΔE1 %.1e ΔE2 %.1e | Picard dense %d..%d (Σ%d) mf %d..%d (Σ%d), substeps differing %d | Krylov %d/%d/%d over %d solves, floor rule %d | max relres %.1e\n",
                T, ord, name, row.ωpdt, row.dpkg, d1.U, d1.E1, d1.E2, nsteps, dn.U, dn.E1,
                dn.E2, p1.U, nsteps, pn.U, pn.E1, pn.E2,
                minimum(pd), maximum(pd), sum(pd), minimum(pm), maximum(pm), sum(pm),
                row.pic_differ, row.kmin, row.kmed, row.kmax, row.nsolve, row.floor_hits,
                row.relres)
        catch e
            @printf("%-7s ord %d %-62s FAIL in %s: %s\n", T, ord, name, stage,
                first(sprint(showerror, e), 300))
        end
        flush(stdout)
    end
    return rows
end

if abspath(PROGRAM_FILE) == @__FILE__
    println(
        "Julia ", VERSION, ", BLAS threads ", BLAS.get_num_threads(), ", Julia threads ",
        Threads.nthreads())
    run(`uptime`)
    equivalence()
    run(`uptime`)
end
