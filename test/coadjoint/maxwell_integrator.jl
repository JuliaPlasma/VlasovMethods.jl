using HDF5
using LinearAlgebra
using SparseArrays
using Test
using VlasovMethods
using VlasovMethods: AbstractCoadjointBasis, VlasovMethod

include("../helpers/allocations.jl")

const COADJOINT_MAXWELL_INTEGRATOR_EXPORTS = (
    :CoadjointMaxwellSplitting,
    :CoadjointMaxwellWorkspace,
    :coadjoint_maxwell_step!,
    :CoadjointMaxwellIntegrator
)

function _maxwell_test_f0(::Type{T}, L::T; alpha::T = T(0.2),
        v1_drift::T = T(0.3), v2_drift::T = T(-0.2),
        σ1::T = T(0.9), σ2::T = T(1.1)) where {T <: AbstractFloat}
    k0 = T(2) * T(π) / L
    inv_norm = inv(T(2) * T(π) * σ1 * σ2)
    return (x, v1, v2) -> begin
        xT = T(x)
        v1T = T(v1)
        v2T = T(v2)
        d1 = (v1T - v1_drift) / σ1
        d2 = (v2T - v2_drift) / σ2
        (one(T) + alpha * cos(k0 * xT) + T(0.1) * sin(T(2) * k0 * xT)) *
        exp(-T(0.5) * (d1^2 + d2^2)) * inv_norm
    end
end

function _make_perturbed_state(basis::AbstractCoadjointBasis{T};
        rmax::Int = 4, Np2::Int = 4, q::T = T(-1.3),
        A1_bar::T = T(0.18), E1_bar::T = T(-0.14),
        p2_domain::Tuple{T, T} = (T(-3.2), T(3.6))) where {T <: AbstractFloat}
    L = basis.L
    k0 = T(2) * T(π) / L
    # f0 takes v1 = p1 - q A1_bar, so this drift centres the distribution at p1 = 0.3
    f0 = _maxwell_test_f0(T, L; v1_drift = T(0.3) - q * A1_bar)
    A2_init = x -> T(0.22) * sin(k0 * T(x)) + T(0.08) * cos(T(2) * k0 * T(x))
    E2_init = x -> T(-0.15) * cos(k0 * T(x)) + T(0.07) * sin(T(2) * k0 * T(x))
    return CoadjointMaxwellState(basis, f0, p2_domain, Np2, A2_init, E2_init;
        q, A1_bar, E1_bar, rmax)
end

function _copy_maxwell_state(st::CoadjointMaxwellState)
    return CoadjointMaxwellState(
        st.basis, copy(st.U), copy(st.Λ), copy(st.p2_nodes), copy(st.p2_weights),
        copy(st.slice_ranges), copy(st.A2), copy(st.E2);
        q = st.q, A1_bar = st.A1_bar, E1_bar = st.E1_bar)
end

function _snapshot(st::CoadjointMaxwellState)
    return (U = copy(st.U), A1_bar = st.A1_bar, E1_bar = st.E1_bar,
        A2 = copy(st.A2), E2 = copy(st.E2))
end

function _matches_snapshot(st::CoadjointMaxwellState, snap)
    return st.U == snap.U &&
           st.A1_bar === snap.A1_bar &&
           st.E1_bar === snap.E1_bar &&
           st.A2 == snap.A2 &&
           st.E2 == snap.E2
end

# As `min_allocated`, with one warm-up call before disabling the garbage collector for the
# measured calls. A collection that runs inside a call adds to the call's count, so the count
# of a call that allocates enough to trigger one varies from run to run.
function _allocations_without_gc(f::F, args...) where {F}
    f(args...)
    enabled = GC.enable(false)
    try
        return min_allocated(f, args...)
    finally
        GC.enable(enabled)
    end
end

@testset "Exports and docstrings" begin
    exported = names(VlasovMethods)
    for sym in COADJOINT_MAXWELL_INTEGRATOR_EXPORTS
        @test sym in exported
        @test Base.Docs.hasdoc(VlasovMethods, sym)
    end
    @test CoadjointMaxwellIntegrator <: VlasovMethod
end

@testset "CoadjointMaxwellSplitting and CoadjointMaxwellWorkspace validation, $T" for T in (
    Float64, Float32)
    m_def = CoadjointMaxwellSplitting()
    @test m_def.order == 2
    @test m_def.diamagnetic === true
    @test m_def.tol === nothing
    @test m_def.max_iterations == 20

    m_pos = CoadjointMaxwellSplitting(4)
    @test m_pos.order == 4
    @test m_pos.diamagnetic === true
    @test m_pos.tol === nothing
    @test m_pos.max_iterations == 20

    m_kw = CoadjointMaxwellSplitting(;
        order = Int32(4), diamagnetic = false, tol = T(1e-5), max_iterations = Int32(35))
    @test m_kw.order === 4
    @test m_kw.diamagnetic === false
    @test m_kw.tol === T(1e-5)
    @test m_kw.max_iterations === 35

    m_pos_kw = CoadjointMaxwellSplitting(
        2; diamagnetic = false, tol = zero(T), max_iterations = 1)
    @test m_pos_kw.order == 2
    @test m_pos_kw.diamagnetic === false
    @test m_pos_kw.tol === zero(T)
    @test m_pos_kw.max_iterations == 1

    m_max_it = CoadjointMaxwellSplitting(2; max_iterations = typemax(Int32))
    @test m_max_it.max_iterations == Int(typemax(Int32))

    for bad_order in (-2, 0, 1, 3, 6, true, false)
        @test_throws r"^ArgumentError: CoadjointMaxwellSplitting: order must be 2 or 4" CoadjointMaxwellSplitting(bad_order)
        @test_throws r"^ArgumentError: CoadjointMaxwellSplitting: order must be 2 or 4" CoadjointMaxwellSplitting(;
            order = bad_order)
    end

    for bad_tol in (-T(1e-6), T(NaN), T(Inf), -T(Inf), true, false)
        @test_throws r"^ArgumentError: CoadjointMaxwellSplitting: tol must be finite and ≥ 0" CoadjointMaxwellSplitting(
            2; tol = bad_tol)
    end

    for bad_it in (-5, 0, Int64(typemax(Int32)) + 1, typemax(Int64), true, false)
        @test_throws r"^ArgumentError: CoadjointMaxwellSplitting: max_iterations must lie in" CoadjointMaxwellSplitting(
            2; max_iterations = bad_it)
    end

    L = T(4π)
    N = 12
    hbar = coadjoint_hbar(L, T(4.0), 4)
    fb = CoadjointFourierBasis((zero(T), L), N; hbar)
    sb = CoadjointSplineBasis((zero(T), L), N, 3; hbar)

    for basis in (fb, sb)
        st = _make_perturbed_state(basis; rmax = 4, Np2 = 3)
        ws = CoadjointMaxwellWorkspace(st)
        @test ws isa CoadjointMaxwellWorkspace
        @test isconcretetype(typeof(ws))
        @test all(f -> isconcretetype(fieldtype(typeof(ws), f)), fieldnames(typeof(ws)))
        @test all(
            f -> isconcretetype(fieldtype(typeof(ws.data), f)), fieldnames(typeof(ws.data)))
        if basis isa CoadjointFourierBasis
            @test !hasfield(typeof(ws.data), :n)
        else
            @test !hasfield(typeof(ws.data), :rhs_pois)
        end
        @test ws.basis === basis
        @test ws.q === st.q
        @test ws.n_cols == size(st.U, 2)
        @test ws.p2_nodes == st.p2_nodes && ws.p2_nodes !== st.p2_nodes
        @test ws.p2_weights == st.p2_weights && ws.p2_weights !== st.p2_weights
        @test ws.slice_ranges == st.slice_ranges && ws.slice_ranges !== st.slice_ranges

        # A resized state vector is refused by CoadjointMaxwellWorkspace
        st_bad_a2 = _copy_maxwell_state(st)
        push!(st_bad_a2.A2, zero(T))
        @test_throws r"^DimensionMismatch: CoadjointMaxwellWorkspace: st\.A2 has length" CoadjointMaxwellWorkspace(st_bad_a2)
    end
end

@testset "Step-time validation guards and zero step, $T" for T in (Float64, Float32)
    other_T = T === Float64 ? Float32 : Float64
    L = T(4π)
    N = 12
    rmax = 4
    Np2 = 3
    hbar = coadjoint_hbar(L, T(4.0), rmax)

    fb = CoadjointFourierBasis((zero(T), L), N; hbar)
    sb = CoadjointSplineBasis((zero(T), L), N, 3; hbar)
    stf = _make_perturbed_state(fb; rmax, Np2)
    sts = _make_perturbed_state(sb; rmax, Np2)
    ws_f = CoadjointMaxwellWorkspace(stf)
    ws_s = CoadjointMaxwellWorkspace(sts)
    method = CoadjointMaxwellSplitting(2)

    for (st, ws, is_spline) in ((stf, ws_f, false), (sts, ws_s, true))
        snap = _snapshot(st)
        other_kind_ws = is_spline ? ws_f : ws_s

        # Basis kind mismatch (also caught when τ == 0)
        @test_throws r"^ArgumentError: coadjoint_maxwell_step!: workspace basis kind" coadjoint_maxwell_step!(
            st, method, other_kind_ws, T(0.1))
        @test _matches_snapshot(st, snap)

        @test_throws r"^ArgumentError: coadjoint_maxwell_step!: workspace basis kind" coadjoint_maxwell_step!(
            st, method, other_kind_ws, zero(T))
        @test _matches_snapshot(st, snap)

        # Element type mismatch
        b_other_T = is_spline ?
                    CoadjointSplineBasis((zero(other_T), other_T(L)), N, 3; hbar = other_T(hbar)) :
                    CoadjointFourierBasis((zero(other_T), other_T(L)), N; hbar = other_T(hbar))
        st_other_T = _make_perturbed_state(b_other_T; rmax, Np2,
            q = other_T(st.q), A1_bar = other_T(st.A1_bar), E1_bar = other_T(st.E1_bar),
            p2_domain = (other_T(-3.2), other_T(3.6)))
        ws_other_T = CoadjointMaxwellWorkspace(st_other_T)
        @test_throws r"^ArgumentError: coadjoint_maxwell_step!: workspace element type" coadjoint_maxwell_step!(
            st, method, ws_other_T, T(0.1))
        @test _matches_snapshot(st, snap)

        # Basis length N mismatch
        b_other_N = is_spline ?
                    CoadjointSplineBasis((zero(T), L), N + 2, 3; hbar) :
                    CoadjointFourierBasis((zero(T), L), N + 2; hbar)
        ws_other_N = CoadjointMaxwellWorkspace(_make_perturbed_state(b_other_N; rmax, Np2))
        @test_throws r"^ArgumentError: coadjoint_maxwell_step!: workspace basis length" coadjoint_maxwell_step!(
            st, method, ws_other_N, T(0.1))
        @test _matches_snapshot(st, snap)

        # Domain mismatch (shifted and rescaled)
        for bad_dom in ((-L / T(2), L / T(2)), (zero(T), T(2) * L))
            b_other_dom = is_spline ?
                          CoadjointSplineBasis(bad_dom, N, 3; hbar) :
                          CoadjointFourierBasis(bad_dom, N; hbar)
            ws_other_dom = CoadjointMaxwellWorkspace(
                _make_perturbed_state(b_other_dom; rmax, Np2))
            @test_throws r"^ArgumentError: coadjoint_maxwell_step!: workspace domain" coadjoint_maxwell_step!(
                st, method, ws_other_dom, T(0.1))
            @test _matches_snapshot(st, snap)
        end

        # hbar mismatch
        b_other_h = is_spline ?
                    CoadjointSplineBasis((zero(T), L), N, 3; hbar = T(1.5) * hbar) :
                    CoadjointFourierBasis((zero(T), L), N; hbar = T(1.5) * hbar)
        ws_other_h = CoadjointMaxwellWorkspace(_make_perturbed_state(b_other_h; rmax, Np2))
        @test_throws r"^ArgumentError: coadjoint_maxwell_step!: workspace hbar" coadjoint_maxwell_step!(
            st, method, ws_other_h, T(0.1))
        @test _matches_snapshot(st, snap)

        # Spline degree mismatch
        if is_spline
            b_deg1 = CoadjointSplineBasis((zero(T), L), N, 1; hbar)
            ws_deg1 = CoadjointMaxwellWorkspace(_make_perturbed_state(b_deg1; rmax, Np2))
            @test_throws r"^ArgumentError: coadjoint_maxwell_step!: workspace spline degree" coadjoint_maxwell_step!(
                st, method, ws_deg1, T(0.1))
            @test _matches_snapshot(st, snap)
        end

        # Charge q mismatch
        st_other_q = CoadjointMaxwellState(
            st.basis, copy(st.U), copy(st.Λ), copy(st.p2_nodes), copy(st.p2_weights),
            copy(st.slice_ranges), copy(st.A2), copy(st.E2);
            q = T(0.7), A1_bar = st.A1_bar, E1_bar = st.E1_bar)
        @test_throws r"^ArgumentError: coadjoint_maxwell_step!: workspace charge q" coadjoint_maxwell_step!(
            st, method, CoadjointMaxwellWorkspace(st_other_q), T(0.1))
        @test _matches_snapshot(st, snap)

        # p2_nodes mismatch
        p2n_alt = copy(st.p2_nodes)
        p2n_alt[1] += T(0.25)
        st_other_p2n = CoadjointMaxwellState(
            st.basis, copy(st.U), copy(st.Λ), p2n_alt, copy(st.p2_weights),
            copy(st.slice_ranges), copy(st.A2), copy(st.E2);
            q = st.q, A1_bar = st.A1_bar, E1_bar = st.E1_bar)
        @test_throws r"^ArgumentError: coadjoint_maxwell_step!: workspace p2_nodes" coadjoint_maxwell_step!(
            st, method, CoadjointMaxwellWorkspace(st_other_p2n), T(0.1))
        @test _matches_snapshot(st, snap)

        # p2_weights mismatch
        p2w_alt = copy(st.p2_weights)
        p2w_alt[1] *= T(1.5)
        st_other_p2w = CoadjointMaxwellState(
            st.basis, copy(st.U), copy(st.Λ), copy(st.p2_nodes), p2w_alt,
            copy(st.slice_ranges), copy(st.A2), copy(st.E2);
            q = st.q, A1_bar = st.A1_bar, E1_bar = st.E1_bar)
        @test_throws r"^ArgumentError: coadjoint_maxwell_step!: workspace p2_weights" coadjoint_maxwell_step!(
            st, method, CoadjointMaxwellWorkspace(st_other_p2w), T(0.1))
        @test _matches_snapshot(st, snap)

        # slice_ranges mismatch (same total column count, different split)
        R_tot = size(st.U, 2)
        sr_alt = UnitRange{Int}[1:1, 2:3, 4:R_tot]
        @assert sr_alt != st.slice_ranges
        st_other_sr = CoadjointMaxwellState(
            st.basis, copy(st.U), copy(st.Λ), copy(st.p2_nodes), copy(st.p2_weights),
            sr_alt, copy(st.A2), copy(st.E2);
            q = st.q, A1_bar = st.A1_bar, E1_bar = st.E1_bar)
        @test_throws r"^ArgumentError: coadjoint_maxwell_step!: workspace slice_ranges" coadjoint_maxwell_step!(
            st, method, CoadjointMaxwellWorkspace(st_other_sr), T(0.1))
        @test _matches_snapshot(st, snap)

        # Column count size(st.U, 2) mismatch
        st_other_cols = _make_perturbed_state(st.basis; rmax = rmax - 1, Np2)
        @test_throws r"^ArgumentError: coadjoint_maxwell_step!: workspace column count" coadjoint_maxwell_step!(
            st, method, CoadjointMaxwellWorkspace(st_other_cols), T(0.1))
        @test _matches_snapshot(st, snap)

        # Non-finite τ
        for bad_τ in (T(NaN), T(Inf), -T(Inf))
            @test_throws r"^ArgumentError: the step τ is not finite" coadjoint_maxwell_step!(
                st, method, ws, bad_τ)
            @test _matches_snapshot(st, snap)
        end
        if T === Float32
            err_τ = try
                coadjoint_maxwell_step!(st, method, ws, 1.0e300)
                nothing
            catch e
                e
            end
            @test err_τ isa ArgumentError
            @test occursin("1.0e300", sprint(showerror, err_τ))
            @test _matches_snapshot(st, snap)

            m_ovf_tol = CoadjointMaxwellSplitting(2; tol = 1.0e39)
            @test_throws r"^ArgumentError: coadjoint_maxwell_step!: tol must convert to a finite" coadjoint_maxwell_step!(
                st, m_ovf_tol, ws, T(0.1))
            @test _matches_snapshot(st, snap)
        end

        # Non-finite state fields (all 6 fields) and negative Λ
        st_bad_u = _copy_maxwell_state(st)
        st_bad_u.U[2, 1] = Complex{T}(T(NaN), zero(T))
        @test_throws r"^ArgumentError: coadjoint_maxwell_step!: st\.U contains non-finite" coadjoint_maxwell_step!(
            st_bad_u, method, ws, T(0.1))
        @test isnan(real(st_bad_u.U[2, 1])) &&
              all(idx -> idx == CartesianIndex(2, 1) || st_bad_u.U[idx] == snap.U[idx],
                  CartesianIndices(st_bad_u.U)) &&
              st_bad_u.A1_bar === snap.A1_bar && st_bad_u.E1_bar === snap.E1_bar &&
              st_bad_u.A2 == snap.A2 && st_bad_u.E2 == snap.E2

        st_bad_l = _copy_maxwell_state(st)
        st_bad_l.Λ[1] = T(Inf)
        @test_throws r"^ArgumentError: coadjoint_maxwell_step!: st\.Λ contains non-finite" coadjoint_maxwell_step!(
            st_bad_l, method, ws, T(0.1))
        @test _matches_snapshot(st_bad_l, snap)

        st_neg_l = _copy_maxwell_state(st)
        st_neg_l.Λ[1] = -T(1e-3)
        @test_throws r"^ArgumentError: coadjoint_maxwell_step!: st\.Λ entries must be non-negative" coadjoint_maxwell_step!(
            st_neg_l, method, ws, T(0.1))
        @test _matches_snapshot(st_neg_l, snap)

        st_bad_a1 = _copy_maxwell_state(st)
        st_bad_a1.A1_bar = T(NaN)
        @test_throws r"^ArgumentError: coadjoint_maxwell_step!: st\.A1_bar is not finite" coadjoint_maxwell_step!(
            st_bad_a1, method, ws, T(0.1))
        @test st_bad_a1.U == snap.U && isnan(st_bad_a1.A1_bar) &&
              st_bad_a1.E1_bar === snap.E1_bar &&
              st_bad_a1.A2 == snap.A2 && st_bad_a1.E2 == snap.E2

        st_bad_e1 = _copy_maxwell_state(st)
        st_bad_e1.E1_bar = -T(Inf)
        @test_throws r"^ArgumentError: coadjoint_maxwell_step!: st\.E1_bar is not finite" coadjoint_maxwell_step!(
            st_bad_e1, method, ws, T(0.1))
        @test st_bad_e1.U == snap.U && st_bad_e1.A1_bar === snap.A1_bar &&
              st_bad_e1.E1_bar === -T(Inf) &&
              st_bad_e1.A2 == snap.A2 && st_bad_e1.E2 == snap.E2

        st_bad_a2 = _copy_maxwell_state(st)
        st_bad_a2.A2[1] = T(Inf)
        @test_throws r"^ArgumentError: coadjoint_maxwell_step!: st\.A2 contains non-finite" coadjoint_maxwell_step!(
            st_bad_a2, method, ws, T(0.1))
        @test st_bad_a2.U == snap.U && st_bad_a2.A1_bar === snap.A1_bar &&
              st_bad_a2.E1_bar === snap.E1_bar &&
              st_bad_a2.A2[1] === T(Inf) && st_bad_a2.A2[2:end] == snap.A2[2:end] &&
              st_bad_a2.E2 == snap.E2

        st_bad_e2 = _copy_maxwell_state(st)
        st_bad_e2.E2[1] = T(NaN)
        @test_throws r"^ArgumentError: coadjoint_maxwell_step!: st\.E2 contains non-finite" coadjoint_maxwell_step!(
            st_bad_e2, method, ws, T(0.1))
        @test st_bad_e2.U == snap.U && st_bad_e2.A1_bar === snap.A1_bar &&
              st_bad_e2.E1_bar === snap.E1_bar && st_bad_e2.A2 == snap.A2 &&
              isnan(st_bad_e2.E2[1]) && st_bad_e2.E2[2:end] == snap.E2[2:end]

        # Resized state vectors -> DimensionMismatch
        st_sh_l = _copy_maxwell_state(st)
        push!(st_sh_l.Λ, zero(T))
        @test_throws r"^DimensionMismatch: coadjoint_maxwell_step!: st\.Λ has length" coadjoint_maxwell_step!(
            st_sh_l, method, ws, T(0.1))

        st_sh_a2 = _copy_maxwell_state(st)
        push!(st_sh_a2.A2, zero(T))
        @test_throws r"^DimensionMismatch: coadjoint_maxwell_step!: st\.A2 has length" coadjoint_maxwell_step!(
            st_sh_a2, method, ws, T(0.1))

        st_sh_e2 = _copy_maxwell_state(st)
        push!(st_sh_e2.E2, zero(T))
        @test_throws r"^DimensionMismatch: coadjoint_maxwell_step!: st\.E2 has length" coadjoint_maxwell_step!(
            st_sh_e2, method, ws, T(0.1))

        # Zero step returns st unchanged for both orders and both diamagnetic modes
        for ord in (2, 4), dia in (true, false), z in (zero(T), -zero(T))
            ret = coadjoint_maxwell_step!(
                st, CoadjointMaxwellSplitting(ord; diamagnetic = dia), ws, z)
            @test ret === st
            @test _matches_snapshot(st, snap)
        end

        # Hostile tiny positive steps stay finite and orthonormal
        for tiny_τ in (nextfloat(zero(T)), floatmin(T), eps(T))
            st_tiny = _copy_maxwell_state(st)
            coadjoint_maxwell_step!(st_tiny, method, ws, tiny_τ)
            @test all(isfinite, st_tiny.U)
            @test isfinite(st_tiny.A1_bar) && isfinite(st_tiny.E1_bar)
            @test all(isfinite, st_tiny.A2) && all(isfinite, st_tiny.E2)
            @test coadjoint_maxwell_invariants(st_tiny).max_orthonormality_error <=
                  (T === Float64 ? 1e-12 : 1.0f-4)
        end
    end
end

@testset "Temporal convergence order (Float64)" begin
    L = 4π
    T_final = 0.6
    fb = CoadjointFourierBasis((0.0, L), 16; hbar = coadjoint_hbar(L, 4.0, 4))
    sb = CoadjointSplineBasis((0.0, L), 12, 3; hbar = coadjoint_hbar(L, 4.0, 4))

    for basis in (fb, sb)
        st0 = _make_perturbed_state(basis; rmax = 4, Np2 = 4)
        inv0 = coadjoint_maxwell_invariants(st0)
        H0 = inv0.energy
        ws = CoadjointMaxwellWorkspace(st0)
        U0 = copy(st0.U)

        # Cross-check diamagnetic=true (implicit plasma step) and diamagnetic=false (explicit
        # split) converge to the same state; at 64 steps each is within 2e-7 of the converged
        # state.
        st_dia_ref = _copy_maxwell_state(st0)
        st_nodia_ref = _copy_maxwell_state(st0)
        m4_dia_ref = CoadjointMaxwellSplitting(
            4; diamagnetic = true, tol = 1e-14, max_iterations = 40)
        m4_nodia_ref = CoadjointMaxwellSplitting(
            4; diamagnetic = false, tol = 1e-14, max_iterations = 40)
        for _ in 1:64
            coadjoint_maxwell_step!(st_dia_ref, m4_dia_ref, ws, T_final / 64)
            coadjoint_maxwell_step!(st_nodia_ref, m4_nodia_ref, ws, T_final / 64)
        end
        @test norm(st_dia_ref.U - st_nodia_ref.U) / norm(st_dia_ref.U) < 1e-6
        @test norm(st_dia_ref.E2 - st_nodia_ref.E2) / norm(st_dia_ref.E2) < 1e-6
        @test abs(st_dia_ref.E1_bar - st_nodia_ref.E1_bar) < 1e-6

        for dia in (true, false)
            # Order 2: halving dt reduces max|ΔH / H0| at rate 2.0 ± 0.15
            m2 = CoadjointMaxwellSplitting(
                2; diamagnetic = dia, tol = 1e-14, max_iterations = 40)
            edrifts_2 = Float64[]
            for ns in (6, 12, 24)
                st = _copy_maxwell_state(st0)
                dt = T_final / ns
                max_dH = 0.0
                for _ in 1:ns
                    coadjoint_maxwell_step!(st, m2, ws, dt)
                    dH = abs(coadjoint_maxwell_invariants(st).energy - H0) / abs(H0)
                    max_dH = max(max_dH, dH)
                end
                @test norm(st.U - U0) > 1e-3
                push!(edrifts_2, max_dH)
            end
            for i in 1:(length(edrifts_2) - 1)
                rate = log2(edrifts_2[i] / edrifts_2[i + 1])
                @test 1.85 <= rate <= 2.15
            end

            # Order 4: halving dt reduces max|ΔH / H0| at rate 4.0 ± 0.25. The implicit plasma
            # step of diamagnetic=true reaches its asymptotic rate from 16 steps on.
            m4 = CoadjointMaxwellSplitting(
                4; diamagnetic = dia, tol = 1e-14, max_iterations = 40)
            edrifts_4 = Float64[]
            for ns in (dia ? (16, 32, 64) : (4, 8, 16))
                st = _copy_maxwell_state(st0)
                dt = T_final / ns
                max_dH = 0.0
                for _ in 1:ns
                    coadjoint_maxwell_step!(st, m4, ws, dt)
                    dH = abs(coadjoint_maxwell_invariants(st).energy - H0) / abs(H0)
                    max_dH = max(max_dH, dH)
                end
                @test norm(st.U - U0) > 1e-3
                push!(edrifts_4, max_dH)
            end
            for i in 1:(length(edrifts_4) - 1)
                rate = log2(edrifts_4[i] / edrifts_4[i + 1])
                @test 3.75 <= rate <= 4.25
            end
            @test edrifts_4[end] < edrifts_2[end] / 20
        end
    end
end

@testset "Conservation, time-reversibility, dynamic Λ, and 0 B Fourier allocation, $T" for T in (
    Float64, Float32)
    L = T(4π)
    N = 16
    rmax = 4
    Np2 = 4
    hbar = coadjoint_hbar(L, T(4.0), rmax)
    tol_inv = T === Float64 ? 1e-12 : 1.0f-4
    # The implicit plasma step of diamagnetic=true is reversible up to its Picard tolerance,
    # 64 eps(T) per substep; 6 steps of up to 3 substeps give 18 * 64 eps(T) = 1.4e-4 in Float32.
    # The explicit split of diamagnetic=false keeps the bound 1e-5 in Float32.
    tol_rev_dia = T === Float64 ? 1e-12 : T(18 * 64) * eps(T)
    tol_rev_exp = T === Float64 ? 1e-12 : 1.0f-5
    τ = T(0.12)

    bases = (
        (CoadjointFourierBasis((zero(T), L), N; hbar), true),
        (CoadjointFourierBasis((-L / T(2), L / T(2)), N; hbar), true),
        (CoadjointSplineBasis((zero(T), L), N, 3; hbar), false),
        (CoadjointSplineBasis((-L / T(2), L / T(2)), N, 2; hbar), false)
    )

    for (basis, is_fourier) in bases
        st0 = _make_perturbed_state(basis; rmax, Np2)
        ws = CoadjointMaxwellWorkspace(st0)
        inv0 = coadjoint_maxwell_invariants(st0)

        for ord in (2, 4), dia in (true, false)

            method = CoadjointMaxwellSplitting(ord; diamagnetic = dia)
            tol_rev = dia ? tol_rev_dia : tol_rev_exp
            st = _copy_maxwell_state(st0)

            for _ in 1:4
                ret = coadjoint_maxwell_step!(st, method, ws, τ)
                @test ret === st
            end

            @test eltype(st) === T
            @test norm(st.U - st0.U) > T(1e-3)
            @test st.A1_bar != st0.A1_bar && st.E1_bar != st0.E1_bar
            @test norm(st.A2 - st0.A2) > T(1e-4) && norm(st.E2 - st0.E2) > T(1e-4)

            inv1 = coadjoint_maxwell_invariants(st)
            @test inv1.mass isa T
            @test abs(inv1.mass - inv0.mass) / inv0.mass <= tol_inv
            @test abs(inv1.purity_casimir - inv0.purity_casimir) /
                  inv0.purity_casimir <= tol_inv
            @test abs(inv1.momentum_y_canonical - inv0.momentum_y_canonical) <=
                  tol_inv * max(abs(inv0.momentum_y_canonical), inv0.mass)
            @test inv1.max_orthonormality_error <= tol_inv

            # Time-reversibility: forward 3 steps +dt then backward 3 steps -dt
            st_rev = _copy_maxwell_state(st0)
            for _ in 1:3
                coadjoint_maxwell_step!(st_rev, method, ws, τ)
            end
            for _ in 1:3
                coadjoint_maxwell_step!(st_rev, method, ws, -τ)
            end
            @test norm(st_rev.U - st0.U) / norm(st0.U) < tol_rev
            @test abs(st_rev.A1_bar - st0.A1_bar) < tol_rev
            @test abs(st_rev.E1_bar - st0.E1_bar) < tol_rev
            @test norm(st_rev.A2 - st0.A2) / norm(st0.A2) < tol_rev
            @test norm(st_rev.E2 - st0.E2) / norm(st0.E2) < tol_rev
        end

        # 3-argument convenience form matches 4-argument form
        st_a = _copy_maxwell_state(st0)
        st_b = _copy_maxwell_state(st0)
        m2 = CoadjointMaxwellSplitting(2)
        coadjoint_maxwell_step!(st_a, m2, ws, τ)
        coadjoint_maxwell_step!(st_b, m2, τ)
        @test isapprox(st_a.U, st_b.U; rtol = 8 * eps(T), atol = 8 * eps(T))
        @test isapprox(st_a.A1_bar, st_b.A1_bar; rtol = 8 * eps(T), atol = 8 * eps(T))
        @test isapprox(st_a.E1_bar, st_b.E1_bar; rtol = 8 * eps(T), atol = 8 * eps(T))
        @test isapprox(st_a.A2, st_b.A2; rtol = 8 * eps(T), atol = 8 * eps(T))
        @test isapprox(st_a.E2, st_b.E2; rtol = 8 * eps(T), atol = 8 * eps(T))

        # Dynamic ωp2: mutating st.Λ between steps with reused ws matches a fresh workspace
        st_dyn1 = _copy_maxwell_state(st0)
        st_dyn2 = _copy_maxwell_state(st0)
        st_dyn1.Λ .*= T(2.5)
        st_dyn2.Λ .*= T(2.5)
        ws_fresh = CoadjointMaxwellWorkspace(st_dyn2)
        coadjoint_maxwell_step!(st_dyn1, m2, ws, τ)
        coadjoint_maxwell_step!(st_dyn2, m2, ws_fresh, τ)
        @test isapprox(st_dyn1.U, st_dyn2.U; rtol = 8 * eps(T), atol = 8 * eps(T))
        @test isapprox(st_dyn1.A1_bar, st_dyn2.A1_bar; rtol = 8 * eps(T), atol = 8 * eps(T))
        @test isapprox(st_dyn1.E1_bar, st_dyn2.E1_bar; rtol = 8 * eps(T), atol = 8 * eps(T))
        @test isapprox(st_dyn1.A2, st_dyn2.A2; rtol = 8 * eps(T), atol = 8 * eps(T))
        @test isapprox(st_dyn1.E2, st_dyn2.E2; rtol = 8 * eps(T), atol = 8 * eps(T))

        # 0 B warm-call allocation on Fourier basis at two sizes (with positive control and unequal slices)
        if is_fourier && basis.domain == (zero(T), L)
            @test min_allocated(collect, st0.A2) > 0
            if Base.JLOptions().check_bounds != 1
                # skipped where a run forces --check-bounds=yes
                for ord in (2, 4), dia in (true, false)

                    m_alloc = CoadjointMaxwellSplitting(ord; diamagnetic = dia)
                    st_alloc = _copy_maxwell_state(st0)
                    @test min_allocated(
                        coadjoint_maxwell_step!, st_alloc, m_alloc, ws, τ) == 0
                end

                fb2 = CoadjointFourierBasis((zero(T), L), 32; hbar = coadjoint_hbar(L, T(4.0), 4))
                sr2 = UnitRange{Int}[1:2, 3:5, 6:9]
                R2 = 9
                U2 = zeros(Complex{T}, 32, R2)
                for rng in sr2
                    for (j, c) in enumerate(rng)
                        U2[j, c] = one(Complex{T})
                    end
                end
                st2 = CoadjointMaxwellState(fb2, U2, fill(T(0.1), R2),
                    T[-T(1.2), zero(T), T(1.5)], T[T(0.5), T(0.6), T(0.4)], sr2,
                    T[T(0.1) * sin(T(2) * T(π) * x / L) for x in fb2.x],
                    T[T(-0.08) * cos(T(2) * T(π) * x / L) for x in fb2.x];
                    q = T(-1.3), A1_bar = T(0.12), E1_bar = T(-0.09))
                ws2 = CoadjointMaxwellWorkspace(st2)
                for ord in (2, 4), dia in (true, false)

                    m_alloc2 = CoadjointMaxwellSplitting(ord; diamagnetic = dia)
                    st_alloc2 = _copy_maxwell_state(st2)
                    @test min_allocated(
                        coadjoint_maxwell_step!, st_alloc2, m_alloc2, ws2, τ) == 0
                end
            end
        end
    end

    # High-mass spatially uniform spline state (ϕ ≈ 0, A2 != 0): phi_floor prevents Picard stall
    let N_u = 12, hbar_u = coadjoint_hbar(L, T(4.0), 4),
        sb_u = CoadjointSplineBasis((zero(T), L), N_u, 3; hbar = hbar_u),
        k0_u = T(2) * T(π) / L, s_mass = T === Float64 ? 1.0e12 : 1.0f7,
        dt_u = T === Float64 ? 1.0e-5 : 1.0f-6,
        f0_u = (x, v1, v2) -> s_mass * exp(-T(0.5) * (T(v1)^2 + T(v2)^2)) / (T(2) * T(π)),
        st_u = CoadjointMaxwellState(
            sb_u, f0_u, (T(-3.2), T(3.6)), 4, x -> T(0.2) * sin(k0_u * T(x)), x -> zero(T);
            q = T(-1.3), A1_bar = zero(T), E1_bar = zero(T), rmax = 4),
        ws_u = CoadjointMaxwellWorkspace(st_u), inv0_u = coadjoint_maxwell_invariants(st_u)

        coadjoint_maxwell_step!(
            st_u, CoadjointMaxwellSplitting(2; diamagnetic = false), ws_u, dt_u)
        @test all(isfinite, st_u.U) && all(isfinite, st_u.A2) && all(isfinite, st_u.E2)
        inv1_u = coadjoint_maxwell_invariants(st_u)
        @test abs(inv1_u.mass - inv0_u.mass) / inv0_u.mass <= tol_inv
        @test inv1_u.max_orthonormality_error <= tol_inv
    end

    # Small-domain Float32 spline workspace ω_em = sqrt(K_eig) / sqrt(M_eig) avoids premature Inf32
    if T === Float32
        sb_sm = CoadjointSplineBasis((0.0f0, 1.0f-20), 8, 3; hbar = 1.0f-20)
        st_sm = CoadjointMaxwellState(sb_sm,
            fill(ComplexF32(inv(sqrt(sum(sb_sm.M)))), 8, 1),
            Float32[1.0f0], Float32[0.0f0], Float32[1.0f0], [1:1],
            Float32[1.0f-25 * sin(Float32(i)) for i in 1:8], zeros(Float32, 8))
        ws_sm = CoadjointMaxwellWorkspace(st_sm)
        @test all(isfinite, ws_sm.data.ω_em)
        coadjoint_maxwell_step!(st_sm, CoadjointMaxwellSplitting(2), ws_sm, 1.0f-22)
        @test all(isfinite, st_sm.U) && all(isfinite, st_sm.A2) && all(isfinite, st_sm.E2)
    end
end

@testset "Analytical EM wave, longitudinal drift, transverse kick, and 1D2V->1D1V reduction, $T" for T in (
    Float64, Float32)
    L = T(4π)
    N = 32
    k1 = T(2) * T(π) / L
    k2 = T(2) * k1
    τ = T(0.4)
    tol_exact = T === Float64 ? 1e-12 : 1.0f-5

    fb = CoadjointFourierBasis((zero(T), L), N; hbar = T(0.7))
    sb = CoadjointSplineBasis((zero(T), L), N, 3; hbar = T(0.7))

    # 1. Vacuum EM wave (Λ = 0): exact analytical (A2, E2) evolution on Fourier
    a0 = T(0.35)
    U_unit = zeros(Complex{T}, N, 1)
    U_unit[1, 1] = one(Complex{T})
    A2_0 = T[a0 * cos(k1 * x) for x in fb.x]
    E2_0 = zeros(T, N)
    st_em = CoadjointMaxwellState(
        fb, U_unit, T[zero(T)], T[zero(T)], T[one(T)], [1:1], A2_0, E2_0; q = -one(T))
    coadjoint_maxwell_step!(st_em, CoadjointMaxwellSplitting(2), τ)
    A2_exact = T[a0 * cos(k1 * τ) * cos(k1 * x) for x in fb.x]
    E2_exact = T[a0 * k1 * sin(k1 * τ) * cos(k1 * x) for x in fb.x]
    @test norm(st_em.A2 - A2_exact) / norm(A2_exact) < tol_exact
    @test norm(st_em.E2 - E2_exact) / norm(E2_exact) < tol_exact

    # 2. Free-streaming wavepacket with nonzero A1_bar (Λ = 0, A2 = E2 = 0): exact phase & +x drift
    A1_0 = T(0.3)
    q_drift = T(-1.2)
    c1, c2 = Complex{T}(T(0.8)), Complex{T}(T(0.6))
    ψ0 = Complex{T}[c1 * cis(k1 * x) + c2 * cis(k2 * x) for x in fb.x]
    ψ0 ./= norm(ψ0)
    st_drift = CoadjointMaxwellState(fb, reshape(copy(ψ0), N, 1), T[zero(T)],
        T[zero(T)], T[one(T)], [1:1], zeros(T, N), zeros(T, N);
        q = q_drift, A1_bar = A1_0, E1_bar = zero(T))
    coadjoint_maxwell_step!(st_drift, CoadjointMaxwellSplitting(4), τ)
    v1_k1 = fb.hbar * k1 - q_drift * A1_0
    v1_k2 = fb.hbar * k2 - q_drift * A1_0
    nrm = norm(Complex{T}[c1 * cis(k1 * x) + c2 * cis(k2 * x) for x in fb.x])
    ψ_exact = Complex{T}[(c1 / nrm) * cis(k1 * x - τ * (v1_k1^2 / (T(2) * fb.hbar))) +
                         (c2 / nrm) * cis(k2 * x - τ * (v1_k2^2 / (T(2) * fb.hbar)))
                         for x in fb.x]
    @test norm(st_drift.U[:, 1] - ψ_exact) / norm(ψ_exact) < tol_exact
    circular_center(ψ) = angle(sum(abs2(ψ[j]) * cis(k1 * fb.x[j]) for j in 1:N)) / k1
    v_group = (v1_k1 + v1_k2) / T(2)
    @test isapprox(circular_center(st_drift.U[:, 1]), v_group * τ; rtol = tol_exact)

    # 3. Pure transverse potential phase sign check (uniform U_0 = 1/√N, static A2, E2 = 0, small τ)
    ψ_uni = fill(Complex{T}(inv(sqrt(T(N)))), N, 1)
    p2_val = T(1.3)
    A2_const = fill(T(0.4), N)
    st_v = CoadjointMaxwellState(fb, copy(ψ_uni), T[zero(T)], T[p2_val], T[one(T)], [1:1],
        A2_const, zeros(T, N); q = -one(T))
    coadjoint_maxwell_step!(st_v, CoadjointMaxwellSplitting(2), τ)
    V_const = T(0.5) * (p2_val - (-one(T)) * T(0.4))^2
    ψ_v_exact = ψ_uni .* cis(-τ * V_const / fb.hbar)
    @test norm(st_v.U - ψ_v_exact) / norm(ψ_v_exact) < tol_exact

    # 4. 1D2V -> 1D1V nonlinear Landau damping reduction (B3 = E2 = 0). The explicit split of
    # diamagnetic=false is the split of CoadjointSplitting and matches its energy; the implicit
    # plasma step of diamagnetic=true keeps B3 = E2 = 0.
    r_ld = 6
    hbar_ld = coadjoint_hbar(L, T(4.0), r_ld)
    fb_ld = CoadjointFourierBasis((zero(T), L), 32; hbar = hbar_ld)
    f_ld_1d = (x, v1) -> (one(T) + T(0.25) * cos(T(0.5) * T(x))) *
                         exp(-T(0.5) * T(v1)^2) / sqrt(T(2) * T(π))
    f_ld_2d = (x, v1, v2) -> f_ld_1d(x, v1) * exp(-T(0.5) * T(v2)^2) / sqrt(T(2) * T(π))
    d1d = CoadjointOrbitDistribution(fb_ld, f_ld_1d; rmax = r_ld)
    st2d = CoadjointMaxwellState(
        fb_ld, f_ld_2d, (T(-5.0), T(5.0)), 12, x -> zero(T), x -> zero(T);
        q = -one(T), rmax = r_ld)
    ws1d = CoadjointWorkspace(d1d)
    ws2d = CoadjointMaxwellWorkspace(st2d)
    m1d = CoadjointSplitting(4)
    m2d = CoadjointMaxwellSplitting(4; diamagnetic = false)
    st2d_dia = CoadjointMaxwellState(
        fb_ld, f_ld_2d, (T(-5.0), T(5.0)), 12, x -> zero(T), x -> zero(T);
        q = -one(T), rmax = r_ld)
    dt_ld = T(0.1)
    for _ in 1:20
        coadjoint_step!(d1d, m1d, ws1d, dt_ld)
        coadjoint_maxwell_step!(st2d, m2d, ws2d, dt_ld)
        coadjoint_maxwell_step!(st2d_dia, CoadjointMaxwellSplitting(4), ws2d, dt_ld)
    end
    fields2d = coadjoint_maxwell_fields(st2d)
    inv1d = coadjoint_invariants(d1d)
    inv2d = coadjoint_maxwell_invariants(st2d)
    tol_zero_field = T === Float64 ? 1e-13 : 1.0f-6
    @test maximum(abs, fields2d.B3) < tol_zero_field
    @test maximum(abs, fields2d.E2) < tol_zero_field
    @test abs(inv2d.energy_E1 - inv1d.energy_potential) < T(1e-5)
    fields2d_dia = coadjoint_maxwell_fields(st2d_dia)
    @test maximum(abs, fields2d_dia.B3) < tol_zero_field
    @test maximum(abs, fields2d_dia.E2) < tol_zero_field
    inv2d_dia = coadjoint_maxwell_invariants(st2d_dia)
    @test abs(inv2d_dia.energy_E1 - inv1d.energy_potential) < T(1e-5)

    # 5. Spline vs Fourier forward-time cross-check on smooth interacting state
    stf_c = _make_perturbed_state(fb; rmax = 4, Np2 = 4)
    sts_c = _make_perturbed_state(sb; rmax = 4, Np2 = 4)
    coadjoint_maxwell_step!(stf_c, CoadjointMaxwellSplitting(4), T(0.3))
    coadjoint_maxwell_step!(sts_c, CoadjointMaxwellSplitting(4), T(0.3))
    inv_fc = coadjoint_maxwell_invariants(stf_c)
    inv_sc = coadjoint_maxwell_invariants(sts_c)
    @test abs(inv_fc.energy - inv_sc.energy) / abs(inv_fc.energy) < T(1e-3)
    @test abs(inv_fc.energy_B3 - inv_sc.energy_B3) / max(inv_fc.energy_B3, T(1e-3)) <
          T(5e-3)
end

@testset "GEMPIC Weibel instability growth rate (Float64)" begin
    σ1 = 0.02 / sqrt(2.0)
    σ2 = sqrt(12.0) * σ1
    k = 1.25
    β = -1e-4
    L = 2π / k
    N = 32
    r = 16
    Np2 = 16
    dt = 0.25
    tfinal = 240.0
    nsteps = round(Int, tfinal / dt)

    V_eff = 6.0 * σ1
    hbar = coadjoint_hbar(L, V_eff, r)
    fb = CoadjointFourierBasis((0.0, L), N; hbar)
    inv_norm = inv(2π * σ1 * σ2)
    f0(x, v1, v2) = exp(-0.5 * ((v1 / σ1)^2 + (v2 / σ2)^2)) * inv_norm
    A2_init(x) = (β / k) * sin(k * x)
    E2_init(x) = 0.0

    st = CoadjointMaxwellState(fb, f0, (-6.0 * σ2, 6.0 * σ2), Np2, A2_init, E2_init;
        q = -1.0, rmax = r, rtol = 0.0)
    ws = CoadjointMaxwellWorkspace(st)
    method = CoadjointMaxwellSplitting(4; diamagnetic = true)
    inv0 = coadjoint_maxwell_invariants(st)

    ts = Vector{Float64}(undef, nsteps + 1)
    log_b = Vector{Float64}(undef, nsteps + 1)
    ts[1] = 0.0
    log_b[1] = 0.5 * log(inv0.energy_B3)
    for s in 1:nsteps
        coadjoint_maxwell_step!(st, method, ws, dt)
        ts[s + 1] = s * dt
        log_b[s + 1] = 0.5 * log(coadjoint_maxwell_invariants(st).energy_B3)
    end

    # Linear regression over linear growth window t ∈ [50, 150]
    idx = findall(t -> 50.0 <= t <= 150.0, ts)
    t_win = ts[idx]
    y_win = log_b[idx]
    t_mean = sum(t_win) / length(t_win)
    y_mean = sum(y_win) / length(y_win)
    γ_fit = sum((t_win .- t_mean) .* (y_win .- y_mean)) / sum((t_win .- t_mean) .^ 2)

    @test abs(γ_fit - 0.027837) < 1e-3

    inv_end = coadjoint_maxwell_invariants(st)
    @test abs(inv_end.mass - inv0.mass) / inv0.mass < 1e-12
    @test abs(inv_end.purity_casimir - inv0.purity_casimir) / inv0.purity_casimir < 1e-12
    @test inv_end.max_orthonormality_error < 1e-12
    @test abs(inv_end.energy - inv0.energy) / inv0.energy < 1e-4
end

@testset "CFL-free (c*dt/hx = 10), diamagnetic uniform-mode (ωp*dt > 3) and non-uniform step-limit stability, $T" for T in (
    Float64, Float32)
    tol_inv = T === Float64 ? 1e-12 : 1.0f-4

    # 1. Fine-grid light-speed CFL = 10 on Fourier and Spline
    L_cfl = T(4π)
    N_cfl = 64
    rmax_cfl = 4
    Np2_cfl = 4
    hbar_cfl = coadjoint_hbar(L_cfl, T(4.0), rmax_cfl)
    for basis in (CoadjointFourierBasis((zero(T), L_cfl), N_cfl; hbar = hbar_cfl),
        CoadjointSplineBasis((zero(T), L_cfl), 32, 3; hbar = hbar_cfl))
        dt_use = T(10) * basis.hx
        st = _make_perturbed_state(basis; rmax = rmax_cfl, Np2 = Np2_cfl)
        ws = CoadjointMaxwellWorkspace(st)
        inv0 = coadjoint_maxwell_invariants(st)
        method = CoadjointMaxwellSplitting(2; diamagnetic = true, max_iterations = 40)
        # Each Krylov solve S û = b ends at a residual of at most 16 eps(T) ‖b‖, so the forward
        # error of û is up to 16 eps(T) ‖b‖ / ‖û‖. On the spline basis this ratio is about 250 at
        # step 10 and 1.0e4 at step 15. In Float32, over 200 runs from one-ulp changes of U, the
        # largest orthonormality error is 82 eps(T) at step 10 and 1747 eps(T) at step 15,
        # against the 839 eps(T) of tol_inv. So Float32 on this basis takes the invariants after
        # step 10.
        n_inv = T === Float32 && basis isa CoadjointSplineBasis ? 10 : 15
        inv1 = inv0
        for n in 1:15
            coadjoint_maxwell_step!(st, method, ws, dt_use)
            @test all(isfinite, st.U)
            @test isfinite(st.A1_bar) && isfinite(st.E1_bar)
            @test all(isfinite, st.A2) && all(isfinite, st.E2)
            n == n_inv && (inv1 = coadjoint_maxwell_invariants(st))
        end
        @test abs(inv1.mass - inv0.mass) / inv0.mass <= tol_inv
        @test abs(inv1.purity_casimir - inv0.purity_casimir) / inv0.purity_casimir <=
              tol_inv
        @test inv1.max_orthonormality_error <= tol_inv
    end

    # 2. Diamagnetic ωp * dt > 3 stability of the exactly uniform (k = 0) plasma oscillation on
    # the Fourier basis (and non-diamagnetic instability control)
    L_p = T(4π)
    N_p = 16
    hbar_p = coadjoint_hbar(L_p, T(0.8), 4)
    fb_p = CoadjointFourierBasis((zero(T), L_p), N_p; hbar = hbar_p)
    U_uni = fill(Complex{T}(inv(sqrt(T(N_p)))), N_p, 1)
    st_dia0 = CoadjointMaxwellState(fb_p, U_uni, T[L_p], T[zero(T)], T[one(T)], [1:1],
        fill(T(0.05), N_p), fill(T(0.03), N_p);
        q = T(-2.0), A1_bar = T(0.05), E1_bar = T(0.03))
    ωp = sqrt(st_dia0.q^2 * sum(st_dia0.Λ) / L_p)
    dt_p = T(3.5) / ωp
    @test ωp * dt_p > T(3.0)

    # With diamagnetic = true: exact uniform plasma oscillation stays bounded & energy-conserving
    st_dia = _copy_maxwell_state(st_dia0)
    ws_p = CoadjointMaxwellWorkspace(st_dia)
    inv0_p = coadjoint_maxwell_invariants(st_dia)
    m_dia = CoadjointMaxwellSplitting(2; diamagnetic = true)
    for _ in 1:40
        coadjoint_maxwell_step!(st_dia, m_dia, ws_p, dt_p)
    end
    inv1_p = coadjoint_maxwell_invariants(st_dia)
    @test all(isfinite, st_dia.U) && isfinite(st_dia.A1_bar) && isfinite(st_dia.E1_bar)
    @test all(isfinite, st_dia.A2) && all(isfinite, st_dia.E2)
    @test abs(inv1_p.mass - inv0_p.mass) / inv0_p.mass <= tol_inv
    @test abs(inv1_p.purity_casimir - inv0_p.purity_casimir) / inv0_p.purity_casimir <=
          tol_inv
    @test abs(inv1_p.energy - inv0_p.energy) / inv0_p.energy <= tol_inv

    # With diamagnetic = false at ωp * dt = 3.5: bare plasma oscillation blows up (control)
    st_nodia = _copy_maxwell_state(st_dia0)
    m_nodia = CoadjointMaxwellSplitting(2; diamagnetic = false)
    for _ in 1:10
        coadjoint_maxwell_step!(st_nodia, m_nodia, ws_p, dt_p)
    end
    @test abs(st_nodia.E1_bar) > T(100) * abs(st_dia0.E1_bar)
    @test norm(st_nodia.E2) > T(100) * norm(st_dia0.E2)
end

# Issue #196 fixture: L = 4π, N = 16, Λ = [L], q = -2 (ωp = 2), A2 = 0.05, E2 = 0.03,
# A1_bar = 0.05, E1_bar = 0.03, hbar = coadjoint_hbar(L, 0.8, 4), degree-3 splines, and a seed
# ε cos(2πx/L) in A2 (`seed = :A2`) or in the orbital (`seed = :orbital`). `N` sets the number of
# grid nodes or spline elements.
function _k196_state(::Type{T}, spline::Bool, seed::Symbol; ε::T = T(1e-10),
        N::Int = 16) where {T}
    L = T(4π)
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

_k196_spread(v) = maximum(v) - minimum(v)
function _k196_content(st)
    return max(_k196_spread(st.A2), _k196_spread(st.E2),
        _k196_spread(coadjoint_maxwell_fields(st).n))
end

# Largest non-uniform content over `nsteps` steps at ωp * dt = `ωpdt`; stops at the first
# content that is not finite or exceeds 1. A step that throws on overflow (a blow-up of the
# explicit control) counts as an infinite content.
function _k196_max_content(st, method, ωpdt, nsteps)
    T = eltype(st)
    ωp = sqrt(st.q^2 * sum(st.Λ) / st.basis.L)
    ws = CoadjointMaxwellWorkspace(st)
    c = _k196_content(st)
    for _ in 1:nsteps
        try
            coadjoint_maxwell_step!(st, method, ws, T(ωpdt) / ωp)
        catch e
            (e isa ErrorException && occursin("overflowed", e.msg)) || rethrow()
            return T(Inf)
        end
        c = max(c, _k196_content(st))
        (isfinite(c) && c < 1) || return c
    end
    return c
end

@testset "Non-uniform plasma-frequency stability with diamagnetic = true (issue #196), $T" for T in (
    Float64, Float32)
    # 1. Bounded non-uniform content over 500 steps for ωp * dt up to 3.5, both orders, both
    # bases, both seeds. The Float64 seed is 1e-10 and the bound 1e-6. In Float32 the seed is
    # below the rounding of A2 = 0.05, and the content is rounding noise: at most 5.5e-3 on the
    # spline basis, below 1e-6 on the Fourier basis. The noise does not grow without bound: it
    # stays between 4e-4 and 7e-3 from step 200 to step 2000 at ωp * dt = 1.2, and the stable
    # explicit split (diamagnetic=false, ωp * dt = 0.5) reaches 2.9e-4 on the spline basis too.
    # The Float32 bound 0.05 is this measured noise ceiling, 5.5e-3, with a margin of about 9;
    # it is not derived from the rounding. It lies at least 20 times below the content of 1 at
    # which _k196_max_content stops a growing run, which the diamagnetic=false control reaches.
    # On the Fourier basis the Float32 state with the 1e-10 seed is exactly uniform, so Float32
    # also runs a seed of 1e-5, above the rounding of both seeded fields: its content stays at
    # about 5e-3 over 500 steps on both bases, and the uniform-only rotation of the explicit split
    # grows it past 1 at ωp * dt = 1.2 and 3.5 on both bases and both orders.
    # The orthonormality and the purity drift accumulate about 2 eps(T) in each of up to 1500
    # substeps in Float32; the worst measured over this grid is 2510 eps(T), and the bound
    # 8192 eps(T) = 9.8e-4 leaves a margin of about 3.
    c_bound = T === Float64 ? 1e-6 : 5.0f-2
    tol_inv = T === Float64 ? 1e-12 : T(8192) * eps(T)
    seeds_ε = T === Float64 ? (T(1e-10),) : (T(1e-10), T(1e-5))
    for spline in (false, true), seed in (:A2, :orbital), ord in (2, 4),
        ωpdt in (0.9, 1.2, 1.5, 2.5, 3.5), ε in seeds_ε
        st = _k196_state(T, spline, seed; ε)
        st0 = _copy_maxwell_state(st)
        c_max = _k196_max_content(st, CoadjointMaxwellSplitting(ord), ωpdt, 500)
        @test c_max < c_bound
        @test eltype(st) === T && eltype(st.U) === Complex{T}
        @test st.U != st0.U
        inv0 = coadjoint_maxwell_invariants(st0)
        inv1 = coadjoint_maxwell_invariants(st)
        @test inv1.purity_casimir isa T
        @test inv1.max_orthonormality_error < tol_inv
        @test abs(inv1.purity_casimir - inv0.purity_casimir) / inv0.purity_casimir < tol_inv
    end

    # 2. Negative control: diamagnetic = false on the same fixture grows above the explicit
    # plasma limit (ωp * dt = 2.5 and 3.5). Float32 seeds 1e-5, because the 1e-10 seed rounds
    # away and leaves no non-uniform content to grow on the Fourier basis.
    for spline in (false, true), ωpdt in (2.5, 3.5)

        st = _k196_state(T, spline, :orbital; ε = T === Float64 ? T(1e-10) : T(1e-5))
        c_max = _k196_max_content(
            st, CoadjointMaxwellSplitting(2; diamagnetic = false), ωpdt, 500)
        @test !(c_max < c_bound)
    end

    # 3. Rollback of all five fields on a forced Picard failure after Φ_EM(τ/2) mutated the
    # fields, on both bases and both orders.
    for spline in (false, true), ord in (2, 4)

        st = _k196_state(T, spline, :orbital; ε = T(1e-3))
        snap = _snapshot(st)
        m_fail = CoadjointMaxwellSplitting(ord; tol = zero(T), max_iterations = 1)
        label = spline ? "spline" : "Fourier"
        @test_throws Regex("^coadjoint_maxwell_step!: $label Picard iteration failed to converge") coadjoint_maxwell_step!(
            st, m_fail, T(3.5) / 2)
        @test _matches_snapshot(st, snap)
    end

    # 3b. The per-mode preconditioner of the Picard iteration: at ωp * dt = 3.5 the iteration
    # converges within 15 iterations on both bases and both orders (measured: within 10 at order
    # 2 and 12 at order 4 in Float64, within 5 in Float32). Without the preconditioner, Float64
    # needs more than 15 on the Fourier basis at order 2 (it converges within 20) and more than
    # 25 on the spline basis at order 4 (within 30).
    for spline in (false, true), ord in (2, 4)

        st = _k196_state(T, spline, :orbital; ε = T(1e-3))
        coadjoint_maxwell_step!(
            st, CoadjointMaxwellSplitting(ord; max_iterations = 15), T(3.5) / 2)
        @test all(isfinite, st.U)
    end

    # 4. Rollback of all five fields on an overflow of the implicit plasma step (the gain
    # (ωp τ / 2)² of its preconditioner overflows), on both bases.
    for spline in (false, true)
        st = _k196_state(T, spline, :orbital; ε = T(1e-3))
        snap = _snapshot(st)
        @test_throws r"^coadjoint_maxwell_step!: (Fourier|spline) implicit plasma gain overflowed" coadjoint_maxwell_step!(
            st, CoadjointMaxwellSplitting(2), floatmax(T) / T(4))
        @test _matches_snapshot(st, snap)
    end

    # 4b. 0 B warm step of the implicit plasma step on both bases and both orders, through a
    # function barrier, with a positive control; skipped where a run forces --check-bounds=yes.
    @test min_allocated(collect, T[one(T), T(2)]) > 0
    if Base.JLOptions().check_bounds != 1
        for spline in (false, true), ord in (2, 4)

            st = _k196_state(T, spline, :orbital; ε = T(1e-3))
            ws = CoadjointMaxwellWorkspace(st)
            @test min_allocated(
                coadjoint_maxwell_step!, st, CoadjointMaxwellSplitting(ord),
                ws, T(1.2) / 2) == 0
        end
    end

    # 4c. A workspace built with implicit = false holds no implicit buffers (the Arnoldi basis
    # of the Krylov solve among them) and serves diamagnetic = false; a diamagnetic = true step
    # on it throws ArgumentError before any write. The default workspace holds them.
    for spline in (false, true)
        st = _k196_state(T, spline, :orbital; ε = T(1e-3))
        snap = _snapshot(st)
        ws_exp = CoadjointMaxwellWorkspace(st; implicit = false)
        @test ws_exp.data.imp === nothing
        @test CoadjointMaxwellWorkspace(st).data.imp.kws.V isa Matrix{Complex{T}}
        @test_throws r"^ArgumentError: coadjoint_maxwell_step!: diamagnetic = true needs a workspace with the implicit buffers" coadjoint_maxwell_step!(
            st, CoadjointMaxwellSplitting(2), ws_exp, T(0.6))
        @test _matches_snapshot(st, snap)
        m_exp = CoadjointMaxwellSplitting(2; diamagnetic = false)
        st_a = _copy_maxwell_state(st)
        coadjoint_maxwell_step!(st, m_exp, ws_exp, T(0.6))
        coadjoint_maxwell_step!(st_a, m_exp, T(0.6))
        @test st.U != snap.U
        @test _matches_snapshot(st, _snapshot(st_a))
        # The three-argument form builds its temporary workspace without the implicit buffers
        # for diamagnetic = false: it allocates as much as a step on an explicit workspace built
        # by hand, to less than one N × N complex matrix. Both run on copies of one state, and
        # both counts are taken with the collector disabled, so that a collection inside a call
        # does not add to its count. A warm step allocates nothing on either basis, at either
        # order.
        a3 = _allocations_without_gc(
            coadjoint_maxwell_step!, _copy_maxwell_state(st), m_exp, T(0.6))
        a4 = _allocations_without_gc(
            (s, m, τ) -> coadjoint_maxwell_step!(
                s, m, CoadjointMaxwellWorkspace(s; implicit = false), τ),
            _copy_maxwell_state(st), m_exp, T(0.6))
        @test abs(a3 - a4) < 16 * sizeof(Complex{T}) * 16
        if Base.JLOptions().check_bounds != 1
            for ord in (2, 4)
                m_ord = CoadjointMaxwellSplitting(ord; diamagnetic = false)
                @test min_allocated(coadjoint_maxwell_step!, st, m_ord, ws_exp, T(0.6)) == 0
            end
        end
    end

    # 5. Decided edges: Bool, NaN and Inf steps throw ArgumentError before any write; a zero
    # step is a no-op; a step of another real type is promoted to T.
    for spline in (false, true)
        st = _k196_state(T, spline, :orbital; ε = T(1e-3))
        snap = _snapshot(st)
        m = CoadjointMaxwellSplitting(2)
        @test_throws r"^ArgumentError: coadjoint_maxwell_step!: the step τ must not be a Bool" coadjoint_maxwell_step!(
            st, m, true)
        @test _matches_snapshot(st, snap)
        for bad in (T(NaN), T(Inf), -T(Inf))
            @test_throws r"^ArgumentError: the step τ is not finite in the element type" coadjoint_maxwell_step!(
                st, m, bad)
            @test _matches_snapshot(st, snap)
        end
        coadjoint_maxwell_step!(st, m, zero(T))
        @test _matches_snapshot(st, snap)
        st_a = _copy_maxwell_state(st)
        st_b = _copy_maxwell_state(st)
        coadjoint_maxwell_step!(st_a, m, 1 // 4)
        coadjoint_maxwell_step!(st_b, m, T(0.25))
        @test _matches_snapshot(st_a, _snapshot(st_b))
    end

    # 6. Λ = [0] (CoadjointMaxwellState rejects q = 0, so ωp = 0 arises only from Λ): no
    # plasma coupling. With A2 = E2 = 0, each Fourier mode of the orbital streams freely with its
    # exact phase; with A2 = 0.2 cos(kx), (A2, E2) rotate as an exact vacuum wave. Both orders.
    let N = 16, L = T(4π), hbar = T(0.8), τ = T(0.7),
        fb = CoadjointFourierBasis(
            (zero(T), L), N; hbar)

        k1 = T(2) * T(π) / L
        tol_exact = T === Float64 ? 1e-12 : 1.0f-5
        ψ0 = Complex{T}[T(0.8) * cis(k1 * x) + T(0.6) * cis(T(3) * k1 * x) for x in fb.x]
        nrm = norm(ψ0)
        ψ0 ./= nrm
        ψ_exact = Complex{T}[(T(0.8) * cis(k1 * x - τ * hbar * k1^2 / 2) +
                              T(0.6) * cis(T(3) * k1 * x - τ * hbar * (T(3) * k1)^2 / 2)) /
                             nrm
                             for x in fb.x]
        A2_wave = T[T(0.2) * cos(k1 * x) for x in fb.x]
        A2_exact = T[T(0.2) * cos(k1 * τ) * cos(k1 * x) for x in fb.x]
        E2_exact = T[T(0.2) * k1 * sin(k1 * τ) * cos(k1 * x) for x in fb.x]
        for ord in (2, 4)
            st_free = CoadjointMaxwellState(fb, reshape(copy(ψ0), N, 1), T[zero(T)],
                T[zero(T)], T[one(T)], [1:1], zeros(T, N), zeros(T, N); q = T(-2))
            coadjoint_maxwell_step!(st_free, CoadjointMaxwellSplitting(ord), τ)
            @test norm(st_free.U[:, 1] - ψ_exact) / norm(ψ_exact) < tol_exact
            @test iszero(st_free.A1_bar) && iszero(st_free.E1_bar)

            st_wave = CoadjointMaxwellState(fb, reshape(copy(ψ0), N, 1), T[zero(T)],
                T[zero(T)], T[one(T)], [1:1], copy(A2_wave), zeros(T, N); q = T(-2))
            coadjoint_maxwell_step!(st_wave, CoadjointMaxwellSplitting(ord), τ)
            @test all(isfinite, st_wave.U)
            @test norm(st_wave.A2 - A2_exact) / norm(A2_exact) < tol_exact
            @test norm(st_wave.E2 - E2_exact) / norm(E2_exact) < tol_exact
        end
    end

    # 7. Λ = [0] with A1_bar ≠ 0 takes the explicit split, which streams exactly: each Fourier
    # mode k of the orbital gains the phase τ v² / (2 hbar) with v = hbar k - q A1_bar. τ = 3
    # puts the kinetic phase of mode 2 k1 past π/2, where the implicit plasma substep's Cayley
    # argument is no longer tan(θ / 2), so running it at ωp = 0 gives an error of 0.16. The
    # phases are at most 2.4 rad; the error measured is 2 eps(T) in both element types, and the
    # bound 64 eps(T) leaves a margin for the rounding of the phases and the FFTs.
    let N = 32, L = T(4π), τ = T(3), q = T(-1.2), A1 = T(0.3),
        fb = CoadjointFourierBasis((zero(T), L), N; hbar = T(0.7))

        k1 = T(2) * T(π) / L
        v1 = fb.hbar * k1 - q * A1
        v2 = fb.hbar * (2 * k1) - q * A1
        ψ0 = Complex{T}[T(0.8) * cis(k1 * x) + T(0.6) * cis(2 * k1 * x) for x in fb.x]
        ψ0 ./= norm(ψ0)
        ψ_exact = Complex{T}[T(0.8) * cis(k1 * x - τ * v1^2 / (2 * fb.hbar)) +
                             T(0.6) * cis(2 * k1 * x - τ * v2^2 / (2 * fb.hbar))
                             for x in fb.x]
        ψ_exact ./= norm(ψ_exact)
        for ord in (2, 4)
            st_free = CoadjointMaxwellState(fb, reshape(copy(ψ0), N, 1), T[zero(T)],
                T[zero(T)], T[one(T)], [1:1], zeros(T, N), zeros(T, N); q, A1_bar = A1,
                E1_bar = zero(T))
            coadjoint_maxwell_step!(st_free, CoadjointMaxwellSplitting(ord), τ)
            @test eltype(st_free.U) === Complex{T}
            @test norm(st_free.U[:, 1] - ψ_exact) < 64 * eps(T)
            @test st_free.A1_bar === A1 && iszero(st_free.E1_bar)
        end

        # 8. Λ = [1e-30] takes the implicit plasma substep with a negligible coupling. At τ = 1
        # every occupied kinetic phase per substep, |τ_sub| (λ_m - λ_min), is at most 1.37 < π/2
        # (order 4: |τ_sub| = 1.70 τ), where the Cayley argument tan(θ / 2) reproduces the exact
        # phase, so the substep streams exactly. Measured: 2.3 to 3.6 eps(T); the Cayley
        # argument θ / 2 gives 2.4e-2 (order 2) and 8.3e-3 (order 4).
        τ1 = one(T)
        ψ1_exact = Complex{T}[T(0.8) * cis(k1 * x - τ1 * v1^2 / (2 * fb.hbar)) +
                              T(0.6) * cis(2 * k1 * x - τ1 * v2^2 / (2 * fb.hbar))
                              for x in fb.x]
        ψ1_exact ./= norm(ψ1_exact)
        for ord in (2, 4)
            st_tiny = CoadjointMaxwellState(fb, reshape(copy(ψ0), N, 1), T[T(1e-30)],
                T[zero(T)], T[one(T)], [1:1], zeros(T, N), zeros(T, N); q, A1_bar = A1,
                E1_bar = zero(T))
            coadjoint_maxwell_step!(st_tiny, CoadjointMaxwellSplitting(ord), τ1)
            @test eltype(st_tiny.U) === Complex{T}
            @test norm(st_tiny.U[:, 1] - ψ1_exact) < 64 * eps(T)
        end
    end
end

@testset "Implicit plasma step: Casimirs and temporal convergence on a non-uniform state, $T" for T in (
    Float64, Float32)
    L = 4π
    T_final = 0.6
    hbar = coadjoint_hbar(L, 4.0, 4)
    # Orthonormality and purity drift: 4096 eps(T) is 9.1e-13 in Float64, inside the 1e-12 of
    # the clause; the worst measured is 599 eps(T) in Float64 and 59 eps(T) in Float32. The
    # explicit-Euler orbital update reaches 5.8e5 eps(T) in Float32.
    tol_inv = T(4096) * eps(T)
    m_kw = T === Float64 ? (tol = 1e-15, max_iterations = 60) :
           (tol = nothing, max_iterations = 60)
    # Order 4 in Float32 reaches the rounding floor of about 3e-5 at 16 to 32 steps (slopes 5.7
    # then 1.2 on the Fourier basis, 6.8 then 1.6 on the spline basis), so Float32 runs order 4
    # at 8 and 16 steps and asserts only the invariants, the element types and that U moved.
    cases = T === Float64 ? ((2, (8, 16, 32), 1.9, 2.1), (4, (32, 64, 128), 3.85, 4.15)) :
            ((2, (8, 16, 32), 1.9, 2.1), (4, (8, 16), nothing, nothing))
    for (basis64, basisT) in (
        (CoadjointFourierBasis((0.0, L), 16; hbar),
        CoadjointFourierBasis((zero(T), T(L)), 16; hbar = T(hbar))),
        (CoadjointSplineBasis((0.0, L), 12, 3; hbar),
        CoadjointSplineBasis((zero(T), T(L)), 12, 3; hbar = T(hbar))))
        # Reference: the explicit split of diamagnetic=false, order 4, 512 steps, in Float64
        # (error near 1e-12, far below the smallest error measured here, near 1e-8).
        st_ref = _make_perturbed_state(basis64; rmax = 4, Np2 = 4)
        ws_ref = CoadjointMaxwellWorkspace(st_ref; implicit = false)
        m_ref = CoadjointMaxwellSplitting(4; diamagnetic = false, tol = 1e-15, max_iterations = 60)
        for _ in 1:512
            coadjoint_maxwell_step!(st_ref, m_ref, ws_ref, T_final / 512)
        end
        st0 = _make_perturbed_state(basisT; rmax = 4, Np2 = 4)
        inv0 = coadjoint_maxwell_invariants(st0)
        ws = CoadjointMaxwellWorkspace(st0)
        run(ord, ns) = begin
            st = _copy_maxwell_state(st0)
            m = CoadjointMaxwellSplitting(ord; m_kw...)
            for _ in 1:ns
                coadjoint_maxwell_step!(st, m, ws, T(T_final) / ns)
            end
            st
        end
        for (ord, nss, lo, hi) in cases
            errs = Float64[]
            for ns in nss
                st = run(ord, ns)
                inv1 = coadjoint_maxwell_invariants(st)
                @test eltype(st.U) === Complex{T}
                @test eltype(st.A2) === T && eltype(st.E2) === T
                @test st.E1_bar isa T
                @test inv1.purity_casimir isa T && inv1.max_orthonormality_error isa T
                @test inv1.max_orthonormality_error < tol_inv
                @test abs(inv1.purity_casimir - inv0.purity_casimir) / inv0.purity_casimir <
                      tol_inv
                @test norm(st.U - st0.U) > 1e-3
                push!(errs,
                    norm(ComplexF64.(st.U) - st_ref.U) + norm(Float64.(st.A2) - st_ref.A2) +
                    norm(Float64.(st.E2) - st_ref.E2) +
                    abs(Float64(st.E1_bar) - st_ref.E1_bar))
            end
            lo === nothing && continue
            for i in 1:(length(errs) - 1)
                @test lo <= log2(errs[i] / errs[i + 1]) <= hi
            end
        end
    end
end

@testset "Anderson update of the implicit Picard iteration, $T" for T in (Float64, Float32)
    # Three updates of depth 4 on N = 4 from residuals f1, f2 = f1 + d and f3 = f2 + 1.25 d + η e.
    # With η = 1e-3 √eps(T) ‖d‖ the second difference column is nearly collinear with the first
    # and drops, so the update is g3 - γ1 (g2 - g1) with the one-column least-squares γ1; with
    # η = ‖d‖ / 4 both columns stay, and the update is the two-column least-squares step. The
    # references are computed in Float64 from the recorded g and f.
    d = T[1, -1, 0.5, 0]
    e = T[0, 0, 0, 1]
    f1 = T[0.3, 0.1, -0.2, 0.7]
    f2 = f1 + d
    for (η, keeps_both) in ((T(1e-3) * sqrt(eps(T)) * norm(d), false), (
        T(0.25) * norm(d), true))
        imp = VlasovMethods._build_maxwell_implicit_buffers(T, 4, 1)
        x = T[1, 2, -1, 0.5]
        fs = (f1, f2, f2 + T(1.25) * d + η * e)
        gs = Vector{Vector{T}}()
        for it in 1:3
            copyto!(imp.aa_f, fs[it])
            push!(gs, x + fs[it])
            VlasovMethods._maxwell_anderson_update!(x, imp, it)
        end
        F = [Float64.(f) for f in fs]
        G = [Float64.(g) for g in gs]
        ref = if keeps_both
            G[3] - hcat(G[2] - G[1], G[3] - G[2]) * (hcat(F[2] - F[1], F[3] - F[2]) \ F[3])
        else
            ΔF = F[2] - F[1]
            G[3] - (dot(ΔF, F[3]) / dot(ΔF, ΔF)) * (G[2] - G[1])
        end
        @test eltype(x) === T
        @test norm(Float64.(x) - ref) / norm(ref) <= 16 * eps(T)
    end
end

@testset "Full-state rollback on overflow and spline Picard failure, $T" for T in (
    Float64, Float32)
    L = T(4π)
    N = 12
    rmax = 4
    Np2 = 3
    hbar = coadjoint_hbar(L, T(4.0), rmax)
    fb = CoadjointFourierBasis((zero(T), L), N; hbar)
    sb = CoadjointSplineBasis((zero(T), L), N, 3; hbar)
    stf0 = _make_perturbed_state(fb; rmax, Np2)
    sts0 = _make_perturbed_state(sb; rmax, Np2)
    ws_f = CoadjointMaxwellWorkspace(stf0)
    ws_s = CoadjointMaxwellWorkspace(sts0)

    # 1. Spline Picard non-convergence (order 2 & order 4, both diamagnetic modes):
    #    Φ_EM(τ/2) mutates A1_bar, E1_bar, A2, E2 BEFORE Φ_V fails -> all 5 fields rolled back
    for ord in (2, 4), dia in (true, false)

        st = _copy_maxwell_state(sts0)
        snap = _snapshot(st)
        m_fail = CoadjointMaxwellSplitting(
            ord; diamagnetic = dia, tol = zero(T), max_iterations = 1)
        @test_throws r"^coadjoint_maxwell_step!: spline Picard iteration failed to converge" coadjoint_maxwell_step!(
            st, m_fail, ws_s, T(0.25))
        @test _matches_snapshot(st, snap)
    end

    # 1b. Spline Yoshida-4 failure AFTER substep 1 mutates st.U: all 5 fields (including U)
    #     rolled back, for the explicit split (diamagnetic=false) and the implicit plasma step
    #     (diamagnetic=true). Each budget lets the order-2 substep at w1 τ converge.
    for (dia, (τ_y, tol_y, max_it_y)) in (
        (false, T === Float64 ? (4.5, 1e-10, 9) : (6.0f0, 1.0f-6, 5)),
        (true, T === Float64 ? (4.5, 1e-10, 15) : (4.5f0, 1.0f-5, 15)))
        w1_y = inv(T(2) - cbrt(T(2)))
        st_y = _copy_maxwell_state(sts0)
        snap_y = _snapshot(st_y)
        st_sub1 = _copy_maxwell_state(sts0)

        coadjoint_maxwell_step!(st_sub1,
            CoadjointMaxwellSplitting(
                2; diamagnetic = dia, tol = T(tol_y), max_iterations = max_it_y),
            ws_s, w1_y * T(τ_y))
        @test norm(st_sub1.U - snap_y.U) > one(T)

        @test_throws r"^coadjoint_maxwell_step!: spline Picard iteration failed to converge" coadjoint_maxwell_step!(
            st_y, CoadjointMaxwellSplitting(
                4; diamagnetic = dia, tol = T(tol_y), max_iterations = max_it_y),
            ws_s, T(τ_y))
        @test _matches_snapshot(st_y, snap_y)
    end

    # 2. Spline EM phase overflow on extreme τ restores all 5 fields
    sb_sh = CoadjointSplineBasis((zero(T), L), N, 3; hbar = T(0.25))
    sts_sh = _make_perturbed_state(sb_sh; rmax, Np2)
    ws_sh = CoadjointMaxwellWorkspace(sts_sh)
    snap_sh = _snapshot(sts_sh)
    @test_throws r"^coadjoint_maxwell_step!: (EM (longitudinal|transverse) phase|scaled substep τ/hbar) overflowed" coadjoint_maxwell_step!(
        sts_sh, CoadjointMaxwellSplitting(2), ws_sh, floatmax(T))
    @test _matches_snapshot(sts_sh, snap_sh)

    # 2b. Spline Padé-[2/2] matrix assembly overflow (diamagnetic=false) and the overflow of the
    #     implicit plasma step (diamagnetic=true) throw ErrorException (never SingularException)
    #     and restore all 5 fields (both hbar >= 1 floatmax τ and finite (s_T, V_q) product
    #     overflow)
    msg_ovf(dia) = dia ? r"^coadjoint_maxwell_step!: spline implicit .*overflowed" :
                   r"^coadjoint_maxwell_step!: spline Padé matrix overflowed"
    for dia in (false, true)
        let sb_p1 = CoadjointSplineBasis((zero(T), T(100.0)), 8, 3; hbar = T(4.0)),
            f0_p1 = (x, v1, v2) -> exp(-T(0.5) * (T(v1)^2 + T(v2)^2)),
            st_p1 = CoadjointMaxwellState(sb_p1, f0_p1, (T(-10.0), T(10.0)), 2,
                x -> zero(T), x -> zero(T); q = -one(T), rmax = 2),
            ws_p1 = CoadjointMaxwellWorkspace(st_p1), snap_p1 = _snapshot(st_p1)

            @test_throws msg_ovf(dia) coadjoint_maxwell_step!(
                st_p1, CoadjointMaxwellSplitting(2; diamagnetic = dia), ws_p1, floatmax(T))
            @test _matches_snapshot(st_p1, snap_p1)
        end
        let (big_p2, τ_p2) = T === Float64 ? (1.0e100, 1.0e200) : (1.0f10, 1.0f25),
            sb_p2 = CoadjointSplineBasis((zero(T), L), 8, 3; hbar = one(T)),
            c_uni = fill(Complex{T}(inv(sqrt(sum(sb_p2.M)))), 8, 1),
            st_p2 = CoadjointMaxwellState(sb_p2, c_uni, T[one(T)], T[big_p2], T[one(T)],
                [1:1], zeros(T, 8), zeros(T, 8); q = -one(T), A1_bar = T(0.1),
                E1_bar = T(-0.05)), ws_p2 = CoadjointMaxwellWorkspace(st_p2),
            snap_p2 = _snapshot(st_p2)

            @test_throws msg_ovf(dia) coadjoint_maxwell_step!(
                st_p2, CoadjointMaxwellSplitting(2; diamagnetic = dia), ws_p2, τ_p2)
            @test _matches_snapshot(st_p2, snap_p2)
        end
    end

    # 3. Fourier phase overflow on extreme τ (both orders) restores all 5 fields
    for ord in (2, 4)
        st = _copy_maxwell_state(stf0)
        snap = _snapshot(st)
        @test_throws r"^coadjoint_maxwell_step!: " coadjoint_maxwell_step!(
            st, CoadjointMaxwellSplitting(ord), ws_f, floatmax(T) / T(2))
        @test _matches_snapshot(st, snap)
    end

    # 4. Fourier potential kick phase overflow (extreme Λ) after Φ_EM mutates fields -> all 5 restored
    st_bigL = _copy_maxwell_state(stf0)
    st_bigL.Λ .= floatmax(T) / T(4)
    snap_bigL = _snapshot(st_bigL)
    @test_throws r"^coadjoint_maxwell_step!: Fourier (E2 update|potential kick phase) overflowed" coadjoint_maxwell_step!(
        st_bigL, CoadjointMaxwellSplitting(2; diamagnetic = false), ws_f, T(0.1))
    @test _matches_snapshot(st_bigL, snap_bigL)

    # 5. Fourier potential kick overflow on zero-weight state with nonzero A2/p2 -> all 5 restored
    st_zeroL = _copy_maxwell_state(stf0)
    st_zeroL.Λ .= zero(T)
    snap_zeroL = _snapshot(st_zeroL)
    τ_kin_ovf = floatmax(T) / (T(1.5) * maximum(fb.T_kin) / fb.hbar)
    @test_throws r"^coadjoint_maxwell_step!: Fourier potential kick phase overflowed" coadjoint_maxwell_step!(
        st_zeroL, CoadjointMaxwellSplitting(4; diamagnetic = false), ws_f, τ_kin_ovf)
    @test _matches_snapshot(st_zeroL, snap_zeroL)

    # 6. Fourier kinetic phase overflow on Yoshida substep 2 (A2 = E2 = 0, p2 = 0, nonzero A1_bar/E1_bar)
    U_kin = zeros(Complex{T}, N, 1)
    U_kin[1, 1] = one(Complex{T})
    st_kin = CoadjointMaxwellState(fb, U_kin, T[zero(T)], T[zero(T)], T[one(T)], [1:1],
        zeros(T, N), zeros(T, N); q = -one(T), A1_bar = T(0.1), E1_bar = T(1e-6))
    ws_kin = CoadjointMaxwellWorkspace(st_kin)
    snap_kin = _snapshot(st_kin)
    @test_throws r"^coadjoint_maxwell_step!: Fourier kinetic phase overflowed" coadjoint_maxwell_step!(
        st_kin, CoadjointMaxwellSplitting(4; diamagnetic = false), ws_kin, τ_kin_ovf)
    @test _matches_snapshot(st_kin, snap_kin)

    # 7. Spline Picard floor |q| * mass * L * c_floor beyond floatmax(T), after Φ_EM mutates
    #    A1_bar -> overflow error, not a Picard failure, and all 5 fields restored
    let (L_fl, Λ_fl) = T === Float64 ? (2.0^30, 1.0e301) : (1.0f6, 1.0f34),
        sb_fl = CoadjointSplineBasis((zero(T), L_fl), 8, 3; hbar = one(T)),
        c_fl = fill(Complex{T}(inv(sqrt(sum(sb_fl.M)))), 8, 1),
        st_fl = CoadjointMaxwellState(sb_fl, c_fl, T[Λ_fl], T[zero(T)], T[one(T)], [1:1],
            zeros(T, 8), zeros(T, 8); q = -one(T), A1_bar = T(0.1), E1_bar = T(-0.05)),
        snap_fl = _snapshot(st_fl)

        @test_throws r"^coadjoint_maxwell_step!: spline Picard floor overflowed" coadjoint_maxwell_step!(
            st_fl, CoadjointMaxwellSplitting(2; diamagnetic = false), T(0.1))
        @test _matches_snapshot(st_fl, snap_fl)
    end

    # 8. Zero-weight state with q² beyond floatmax(T): ωp = 0, and the diamagnetic step completes
    let q_z = T === Float64 ? -1.0e160 : -1.0f20, U_z = zeros(Complex{T}, N, 1)
        U_z[1, 1] = one(Complex{T})
        st_z = CoadjointMaxwellState(fb, U_z, T[zero(T)], T[zero(T)], T[one(T)], [1:1],
            zeros(T, N), zeros(T, N); q = q_z)
        coadjoint_maxwell_step!(st_z, CoadjointMaxwellSplitting(2; diamagnetic = true), T(0.1))
        @test all(isfinite, st_z.U)
        @test st_z.U != U_z
    end
end

@testset "CoadjointMaxwellIntegrator and HDF5 run!, $T" for T in (Float64, Float32)
    L = T(4π)
    N = 12
    rmax = 4
    Np2 = 3
    hbar = coadjoint_hbar(L, T(4.0), rmax)
    fb = CoadjointFourierBasis((zero(T), L), N; hbar)
    sb = CoadjointSplineBasis((zero(T), L), N, 3; hbar)
    stf = _make_perturbed_state(fb; rmax, Np2)
    sts = _make_perturbed_state(sb; rmax, Np2)
    m2 = CoadjointMaxwellSplitting(2)
    m4 = CoadjointMaxwellSplitting(4)

    # Constructor guards
    for bad_dt in (zero(T), -T(0.1), T(NaN), T(Inf))
        @test_throws r"^ArgumentError: CoadjointMaxwellIntegrator takes a finite and positive step" CoadjointMaxwellIntegrator(
            stf, m2, (zero(T), one(T)), bad_dt)
    end
    for bad_span in ((one(T), zero(T)), (T(NaN), one(T)), (zero(T), T(Inf)))
        @test_throws r"^ArgumentError: CoadjointMaxwellIntegrator takes a finite span" CoadjointMaxwellIntegrator(
            stf, m2, bad_span, T(0.1))
    end
    @test_throws r"^ArgumentError: CoadjointMaxwellIntegrator takes a span of fewer than typemax" CoadjointMaxwellIntegrator(
        stf, m2, (0.0, 1.0e20), 1.0)
    if T === Float32
        @test_throws r"^ArgumentError: CoadjointMaxwellIntegrator takes a span whose times" CoadjointMaxwellIntegrator(
            stf, m2, (16777216.0, 16777218.0), 1.0)
    end
    @test_throws r"^ArgumentError: CoadjointMaxwellIntegrator: workspace basis kind" CoadjointMaxwellIntegrator(
        stf, m2, CoadjointMaxwellWorkspace(sts), (zero(T), one(T)), T(0.1))
    # A Bool step or span time is rejected before promote turns it into 1.0 or 0.0.
    for (span, dt) in (((zero(T), T(2)), true), ((false, true), T(0.5)),
        ((zero(T), true), T(0.5)), ((false, T(2)), T(0.5)))
        @test_throws r"^ArgumentError: CoadjointMaxwellIntegrator takes no Bool step or span" CoadjointMaxwellIntegrator(
            stf, m2, span, dt)
    end
    # diamagnetic = true needs the implicit buffers; the workspace that the integrator builds
    # itself holds them only for diamagnetic = true.
    for st_b in (stf, sts)
        @test_throws r"^ArgumentError: CoadjointMaxwellIntegrator: diamagnetic = true needs a workspace with the implicit buffers" CoadjointMaxwellIntegrator(
            st_b, m2, CoadjointMaxwellWorkspace(st_b; implicit = false),
            (zero(T), one(T)), T(0.1))
        @test CoadjointMaxwellIntegrator(st_b, m2, (zero(T), one(T)), T(0.1)).workspace.data.imp !==
              nothing
        @test CoadjointMaxwellIntegrator(
            st_b, CoadjointMaxwellSplitting(2; diamagnetic = false),
            (zero(T), one(T)), T(0.1)).workspace.data.imp === nothing
    end

    mktempdir() do dir
        # Pre-open validation leaves sentinel file untouched and creates no file
        h5_no_create = joinpath(dir, "should_not_exist_$(T).h5")
        sentinel = joinpath(dir, "sentinel_$(T).h5")
        write(sentinel, "untouched")

        int_bad_type = CoadjointMaxwellIntegrator(
            stf, m2, (Int128(0), Int128(2)), Int128(1))
        @test_throws r"^ArgumentError: run! writes the times and the state to HDF5" run!(
            int_bad_type, h5_no_create)
        @test !isfile(h5_no_create)
        @test_throws r"^ArgumentError: run! writes the times and the state to HDF5" run!(
            int_bad_type, sentinel)
        @test read(sentinel, String) == "untouched"

        if T === Float32
            int_uf = CoadjointMaxwellIntegrator(stf, m2, (0.0, 0.0), 1.0e-50)
            @test_throws r"^ArgumentError: the step .* is zero or not finite" run!(
                int_uf, sentinel)
            @test read(sentinel, String) == "untouched"

            int_ovf_tol = CoadjointMaxwellIntegrator(
                stf, CoadjointMaxwellSplitting(2; tol = 1.0e39), (zero(T), T(0.2)), T(0.1))
            @test_throws r"^ArgumentError: run!: tol must convert to a finite" run!(
                int_ovf_tol, sentinel)
            @test read(sentinel, String) == "untouched"
        end

        # Non-finite state fields and negative Λ fail before opening sentinel
        for mutate! in (
            s -> (s.U[1, 1] = Complex{T}(T(NaN), zero(T))),
            s -> (s.Λ[1] = T(Inf)),
            s -> (s.Λ[1] = -T(1e-3)),
            s -> (s.A1_bar = T(NaN)),
            s -> (s.E1_bar = T(Inf)),
            s -> (s.A2[1] = T(NaN)),
            s -> (s.E2[1] = -T(Inf))
        )
            st_bad = _copy_maxwell_state(stf)
            int_bad = CoadjointMaxwellIntegrator(st_bad, m2, (zero(T), T(0.2)), T(0.1))
            mutate!(st_bad)
            @test_throws r"^ArgumentError: run!: st\." run!(int_bad, sentinel)
            @test read(sentinel, String) == "untouched"
        end

        # Full round-trip: Fourier (4-arg, order 2) and Spline (5-arg with ws, order 4)
        for (tag, st_init, method, use_ws) in (
            ("fourier", stf, m2, false),
            ("spline", sts, m4, true)
        )
            st_run = _copy_maxwell_state(st_init)
            st_man = _copy_maxwell_state(st_init)
            snap0 = _snapshot(st_run)
            dt = T(0.1)
            tspan = (zero(T), T(0.3))
            times = tspan[1]:dt:tspan[2]
            nt = length(times)
            h5path = joinpath(dir, "$(tag)_$(T).h5")

            int = if use_ws
                ws_exp = CoadjointMaxwellWorkspace(st_run)
                i = CoadjointMaxwellIntegrator(st_run, method, ws_exp, tspan, dt)
                @test i.workspace === ws_exp
                i
            else
                CoadjointMaxwellIntegrator(st_run, method, tspan, dt)
            end
            @test int isa VlasovMethod
            @test int.state === st_run
            ret = run!(int, h5path)
            @test ret === st_run

            ws_man = CoadjointMaxwellWorkspace(st_man)
            for _ in 1:(nt - 1)
                coadjoint_maxwell_step!(st_man, method, ws_man, dt)
            end
            @test st_run.U == st_man.U
            @test st_run.A1_bar === st_man.A1_bar && st_run.E1_bar === st_man.E1_bar
            @test st_run.A2 == st_man.A2 && st_run.E2 == st_man.E2

            h5open(h5path, "r") do h5
                @test attrs(h5)["status"] == "ok"
                @test attrs(h5)["hbar"] == st_run.basis.hbar
                @test attrs(h5)["q"] == st_run.q
                @test read(h5, "t") == collect(times)
                @test read(h5, "Lambda") == st_run.Λ
                @test eltype(read(h5, "Lambda")) === T
                @test read(h5, "p2_nodes") == st_run.p2_nodes
                @test eltype(read(h5, "p2_nodes")) === T
                @test read(h5, "p2_weights") == st_run.p2_weights
                @test eltype(read(h5, "p2_weights")) === T
                Ur = read(h5, "U_real")
                Ui = read(h5, "U_imag")
                @test eltype(Ur) === T && eltype(Ui) === T
                @test size(Ur) == (N, size(st_run.U, 2), nt)
                @test size(Ui) == (N, size(st_run.U, 2), nt)
                @test complex.(Ur[:, :, 1], Ui[:, :, 1]) == snap0.U
                @test complex.(Ur[:, :, nt], Ui[:, :, nt]) == st_run.U
                A1_h5 = read(h5, "A1_bar")
                E1_h5 = read(h5, "E1_bar")
                A2_h5 = read(h5, "A2")
                E2_h5 = read(h5, "E2")
                @test eltype(A1_h5) === T && size(A1_h5) == (nt,)
                @test eltype(E1_h5) === T && size(E1_h5) == (nt,)
                @test eltype(A2_h5) === T && size(A2_h5) == (N, nt)
                @test eltype(E2_h5) === T && size(E2_h5) == (N, nt)
                @test A1_h5[1] === snap0.A1_bar && A1_h5[nt] === st_run.A1_bar
                @test E1_h5[1] === snap0.E1_bar && E1_h5[nt] === st_run.E1_bar
                @test A2_h5[:, 1] == snap0.A2 && A2_h5[:, nt] == st_run.A2
                @test E2_h5[:, 1] == snap0.E2 && E2_h5[:, nt] == st_run.E2
            end
        end

        # Zero-step span (t0 == t1)
        st_z = _copy_maxwell_state(stf)
        snap_z = _snapshot(st_z)
        h5_z = joinpath(dir, "zero_span_$(T).h5")
        run!(CoadjointMaxwellIntegrator(st_z, m2, (T(1.0), T(1.0)), T(0.1)), h5_z)
        @test _matches_snapshot(st_z, snap_z)
        h5open(h5_z, "r") do h5
            @test attrs(h5)["status"] == "ok"
            @test attrs(h5)["q"] == st_z.q
            @test length(read(h5, "t")) == 1
            @test complex.(read(h5, "U_real")[:, :, 1], read(h5, "U_imag")[:, :, 1]) ==
                  snap_z.U
        end

        # Mid-run failure status attribute and clean file close on spline Picard throw (step 1)
        st_fail = _copy_maxwell_state(sts)
        snap_fail = _snapshot(st_fail)
        m_fail = CoadjointMaxwellSplitting(2; tol = zero(T), max_iterations = 1)
        h5_fail = joinpath(dir, "fail_$(T).h5")
        @test_throws r"^coadjoint_maxwell_step!: spline Picard iteration failed to converge" run!(
            CoadjointMaxwellIntegrator(st_fail, m_fail, (zero(T), T(0.5)), T(0.25)), h5_fail)
        @test _matches_snapshot(st_fail, snap_fail)
        h5open(h5_fail, "r") do h5
            @test attrs(h5)["status"] == "failed at step 1: ErrorException"
            @test attrs(h5)["hbar"] == st_fail.basis.hbar
            @test attrs(h5)["q"] == st_fail.q
            @test complex.(read(h5, "U_real")[:, :, 1], read(h5, "U_imag")[:, :, 1]) ==
                  snap_fail.U
            @test read(h5, "A2")[:, 1] == snap_fail.A2
        end

        # Mid-run failure at step 2 after snapshot 2 is written
        let (dt_f2, tol_f2, max_it_f2) = T === Float64 ? (3.0, 1e-10, 5) :
                                         (2.5f0, 1.0f-5, 2),
            m_f2 = CoadjointMaxwellSplitting(
                2; diamagnetic = false, tol = tol_f2, max_iterations = max_it_f2),
            st_ref1 = _copy_maxwell_state(sts), st_f2 = _copy_maxwell_state(sts),
            snap_f2_0 = _snapshot(st_f2), h5_f2 = joinpath(dir, "fail_step2_$(T).h5")

            coadjoint_maxwell_step!(st_ref1, m_f2, dt_f2)
            snap_f2_1 = _snapshot(st_ref1)
            @test_throws r"^coadjoint_maxwell_step!: spline Picard iteration failed to converge" run!(
                CoadjointMaxwellIntegrator(st_f2, m_f2, (zero(T), T(3) * dt_f2), dt_f2),
                h5_f2)
            @test _matches_snapshot(st_f2, snap_f2_1)
            h5open(h5_f2, "r") do h5
                @test attrs(h5)["status"] == "failed at step 2: ErrorException"
                @test attrs(h5)["hbar"] == st_f2.basis.hbar
                @test attrs(h5)["q"] == st_f2.q
                Ur = read(h5, "U_real")
                Ui = read(h5, "U_imag")
                @test complex.(Ur[:, :, 1], Ui[:, :, 1]) == snap_f2_0.U
                @test complex.(Ur[:, :, 2], Ui[:, :, 2]) == snap_f2_1.U
                @test read(h5, "A1_bar")[2] === snap_f2_1.A1_bar
                @test read(h5, "E1_bar")[2] === snap_f2_1.E1_bar
                @test read(h5, "A2")[:, 2] == snap_f2_1.A2
                @test read(h5, "E2")[:, 2] == snap_f2_1.E2
            end
        end
    end
end

# Dense reference of the implicit Cayley system of one p2 slice, assembled from its inputs and not
# from the package's operator: S = Diagonal(eph) + i a Diagonal(cfac) F G F⁻¹, and the matrix
# B = Diagonal(conj(eph)) - i a Diagonal(cfac) F G F⁻¹ of its right-hand side b = B û. G is V - V̄,
# diagonal on the Fourier grid and the Galerkin matrix of `V_nz` on the sparsity of M on the
# spline basis; F is the DFT matrix.
function _krylov_dense_reference(st::CoadjointMaxwellState{T}, data, a::T) where {T}
    imp = data.imp
    N = length(st.basis)
    G = zeros(Complex{T}, N, N)
    if st.basis isa CoadjointFourierBasis
        for j in 1:N
            G[j, j] = imp.Vd[j]
        end
    else
        M = st.basis.M
        rv = rowvals(M)
        for j in 1:N, k in nzrange(M, j)

            G[rv[k], j] = data.V_nz[k]
        end
    end
    Id = Matrix{Complex{T}}(I, N, N)
    F = VlasovMethods.FFTW.fft(Id, 1)
    Finv = VlasovMethods.FFTW.ifft(Id, 1)
    K = Diagonal(imp.cfac) * (F * G * Finv)
    return Diagonal(imp.eph) + (im * a) * K, Diagonal(conj.(imp.eph)) - (im * a) * K, F
end

@testset "Krylov solve of the implicit plasma substep equals the dense solve, $T" for T in (
    Float64, Float32)
    # Each column of the first Picard iterate (ϕ̄ = ϕ(Uⁿ)) at the substeps of order 2 (τ) and
    # order 4 (w1 τ, w0 τ), at ωp τ = 1.2 and 3.5, on Fourier N = 16, spline N = 12, and the
    # smallest bases, Fourier N = 4 and spline N = 4 (degree 3), with rank 1. The bound is
    # 128 eps(T) relative to the dense solution; the largest error measured is 4.5 eps(T) in
    # Float64 and 12.5 eps(T) in Float32.
    L = T(4π)
    hbar = coadjoint_hbar(L, T(4.0), 4)
    states = (
        _make_perturbed_state(CoadjointFourierBasis((zero(T), L), 16; hbar)),
        _make_perturbed_state(CoadjointSplineBasis((zero(T), L), 12, 3; hbar)),
        _k196_state(T, false, :orbital; ε = T(1e-3), N = 4),
        _k196_state(T, true, :orbital; ε = T(1e-3), N = 4))
    w1, w0 = VlasovMethods._yoshida_weights(T)
    rtol = VlasovMethods._maxwell_krylov_rtol(T)
    frtol = VlasovMethods._maxwell_krylov_floor_rtol(T)
    for st in states, ωpτ in (1.2, 3.5), w in (one(T), w1, w0)
        ws = CoadjointMaxwellWorkspace(st)
        data = ws.data
        imp = data.imp
        ωp2, ωp = VlasovMethods._maxwell_plasma_freq(st)
        τ = w * (T(ωpτ) / ωp)
        a, _ = VlasovMethods._maxwell_implicit_coefficients!(st, data, τ, ωp2)
        @test a isa T
        VlasovMethods._maxwell_implicit_potential!(imp.ϕ0, st, data, st.U)
        n_solves = 0
        for (l, rng) in enumerate(st.slice_ranges)
            VlasovMethods._maxwell_implicit_fill_potential!(
                st, data, imp.ϕ0, st.p2_nodes[l])
            S, B, F = _krylov_dense_reference(st, data, a)
            for c in rng
                u0 = F * st.U[:, c]
                x_ref = S \ (B * u0)
                x = zeros(Complex{T}, length(u0))
                k = VlasovMethods._maxwell_krylov_column!(
                    x, imp, u0, Complex{T}(zero(T), a), st, data, true, rtol, frtol, "test")
                @test k > 0
                @test eltype(x) === Complex{T}
                @test norm(x - x_ref) <= 128 * eps(T) * norm(x_ref)
                n_solves += 1
            end
        end
        @test n_solves == size(st.U, 2)
    end
end

@testset "Krylov tolerances, zero right-hand side and non-finite iterate, $T" for T in (
    Float64, Float32)
    rt = VlasovMethods._maxwell_krylov_rtol
    ft = VlasovMethods._maxwell_krylov_floor_rtol
    @test rt(T) === 4 * eps(T)
    @test ft(T) === 16 * eps(T)

    # The Krylov tolerances do not depend on the Picard tolerance tol: at every tol, each
    # accepted relative residual of a step stays within 16 eps(T). A Krylov target tied to
    # tol, max(tol/16, 4 eps(T)), accepts residuals near tol/16 at tol = 1e-2 and floatmax.
    # At tol = floatmin(T) the Picard iteration converges only on a residual of exactly 0, so
    # the step may throw on Picard; the Krylov solves it ran still count.
    for tol in (floatmin(T), 64 * eps(T), T(1e-2), floatmax(T))
        st = _k196_state(T, false, :orbital; ε = T(1e-3))
        ws = CoadjointMaxwellWorkspace(st)
        ωp = sqrt(st.q^2 * sum(st.Λ) / st.basis.L)
        method = CoadjointMaxwellSplitting(2; tol, max_iterations = 60)
        try
            coadjoint_maxwell_step!(st, method, ws, T(1.2) / ωp)
        catch e
            (tol == floatmin(T) && e isa ErrorException &&
             startswith(e.msg, "coadjoint_maxwell_step!: Fourier Picard iteration failed")) ||
                rethrow()
        end
        imp = ws.data.imp
        @test imp.krylov_max_products > 0
        @test 0 < imp.krylov_max_relres <= 16 * eps(T)
    end

    for spline in (false, true)
        st = _k196_state(T, spline, :orbital; ε = T(1e-3))
        ws = CoadjointMaxwellWorkspace(st)
        data = ws.data
        imp = data.imp
        ωp2, ωp = VlasovMethods._maxwell_plasma_freq(st)
        a, _ = VlasovMethods._maxwell_implicit_coefficients!(st, data, T(1.2) / ωp, ωp2)
        ia = Complex{T}(zero(T), a)
        VlasovMethods._maxwell_implicit_potential!(imp.ϕ0, st, data, st.U)
        VlasovMethods._maxwell_implicit_fill_potential!(st, data, imp.ϕ0, st.p2_nodes[1])
        N = size(st.U, 1)
        label = spline ? "spline" : "Fourier"

        # b = 0 gives x = 0 with no operator product, and leaves the counters alone.
        x = ones(Complex{T}, N)
        @test VlasovMethods._maxwell_krylov_solve!(
            x, imp, zeros(Complex{T}, N), ia, st, data, rt(T), ft(T), label) == 0
        @test iszero(x)
        @test imp.krylov_max_products == 0 && imp.krylov_floor_solves == 0
        @test iszero(imp.krylov_max_relres)

        # A non-finite operator coefficient makes the iterate non-finite: the solve throws
        # and names the basis.
        imp.cfac[2] = T(NaN)
        b = ones(Complex{T}, N)
        @test_throws Regex("^coadjoint_maxwell_step!: $label Krylov solve produced a non-finite iterate") VlasovMethods._maxwell_krylov_solve!(
            fill(zero(Complex{T}), N), imp, b, ia, st, data, rt(T), ft(T), label)
    end
end

@testset "Krylov solve of a right-hand side of subnormal norm, $T" for T in (
    Float64, Float32)
    # With ‖b‖ subnormal, rtol ‖b‖ loses its relative precision (in Float64 it is 0 below about
    # 3e-309), so no residual meets it unless the solve rescales b. With the rescaling, the
    # solution for s b, s a power of 2 below floatmin(T), is s times the solution for b up to
    # the rounding of its subnormal components; without it the solve throws on the budget.
    rt = VlasovMethods._maxwell_krylov_rtol
    ft = VlasovMethods._maxwell_krylov_floor_rtol
    s = ldexp(one(T), exponent(floatmin(T)) - 8)
    for spline in (false, true)
        st = _k196_state(T, spline, :orbital; ε = T(1e-3))
        data = CoadjointMaxwellWorkspace(st).data
        imp = data.imp
        ωp2, ωp = VlasovMethods._maxwell_plasma_freq(st)
        a, _ = VlasovMethods._maxwell_implicit_coefficients!(st, data, T(3.5) / ωp, ωp2)
        ia = Complex{T}(zero(T), a)
        VlasovMethods._maxwell_implicit_potential!(imp.ϕ0, st, data, st.U)
        VlasovMethods._maxwell_implicit_fill_potential!(st, data, imp.ϕ0, st.p2_nodes[1])
        N = size(st.U, 1)
        label = spline ? "spline" : "Fourier"
        b = Complex{T}[cis(T(0.3) * k) / (1 + k) for k in 1:N]
        x1 = zeros(Complex{T}, N)
        VlasovMethods._maxwell_krylov_solve!(x1, imp, b, ia, st, data, rt(T), ft(T), label)
        bs = s .* b
        bs0 = copy(bs)
        xs = zeros(Complex{T}, N)
        VlasovMethods._maxwell_krylov_solve!(xs, imp, bs, ia, st, data, rt(T), ft(T), label)
        @test bs == bs0
        # Each subnormal component of xs carries an absolute rounding error ≤ nextfloat(0) / 2.
        @test norm(xs ./ s .- x1) <=
              8 * eps(T) * norm(x1) + sqrt(T(N)) * nextfloat(zero(T)) / s
        @test imp.krylov_max_relres <= ft(T)
    end

    # Through the public API: the direct constructor does not normalise the orbitals, so a
    # column of subnormal norm reaches the implicit substep at any N.
    L = T(4π)
    N = 16
    hbar = coadjoint_hbar(L, T(0.8), 4)
    for basis in (CoadjointFourierBasis((zero(T), L), N; hbar),
        CoadjointSplineBasis((zero(T), L), N, 3; hbar))
        xg = [L * (i - 1) / N for i in 1:N]
        U = zeros(Complex{T}, N, 2)
        U[:, 1] .= 1 .+ T(0.1) .* cos.(xg)
        U[:, 2] .= cis.(xg)
        G = basis isa CoadjointSplineBasis ? U' * (basis.M * U) : U' * U
        U = U / cholesky(Hermitian(G)).U
        U[:, 2] .*= s
        st = CoadjointMaxwellState(basis, U, T[L, L / 10], T[0.1], T[1], [1:2],
            fill(T(0.05), N), fill(T(0.03), N); q = T(-2))
        U0 = copy(st.U)
        dt = T(1.2) / sqrt(st.q^2 * sum(st.Λ) / L)
        coadjoint_maxwell_step!(st, CoadjointMaxwellSplitting(2; diamagnetic = true), dt)
        @test all(isfinite, st.U)
        @test st.U != U0
    end
end

@testset "Krylov solve: budget, floor rule, starts and counters, $T" for T in (
    Float64, Float32)
    rt = VlasovMethods._maxwell_krylov_rtol
    ft = VlasovMethods._maxwell_krylov_floor_rtol
    tight = (rt(T), ft(T))
    loose = (T(1e-3) / 16, T(1e-3) / 4)
    for spline in (false, true)
        label = spline ? "spline" : "Fourier"
        # The first Picard iterate of one column of the issue #196 fixture at ωp τ = 3.5.
        setup() = begin
            st = _k196_state(T, spline, :orbital; ε = T(1e-3))
            ws = CoadjointMaxwellWorkspace(st)
            data = ws.data
            imp = data.imp
            ωp2, ωp = VlasovMethods._maxwell_plasma_freq(st)
            a, _ = VlasovMethods._maxwell_implicit_coefficients!(st, data, T(3.5) / ωp, ωp2)
            VlasovMethods._maxwell_implicit_potential!(imp.ϕ0, st, data, st.U)
            VlasovMethods._maxwell_implicit_fill_potential!(
                st, data, imp.ϕ0, st.p2_nodes[1])
            u0 = VlasovMethods.FFTW.fft(st.U[:, 1])
            (st, data, imp, Complex{T}(zero(T), a), u0)
        end
        column!(x, imp, u0, ia, st, data, tols) = VlasovMethods._maxwell_krylov_column!(
            x, imp, u0, ia, st, data, true, tols..., label)
        solve!(x, imp, b, ia, st, data, tols) = VlasovMethods._maxwell_krylov_solve!(
            x, imp, b, ia, st, data, tols..., label)

        # The budget is exact: a solve that needs k products completes with a budget of k and
        # throws with a budget of k - 1.
        st, data, imp, ia, u0 = setup()
        N = length(u0)
        k = column!(zeros(Complex{T}, N), imp, u0, ia, st, data, tight)
        @test k >= 2
        imp.krylov_budget = k
        @test column!(zeros(Complex{T}, N), imp, u0, ia, st, data, tight) == k
        imp.krylov_budget = k - 1
        @test_throws Regex("^coadjoint_maxwell_step!: $label Krylov solve failed to converge in $(k - 1) Arnoldi products") column!(
            zeros(Complex{T}, N), imp, u0, ia, st, data, tight)

        # Counters: a loose solve (2 products, residual near 1.5e-5, not by the floor rule),
        # then a tight solve from its result, then a loose solve from the converged x, which
        # needs no product. The counters keep the largest product count and the largest
        # accepted residual, and count no floor-rule solve for a residual below the target.
        st, data, imp, ia, u0 = setup()
        x = zeros(Complex{T}, N)
        pA = column!(x, imp, u0, ia, st, data, loose)
        rA = imp.krylov_max_relres
        @test pA > 0 && imp.krylov_max_products == pA
        @test imp.krylov_floor_solves == 0
        @test tight[2] < rA <= loose[1]
        b = copy(imp.kb)
        pB = solve!(x, imp, b, ia, st, data, tight)
        @test pB > 0
        @test solve!(x, imp, b, ia, st, data, loose) == 0
        @test imp.krylov_max_products == max(pA, pB)
        @test imp.krylov_max_relres == rA

        # The floor rule applies only after a GMRES call whose estimate converged: a start
        # whose true residual, about 1.5e-4, lies between the target and the floor still runs
        # a call.
        x2 = x .* (one(T) + T(1.5e-4))
        @test solve!(x2, imp, b, ia, st, data, loose) > 0

        # A right-hand side whose norm overflows throws before any product.
        @test_throws Regex("^coadjoint_maxwell_step!: $label implicit Cayley right-hand side overflowed") solve!(
            zeros(Complex{T}, N), imp, fill(Complex{T}(floatmax(T) / 2), N), ia, st, data,
            tight)
    end

    # The first Picard iterate starts from the solution of the kinetic part alone, which is
    # exact for an exactly uniform Fourier state (V = V̄): no Arnoldi product.
    st = _k196_state(T, false, :orbital; ε = zero(T))
    ws = CoadjointMaxwellWorkspace(st)
    U0 = copy(st.U)
    ωp = sqrt(st.q^2 * sum(st.Λ) / st.basis.L)
    coadjoint_maxwell_step!(st, CoadjointMaxwellSplitting(2), ws, T(1.2) / ωp)
    @test ws.data.imp.krylov_max_products == 0
    @test st.U != U0
end

@testset "Implicit workspace memory grows as O(N R), $T" for T in (Float64, Float32)
    # Rank 1, one slice: from N = 256 to N = 512, a workspace with two N × N matrices grows 3.2
    # to 3.9 times in Float64, and the O(N R) workspace 1.75 to 1.94 times.
    for spline in (false, true)
        bytes = map((256, 512)) do N
            st = _k196_state(T, spline, :orbital; ε = T(1e-3), N)
            Base.summarysize(CoadjointMaxwellWorkspace(st; implicit = true))
        end
        @test bytes[1] < bytes[2] < 2.5 * bytes[1]
    end
    # The Arnoldi basis of the GMRES workspace holds m + 1 columns for the restart
    # m = min(N, 64).
    for N in (16, 128)
        imp = CoadjointMaxwellWorkspace(_k196_state(T, false, :orbital; N)).data.imp
        @test size(imp.kws.V) == (N, min(N, 64) + 1)
    end
end

@testset "Krylov iterations per solve on the issue #196 fixture at N = 128, $T" for T in (
    Float64, Float32)
    # With the diag(eph) preconditioner the iterations per solve stay at most 40; without it
    # they reach 67 to 398 in Float64, where two cases run out of the budget, and 22 to 202 in
    # Float32.
    for spline in (false, true), seed in (:A2, :orbital), ord in (2, 4), ωpτ in (1.2, 3.5)
        st = _k196_state(T, spline, seed; ε = T(1e-3), N = 128)
        U0 = copy(st.U)
        ws = CoadjointMaxwellWorkspace(st)
        ωp = sqrt(st.q^2 * sum(st.Λ) / st.basis.L)
        method = CoadjointMaxwellSplitting(ord)
        for _ in 1:10
            coadjoint_maxwell_step!(st, method, ws, T(ωpτ) / ωp)
        end
        imp = ws.data.imp
        @test 0 < imp.krylov_max_products <= 40
        @test imp.krylov_max_relres isa T
        @test eltype(st.U) === Complex{T}
        @test st.U != U0
    end

    # 0 B warm step at N = 128, through a function barrier; skipped where a run forces
    # --check-bounds=yes.
    if Base.JLOptions().check_bounds != 1
        for spline in (false, true), ord in (2, 4)

            st = _k196_state(T, spline, :orbital; ε = T(1e-3), N = 128)
            ws = CoadjointMaxwellWorkspace(st)
            ωp = sqrt(st.q^2 * sum(st.Λ) / st.basis.L)
            @test min_allocated(
                coadjoint_maxwell_step!, st, CoadjointMaxwellSplitting(ord),
                ws, T(1.2) / ωp) == 0
        end
    end
end

@testset "Krylov floor rule on the CFL-free spline fixture, $T" for T in (Float64, Float32)
    # The fixture of the CFL-free testset (c dt / hx = 10, order 2, 15 steps): the true residual
    # stalls at the round-off floor in many solves (1665 in Float64, 928 in Float32), which the
    # floor rule accepts; every accepted residual stays within the floor tolerance 16 eps(T),
    # and the largest is about 15.9 eps(T).
    L = T(4π)
    hbar = coadjoint_hbar(L, T(4.0), 4)
    basis = CoadjointSplineBasis((zero(T), L), 32, 3; hbar)
    st = _make_perturbed_state(basis; rmax = 4, Np2 = 4)
    ws = CoadjointMaxwellWorkspace(st)
    method = CoadjointMaxwellSplitting(2; diamagnetic = true, max_iterations = 40)
    for _ in 1:15
        coadjoint_maxwell_step!(st, method, ws, T(10) * basis.hx)
    end
    imp = ws.data.imp
    # Each Picard iterate after the first starts each column from its last solution: the
    # Arnoldi products of the 15 steps total 55800 in Float64 and 21018 in Float32, against
    # 73237 and 32962 when every iterate starts from the kinetic solution.
    @test 15 * imp.krylov_max_products < imp.krylov_total_products <
          (T === Float64 ? 64000 : 26000)
    @test imp.krylov_floor_solves > 1
    @test imp.krylov_max_relres isa T
    @test 0 < imp.krylov_max_relres <= VlasovMethods._maxwell_krylov_floor_rtol(T)

    # The GMRES calls of one solve share its budget: with a budget below the 64 products of the
    # largest solve, every solve that completes stays within the budget, and the first solve
    # that needs more throws and the step rolls back. Calls that each get the whole budget
    # complete solves of 42 products under a budget of 40 (Float64) and 52 under 48 (Float32).
    for budget in 36:4:56
        st = _make_perturbed_state(basis; rmax = 4, Np2 = 4)
        ws = CoadjointMaxwellWorkspace(st)
        ws.data.imp.krylov_budget = budget
        thrown = false
        for _ in 1:15
            snap = _snapshot(st)
            try
                coadjoint_maxwell_step!(st, method, ws, T(10) * basis.hx)
            catch e
                @test startswith(e.msg,
                    "coadjoint_maxwell_step!: spline Krylov solve failed to converge in " *
                    "$budget Arnoldi products")
                @test _matches_snapshot(st, snap)
                thrown = true
                break
            end
        end
        @test thrown
        @test 0 < ws.data.imp.krylov_max_products <= budget
    end
end

@testset "Krylov cold start on a reused workspace, $T" for T in (Float64, Float32)
    # The first Picard iterate of a step starts each column from the solution of the kinetic
    # part alone, also on a workspace whose Krylov buffers hold the solutions of earlier steps.
    # So a step on a reused workspace equals the same step on a fresh one, bit-exact. Without
    # the cold start the first iterate starts from the last step's solution, and U differs by
    # about half an eps(T).
    L = T(4π)
    hbar = coadjoint_hbar(L, T(4), 4)
    m = CoadjointMaxwellSplitting(2; diamagnetic = true)
    τ = T(1.2)
    for basis in (CoadjointFourierBasis((zero(T), L), 16; hbar),
        CoadjointSplineBasis((zero(T), L), 16, 3; hbar))
        stA = _make_perturbed_state(basis)
        coadjoint_maxwell_step!(stA, m, CoadjointMaxwellWorkspace(stA), τ)
        stB = _make_perturbed_state(basis)
        wC = CoadjointMaxwellWorkspace(stB)
        coadjoint_maxwell_step!(stB, m, wC, τ)
        coadjoint_maxwell_step!(stB, m, wC, τ)
        stC = _make_perturbed_state(basis)
        coadjoint_maxwell_step!(stC, m, wC, τ)
        @test _matches_snapshot(stC, _snapshot(stA))
        @test eltype(stC.U) === Complex{T}
    end
end

@testset "Krylov solve keeps unitarity at a loose Picard tolerance, $T" for T in (
    Float64, Float32)
    # tol = 1e-2 sets only the Picard iteration: each Krylov solve still ends at a relative
    # residual ≤ 16 eps(T), so orthonormality and purity hold to rounding. Measured over 20
    # steps at ωp dt = 1.2: orthonormality at most 26.5 eps(T) and purity drift at most
    # 6.1 eps(T); a Krylov target tied to tol, max(tol/16, 4 eps(T)), gives 9.1e12 to
    # 9.6e12 eps (Float64) and 1.69e4 to 1.78e4 eps (Float32) of orthonormality error.
    L = T(4π)
    hbar = coadjoint_hbar(L, T(4), 4)
    for basis in (CoadjointFourierBasis((zero(T), L), 32; hbar),
        CoadjointSplineBasis((zero(T), L), 32, 3; hbar))
        st = _make_perturbed_state(basis; rmax = 4, Np2 = 4)
        inv0 = coadjoint_maxwell_invariants(st)
        U0 = copy(st.U)
        ws = CoadjointMaxwellWorkspace(st)
        ωp = sqrt(st.q^2 * sum(st.Λ) / L)
        method = CoadjointMaxwellSplitting(
            2; diamagnetic = true, tol = T(1e-2), max_iterations = 60)
        for _ in 1:20
            coadjoint_maxwell_step!(st, method, ws, T(1.2) / ωp)
        end
        inv1 = coadjoint_maxwell_invariants(st)
        @test inv1.max_orthonormality_error isa T && inv1.purity_casimir isa T
        @test inv1.max_orthonormality_error < 4096 * eps(T)
        @test abs(inv1.purity_casimir - inv0.purity_casimir) / inv0.purity_casimir <
              4096 * eps(T)
        @test ws.data.imp.krylov_max_relres <= 16 * eps(T)
        @test norm(st.U - U0) > 1
    end
end

@testset "Krylov budget: throw and bit-exact rollback of all five fields, $T" for T in (
    Float64, Float32)
    # A budget of one Arnoldi product per solve runs out on the first solve, after Φ_EM(τ/2)
    # has changed A1_bar, E1_bar, A2 and E2.
    for spline in (false, true), ord in (2, 4)

        st = _k196_state(T, spline, :orbital; ε = T(1e-3), N = 128)
        ws = CoadjointMaxwellWorkspace(st)
        ws.data.imp.krylov_budget = 1
        snap = _snapshot(st)
        ωp = sqrt(st.q^2 * sum(st.Λ) / st.basis.L)
        label = spline ? "spline" : "Fourier"
        @test_throws Regex("^coadjoint_maxwell_step!: $label Krylov solve failed to converge in 1 Arnoldi products") coadjoint_maxwell_step!(
            st, CoadjointMaxwellSplitting(ord), ws, T(3.5) / ωp)
        @test _matches_snapshot(st, snap)
    end
end

@testset "Explicit 1D2V Fourier order-4 Yoshida composition and workspace reuse, $T" for T in (
    Float64, Float32)
    L = T(4π)
    N = 32
    hbar = coadjoint_hbar(L, T(4), 4)
    basis = CoadjointFourierBasis((zero(T), L), N; hbar)
    st0 = _make_perturbed_state(basis; rmax = 4, Np2 = 4)
    τ = T(0.12)
    c = cbrt(T(2))
    w1 = inv(T(2) - c)
    w0 = -c * w1

    # One order-4 explicit step vs three order-2 explicit substeps (each with its own solves).
    st4 = _copy_maxwell_state(st0)
    st2 = _copy_maxwell_state(st0)
    ws4 = CoadjointMaxwellWorkspace(st4; implicit = false)
    ws2 = CoadjointMaxwellWorkspace(st2; implicit = false)
    coadjoint_maxwell_step!(st4, CoadjointMaxwellSplitting(4; diamagnetic = false), ws4, τ)
    m2 = CoadjointMaxwellSplitting(2; diamagnetic = false)
    coadjoint_maxwell_step!(st2, m2, ws2, w1 * τ)
    coadjoint_maxwell_step!(st2, m2, ws2, w0 * τ)
    coadjoint_maxwell_step!(st2, m2, ws2, w1 * τ)
    @test eltype(st4.U) === Complex{T}
    @test eltype(st4.A2) === T && eltype(st4.E2) === T
    @test st4.U != st0.U && st4.E2 != st0.E2
    for (a, b) in ((st4.U, st2.U), (st4.A2, st2.A2), (st4.E2, st2.E2))
        @test norm(a - b) / norm(b) <= 256 * eps(T)
    end
    @test abs(st4.A1_bar - st2.A1_bar) <= 256 * eps(T) * max(one(T), abs(st2.A1_bar))
    @test abs(st4.E1_bar - st2.E1_bar) <= 256 * eps(T) * max(one(T), abs(st2.E1_bar))

    # No cross-call potential carry: two order-4 explicit steps with st.U changed between them.
    st_reused = _copy_maxwell_state(st0)
    ws_reused = CoadjointMaxwellWorkspace(st_reused; implicit = false)
    m4 = CoadjointMaxwellSplitting(4; diamagnetic = false)
    coadjoint_maxwell_step!(st_reused, m4, ws_reused, τ)
    row1 = copy(st_reused.U[1, :])
    st_reused.U[1, :] .= st_reused.U[N ÷ 2, :]
    st_reused.U[N ÷ 2, :] .= row1
    st_fresh = _copy_maxwell_state(st_reused)
    ws_fresh = CoadjointMaxwellWorkspace(st_fresh; implicit = false)
    coadjoint_maxwell_step!(st_reused, m4, ws_reused, τ)
    coadjoint_maxwell_step!(st_fresh, m4, ws_fresh, τ)
    @test _matches_snapshot(st_reused, _snapshot(st_fresh))

    # Direct check that reuse_potential = true reads data.ϕ and recomputes J2 from st.A2.
    st_a = _copy_maxwell_state(st0)
    st_b = _copy_maxwell_state(st0)
    ws_a = CoadjointMaxwellWorkspace(st_a; implicit = false)
    ws_b = CoadjointMaxwellWorkspace(st_b; implicit = false)
    fill!(ws_a.data.ϕ, T(2.5))
    fill!(ws_a.data.J2, T(999.0))
    VlasovMethods._maxwell_fourier_step_V!(st_a, ws_a.data, τ, true)
    VlasovMethods._maxwell_fourier_step_V!(st_b, ws_b.data, τ, false)
    @test norm(st_a.U - st_b.U) / norm(st_b.U) > T(1e-2)
    @test st_a.E2 == st_b.E2
end

@testset "1D2V Fourier and spline order-4 Yoshida composition and reversibility, $T" for T in (
    Float64, Float32)
    L = T(4π)
    N = 32
    hbar = coadjoint_hbar(L, T(4), 4)
    τ = T(0.12)
    c = cbrt(T(2))
    w1 = inv(T(2) - c)
    w0 = -c * w1

    for basis in (CoadjointFourierBasis((zero(T), L), N; hbar),
        CoadjointSplineBasis((zero(T), L), N, 3; hbar))
        st0 = _make_perturbed_state(basis; rmax = 4, Np2 = 4)
        for dia in (false, true)
            st4 = _copy_maxwell_state(st0)
            st2 = _copy_maxwell_state(st0)
            ws4 = CoadjointMaxwellWorkspace(st4; implicit = dia)
            ws2 = CoadjointMaxwellWorkspace(st2; implicit = dia)
            m4 = CoadjointMaxwellSplitting(4; diamagnetic = dia)
            m2 = CoadjointMaxwellSplitting(2; diamagnetic = dia)
            coadjoint_maxwell_step!(st4, m4, ws4, τ)
            coadjoint_maxwell_step!(st2, m2, ws2, w1 * τ)
            coadjoint_maxwell_step!(st2, m2, ws2, w0 * τ)
            coadjoint_maxwell_step!(st2, m2, ws2, w1 * τ)
            @test eltype(st4.U) === Complex{T}
            @test eltype(st4.A2) === T && eltype(st4.E2) === T
            @test st4.A1_bar isa T && st4.E1_bar isa T
            @test st4.U != st0.U && st4.A2 != st0.A2 && st4.E2 != st0.E2
            for (a, b) in ((st4.U, st2.U), (st4.A2, st2.A2), (st4.E2, st2.E2))
                nb = norm(b)
                @test (iszero(nb) ? norm(a - b) : norm(a - b) / nb) <= 256 * eps(T)
            end
            @test abs(st4.A1_bar - st2.A1_bar) <=
                  256 * eps(T) * max(one(T), abs(st2.A1_bar))
            @test abs(st4.E1_bar - st2.E1_bar) <=
                  256 * eps(T) * max(one(T), abs(st2.E1_bar))

            # Time-reversibility: forward τ then backward -τ recovers st0.
            # Iterative Picard substeps (implicit or spline) stop at default tol = 64 eps(T).
            rev_bound = (dia || basis isa CoadjointSplineBasis) ? 1024 * eps(T) :
                        256 * eps(T)
            coadjoint_maxwell_step!(st4, m4, ws4, -τ)
            for (a, b) in ((st4.U, st0.U), (st4.A2, st0.A2), (st4.E2, st0.E2))
                nb = norm(b)
                @test (iszero(nb) ? norm(a - b) : norm(a - b) / nb) <= rev_bound
            end
            @test abs(st4.A1_bar - st0.A1_bar) <=
                  rev_bound * max(one(T), abs(st0.A1_bar))
            @test abs(st4.E1_bar - st0.E1_bar) <=
                  rev_bound * max(one(T), abs(st0.E1_bar))
        end
    end
end

@testset "Three-argument 1D2V coadjoint_maxwell_step! infers state type, $T" for T in (
    Float64, Float32)
    L = T(4π)
    hbar = coadjoint_hbar(L, T(4), 4)
    τ = T(0.02)
    for basis in (CoadjointFourierBasis((zero(T), L), 16; hbar),
        CoadjointSplineBasis((zero(T), L), 16, 3; hbar))
        st = _make_perturbed_state(basis; rmax = 4, Np2 = 3)
        for dia in (true, false), ord in (2, 4)

            ret = @inferred coadjoint_maxwell_step!(
                st, CoadjointMaxwellSplitting(ord; diamagnetic = dia), τ)
            @test ret === st && eltype(ret.U) === Complex{T}
        end
    end
end
