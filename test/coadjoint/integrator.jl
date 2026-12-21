using HDF5
using LinearAlgebra
using SparseArrays
using Test
using VlasovMethods
using VlasovMethods: VlasovMethod

const COADJOINT_INTEGRATOR_EXPORTS = (
    :CoadjointSplitting,
    :CoadjointWorkspace,
    :coadjoint_step!,
    :CoadjointIntegrator
)

function _modulated_maxwellian(::Type{T}, L::T; alpha::T = T(0.25),
        v_drift::T = T(0.35), v_th::T = one(T)) where {T <: AbstractFloat}
    k0 = T(2) * T(π) / L
    inv_norm = inv(sqrt(T(2) * T(π)) * v_th)
    return (x, v) -> begin
        xT = T(x)
        vT = T(v)
        dv = (vT - v_drift) / v_th
        (one(T) + alpha * cos(k0 * xT) + T(0.12) * sin(T(2) * k0 * xT)) *
        exp(-T(0.5) * dv^2) * inv_norm
    end
end

function _orthonormality_error(d::CoadjointOrbitDistribution{
        T, <:CoadjointFourierBasis{T}}) where {T}
    r = size(d.U, 2)
    return opnorm(adjoint(d.U) * d.U - Matrix{Complex{T}}(I, r, r))
end

function _orthonormality_error(d::CoadjointOrbitDistribution{
        T, <:CoadjointSplineBasis{T}}) where {T}
    r = size(d.U, 2)
    return opnorm(adjoint(d.U) * (d.basis.M * d.U) - Matrix{Complex{T}}(I, r, r))
end

function _cubic_casimir(d::CoadjointOrbitDistribution{
        T, <:CoadjointFourierBasis{T}}) where {T}
    A = (adjoint(d.U) * d.U) * Diagonal(d.Λ)
    return real(tr(A * A * A))
end

function _cubic_casimir(d::CoadjointOrbitDistribution{
        T, <:CoadjointSplineBasis{T}}) where {T}
    A = (adjoint(d.U) * (d.basis.M * d.U)) * Diagonal(d.Λ)
    return real(tr(A * A * A))
end

@testset "Exports and docstrings" begin
    exported = names(VlasovMethods)
    for sym in COADJOINT_INTEGRATOR_EXPORTS
        @test sym in exported
        @test Base.Docs.hasdoc(VlasovMethods, sym)
    end
    @test CoadjointIntegrator <: VlasovMethod
end

@testset "CoadjointSplitting and CoadjointWorkspace validation, $T" for T in (Float64, Float32)
    m_def = CoadjointSplitting()
    @test m_def.order == 2
    @test m_def.tol === nothing
    @test m_def.max_iterations == 20

    m_pos = CoadjointSplitting(4)
    @test m_pos.order == 4
    @test m_pos.tol === nothing
    @test m_pos.max_iterations == 20

    m_kw = CoadjointSplitting(; order = Int32(4), tol = T(1e-5), max_iterations = Int32(35))
    @test m_kw.order === 4
    @test m_kw.tol === T(1e-5)
    @test m_kw.max_iterations === 35

    m_zero_tol = CoadjointSplitting(2; tol = zero(T), max_iterations = 1)
    @test m_zero_tol.tol === zero(T)
    @test m_zero_tol.max_iterations == 1

    m_max_it = CoadjointSplitting(2; max_iterations = typemax(Int32))
    @test m_max_it.max_iterations == Int(typemax(Int32))

    for bad_order in (-2, 0, 1, 3, 6, true, false)
        @test_throws r"^ArgumentError: CoadjointSplitting: order" CoadjointSplitting(bad_order)
        @test_throws r"^ArgumentError: CoadjointSplitting: order" CoadjointSplitting(;
            order = bad_order)
    end

    for bad_tol in (-T(1e-6), T(NaN), T(Inf), -T(Inf))
        @test_throws r"^ArgumentError: CoadjointSplitting: tol" CoadjointSplitting(
            2; tol = bad_tol)
    end

    for bad_it in (-5, 0, Int64(typemax(Int32)) + 1, typemax(Int64))
        @test_throws r"^ArgumentError: CoadjointSplitting: max_iterations" CoadjointSplitting(
            2; max_iterations = bad_it)
    end

    L = T(4π)
    N = 12
    hbar = coadjoint_hbar(L, T(4.0), 4)
    fb = CoadjointFourierBasis((zero(T), L), N; hbar)
    sb = CoadjointSplineBasis((zero(T), L), N, 3; hbar)

    for basis in (fb, sb)
        ws = CoadjointWorkspace(basis, Int32(4))
        @test ws isa CoadjointWorkspace
        @test isconcretetype(typeof(ws))
        @test all(f -> isconcretetype(fieldtype(typeof(ws), f)), fieldnames(typeof(ws)))
        @test all(
            f -> isconcretetype(fieldtype(typeof(ws.data), f)), fieldnames(typeof(ws.data)))
        if basis isa CoadjointFourierBasis
            @test !hasfield(typeof(ws.data), :ρ)
        else
            @test !hasfield(typeof(ws.data), :rhs_pois)
        end
        @test ws.rank == 4
        @test ws.basis === basis

        d = CoadjointOrbitDistribution(basis, _modulated_maxwellian(T, L); rmax = 4)
        ws_d = CoadjointWorkspace(d)
        @test ws_d.rank == size(d.U, 2)
        @test ws_d.basis === basis

        for bad_r in (-1, 0, N + 1)
            @test_throws r"^ArgumentError: CoadjointWorkspace: rank" CoadjointWorkspace(
                basis, bad_r)
        end
    end
end

@testset "Step-time validation guards and zero step, $T" for T in (Float64, Float32)
    other_T = T === Float64 ? Float32 : Float64
    L = T(4π)
    N = 12
    r = 4
    hbar = coadjoint_hbar(L, T(4.0), r)
    f0 = _modulated_maxwellian(T, L)

    fb = CoadjointFourierBasis((zero(T), L), N; hbar)
    sb = CoadjointSplineBasis((zero(T), L), N, 3; hbar)
    df = CoadjointOrbitDistribution(fb, f0; rmax = r)
    ds = CoadjointOrbitDistribution(sb, f0; rmax = r)
    ws_f = CoadjointWorkspace(df)
    ws_s = CoadjointWorkspace(ds)
    method = CoadjointSplitting(2)

    for (d, ws, is_spline) in ((df, ws_f, false), (ds, ws_s, true))
        U_before = copy(d.U)
        other_kind_ws = is_spline ? ws_f : ws_s
        @test_throws r"^ArgumentError: coadjoint_step!: workspace basis kind" coadjoint_step!(
            d, method, other_kind_ws, T(0.1))
        @test d.U == U_before

        # Workspace mismatch is caught even when τ == 0
        @test_throws r"^ArgumentError: coadjoint_step!: workspace basis kind" coadjoint_step!(
            d, method, other_kind_ws, zero(T))
        @test d.U == U_before

        # Wrong element type
        b_other_T = is_spline ?
                    CoadjointSplineBasis((zero(other_T), other_T(L)), N, 3; hbar = other_T(hbar)) :
                    CoadjointFourierBasis((zero(other_T), other_T(L)), N; hbar = other_T(hbar))
        ws_other_T = CoadjointWorkspace(b_other_T, size(d.U, 2))
        @test_throws r"^ArgumentError: coadjoint_step!: workspace element type" coadjoint_step!(
            d, method, ws_other_T, T(0.1))
        @test d.U == U_before

        # Wrong N
        b_other_N = is_spline ?
                    CoadjointSplineBasis((zero(T), L), N + 2, 3; hbar) :
                    CoadjointFourierBasis((zero(T), L), N + 2; hbar)
        ws_other_N = CoadjointWorkspace(b_other_N, size(d.U, 2))
        @test_throws r"^ArgumentError: coadjoint_step!: workspace basis length" coadjoint_step!(
            d, method, ws_other_N, T(0.1))
        @test d.U == U_before

        # Wrong domain (shifted domain with same L, and different L)
        for bad_dom in ((-L / T(2), L / T(2)), (zero(T), T(2) * L))
            b_other_dom = is_spline ?
                          CoadjointSplineBasis(bad_dom, N, 3; hbar) :
                          CoadjointFourierBasis(bad_dom, N; hbar)
            ws_other_dom = CoadjointWorkspace(b_other_dom, size(d.U, 2))
            @test_throws r"^ArgumentError: coadjoint_step!: workspace domain" coadjoint_step!(
                d, method, ws_other_dom, T(0.1))
            @test d.U == U_before
        end

        # Wrong hbar
        b_other_h = is_spline ?
                    CoadjointSplineBasis((zero(T), L), N, 3; hbar = T(1.5) * hbar) :
                    CoadjointFourierBasis((zero(T), L), N; hbar = T(1.5) * hbar)
        ws_other_h = CoadjointWorkspace(b_other_h, size(d.U, 2))
        @test_throws r"^ArgumentError: coadjoint_step!: workspace hbar" coadjoint_step!(
            d, method, ws_other_h, T(0.1))
        @test d.U == U_before

        # Wrong spline degree
        if is_spline
            b_deg1 = CoadjointSplineBasis((zero(T), L), N, 1; hbar)
            ws_deg1 = CoadjointWorkspace(b_deg1, size(d.U, 2))
            @test_throws r"^ArgumentError: coadjoint_step!: workspace spline degree" coadjoint_step!(
                d, method, ws_deg1, T(0.1))
            @test d.U == U_before
        end

        # Wrong rank
        ws_other_r = CoadjointWorkspace(d.basis, size(d.U, 2) + 1)
        @test_throws r"^ArgumentError: coadjoint_step!: workspace rank" coadjoint_step!(
            d, method, ws_other_r, T(0.1))
        @test d.U == U_before

        # Non-finite τ (including Float64 value that overflows in Float32, printing τ as given)
        for bad_τ in (T(NaN), T(Inf), -T(Inf))
            @test_throws r"^ArgumentError: the step τ is not finite" coadjoint_step!(
                d, method, ws, bad_τ)
            @test d.U == U_before
        end
        if T === Float32
            err_τ = try
                coadjoint_step!(d, method, ws, 1.0e300)
                nothing
            catch e
                e
            end
            @test err_τ isa ArgumentError
            @test occursin("1.0e300", sprint(showerror, err_τ))
            @test d.U == U_before

            # tol that is finite in Float64 but overflows in Float32
            m_ovf_tol = CoadjointSplitting(2; tol = 1.0e39)
            @test_throws r"^ArgumentError: coadjoint_step!: tol must convert to a finite" coadjoint_step!(
                d, m_ovf_tol, ws, T(0.1))
            @test d.U == U_before
        end

        # Non-finite entries in d.U and d.Λ
        d_bad_u = CoadjointOrbitDistribution(d.basis, copy(d.U), copy(d.Λ))
        d_bad_u.U[2, 1] = Complex{T}(T(NaN), zero(T))
        @test_throws r"^ArgumentError: coadjoint_step!: d\.U contains non-finite" coadjoint_step!(
            d_bad_u, method, ws, T(0.1))
        @test isnan(real(d_bad_u.U[2, 1]))
        @test d_bad_u.U[1, 1] == U_before[1, 1]

        d_bad_l = CoadjointOrbitDistribution(d.basis, copy(d.U), copy(d.Λ))
        d_bad_l.Λ[1] = T(Inf)
        U_bad_l = copy(d_bad_l.U)
        @test_throws r"^ArgumentError: coadjoint_step!: d\.Λ contains non-finite" coadjoint_step!(
            d_bad_l, method, ws, T(0.1))
        @test d_bad_l.U == U_bad_l

        # A rebound d.U with the wrong row count, and a resized d.Λ
        d_bad_shape_u = CoadjointOrbitDistribution(d.basis, copy(d.U), copy(d.Λ))
        d_bad_shape_u.U = zeros(Complex{T}, N + 1, size(d.U, 2))
        @test_throws r"^DimensionMismatch: coadjoint_step!: d\.U has" coadjoint_step!(
            d_bad_shape_u, method, ws, T(0.1))

        d_bad_shape_l = CoadjointOrbitDistribution(d.basis, copy(d.U), copy(d.Λ))
        push!(d_bad_shape_l.Λ, zero(T))
        @test_throws r"^DimensionMismatch: coadjoint_step!: d\.Λ has length" coadjoint_step!(
            d_bad_shape_l, method, ws, T(0.1))

        # Zero step returns d unchanged for both orders
        for ord in (2, 4)
            m_ord = CoadjointSplitting(ord)
            for z in (zero(T), -zero(T))
                ret = coadjoint_step!(d, m_ord, ws, z)
                @test ret === d
                @test d.U == U_before
            end
        end

        # Hostile tiny positive steps stay finite and orthonormal
        for tiny_τ in (nextfloat(zero(T)), floatmin(T), eps(T))
            d_tiny = CoadjointOrbitDistribution(d.basis, copy(d.U), copy(d.Λ))
            coadjoint_step!(d_tiny, method, ws, tiny_τ)
            @test all(isfinite, d_tiny.U)
            @test _orthonormality_error(d_tiny) <= 512 * eps(T) * sqrt(T(N))
        end
    end
end

@testset "Structure preservation and time-reversibility, $T" for T in (Float64, Float32)
    L = T(4π)
    N = 32
    r = 6
    hbar = coadjoint_hbar(L, T(4.0), r)
    f0 = _modulated_maxwellian(T, L)
    tol_struct = T(512) * eps(T) * sqrt(T(N))

    domains = ((zero(T), L), (-L / T(2), L / T(2)))
    for dom in domains
        fb = CoadjointFourierBasis(dom, N; hbar)
        sb = CoadjointSplineBasis(dom, N, 3; hbar)

        for (basis, is_fourier) in ((fb, true), (sb, false))
            for ord in (2, 4)
                d = CoadjointOrbitDistribution(basis, f0; rmax = r)
                ws = CoadjointWorkspace(d)
                method = CoadjointSplitting(ord)
                U0 = copy(d.U)
                inv0 = coadjoint_invariants(d)
                c3_0 = _cubic_casimir(d)
                τ = T(0.12)

                for _ in 1:8
                    ret = coadjoint_step!(d, method, ws, τ)
                    @test ret === d
                end

                @test eltype(d) === T
                @test size(d.U) == size(U0)
                @test norm(d.U - U0) > T(1e-3)

                inv1 = coadjoint_invariants(d)
                c3_1 = _cubic_casimir(d)
                @test _orthonormality_error(d) <= tol_struct
                @test abs(inv1.mass - inv0.mass) / inv0.mass <= tol_struct
                @test abs(inv1.purity_casimir - inv0.purity_casimir) /
                      inv0.purity_casimir <= tol_struct
                @test abs(c3_1 - c3_0) / abs(c3_0) <= tol_struct
                if is_fourier
                    @test abs(inv1.momentum - inv0.momentum) <=
                          tol_struct * max(abs(inv0.momentum), inv0.mass)
                end

                # Exact time-reversibility: forward +τ then backward -τ (3 steps each)
                d_rev = CoadjointOrbitDistribution(basis, copy(U0), copy(d.Λ))
                for _ in 1:3
                    coadjoint_step!(d_rev, method, ws, τ)
                end
                @test norm(d_rev.U - U0) > T(1e-3)
                for _ in 1:3
                    coadjoint_step!(d_rev, method, ws, -τ)
                end
                @test norm(d_rev.U - U0) / norm(U0) <= tol_struct

                # Convenience 3-argument coadjoint_step! matches 4-argument form
                if dom == domains[1]
                    d_a = CoadjointOrbitDistribution(basis, copy(U0), copy(d.Λ))
                    d_b = CoadjointOrbitDistribution(basis, copy(U0), copy(d.Λ))
                    coadjoint_step!(d_a, method, ws, τ)
                    coadjoint_step!(d_b, method, τ)
                    @test isapprox(d_a.U, d_b.U; rtol = 8 * eps(T), atol = 8 * eps(T))
                end
            end
        end
    end
end

@testset "Temporal convergence order (Float64)" begin
    L = 4π
    N = 16
    r = 6
    hbar = coadjoint_hbar(L, 4.0, r)
    f0 = _modulated_maxwellian(Float64, L; alpha = 0.3, v_drift = 0.4)
    T_final = 0.4

    fb = CoadjointFourierBasis((0.0, L), N; hbar)
    sb = CoadjointSplineBasis((0.0, L), N, 3; hbar)

    for basis in (fb, sb)
        d0 = CoadjointOrbitDistribution(basis, f0; rmax = r)
        inv0 = coadjoint_invariants(d0)
        ws = CoadjointWorkspace(d0)

        # Fine reference via 4th-order splitting at 64 substeps
        d_ref = CoadjointOrbitDistribution(basis, copy(d0.U), copy(d0.Λ))
        m4_ref = CoadjointSplitting(4; tol = 1e-14, max_iterations = 40)
        for _ in 1:64
            coadjoint_step!(d_ref, m4_ref, ws, T_final / 64)
        end

        # Cross-check fine 2nd-order reference agrees with fine 4th-order reference
        d_ref2 = CoadjointOrbitDistribution(basis, copy(d0.U), copy(d0.Λ))
        m2_ref = CoadjointSplitting(2; tol = 1e-14, max_iterations = 40)
        for _ in 1:128
            coadjoint_step!(d_ref2, m2_ref, ws, T_final / 128)
        end
        @test norm(d_ref.U - d_ref2.U) / norm(d_ref.U) < 1e-5

        # 2nd-order Strang convergence
        nsteps_2 = (4, 8, 16)
        errs_2 = Float64[]
        edrifts_2 = Float64[]
        m2 = CoadjointSplitting(2; tol = 1e-14, max_iterations = 40)
        for ns in nsteps_2
            d = CoadjointOrbitDistribution(basis, copy(d0.U), copy(d0.Λ))
            dt = T_final / ns
            for _ in 1:ns
                coadjoint_step!(d, m2, ws, dt)
            end
            push!(errs_2, norm(d.U - d_ref.U) / norm(d_ref.U))
            push!(edrifts_2, abs(coadjoint_invariants(d).energy - inv0.energy) /
                             inv0.energy)
        end
        orders_2 = [log2(errs_2[i] / errs_2[i + 1]) for i in 1:(length(errs_2) - 1)]
        for p in orders_2
            @test 1.85 <= p <= 2.2
        end
        @test edrifts_2[end] < 5e-4

        # 4th-order Yoshida convergence
        nsteps_4 = (2, 4, 8)
        errs_4 = Float64[]
        edrifts_4 = Float64[]
        m4 = CoadjointSplitting(4; tol = 1e-14, max_iterations = 40)
        for ns in nsteps_4
            d = CoadjointOrbitDistribution(basis, copy(d0.U), copy(d0.Λ))
            dt = T_final / ns
            for _ in 1:ns
                coadjoint_step!(d, m4, ws, dt)
            end
            push!(errs_4, norm(d.U - d_ref.U) / norm(d_ref.U))
            push!(edrifts_4, abs(coadjoint_invariants(d).energy - inv0.energy) /
                             inv0.energy)
        end
        orders_4 = [log2(errs_4[i] / errs_4[i + 1]) for i in 1:(length(errs_4) - 1)]
        for p in orders_4
            @test 3.7 <= p <= 4.3
        end
        @test errs_4[end] < errs_2[end] / 50
        @test edrifts_4[end] < 1e-5
    end
end

@testset "CFL-free stability and Husimi positivity, $T" for T in (Float64, Float32)
    L = T(2π)
    N = 16
    r = 8
    V_eff = T(4.0)
    # Use r_hbar = 12 so hbar = 2π * 4 / (12π) = 2/3, giving 2 * hbar ≈ 1.333 < τ_big = 1.5
    hbar = coadjoint_hbar(L, V_eff, 12)
    # hx = 2π / 16 ≈ 0.393, hx / V_eff ≈ 0.098, 2 * hbar ≈ 1.333 -> τ = 1.5 exceeds both
    τ_big = T(1.5)
    f0 = _modulated_maxwellian(T, L; alpha = T(0.15), v_drift = T(0.2))
    x_eval = collect(range(zero(T), L - L / T(16); length = 16))
    v_eval = collect(range(-V_eff, V_eff; length = 17))

    fb = CoadjointFourierBasis((zero(T), L), N; hbar)
    sb = CoadjointSplineBasis((zero(T), L), N, 3; hbar)

    @test τ_big > fb.hx / V_eff
    @test τ_big > T(2) * hbar

    for basis in (fb, sb)
        d = CoadjointOrbitDistribution(basis, f0; rmax = r)
        ws = CoadjointWorkspace(d)
        method = CoadjointSplitting(2; max_iterations = 40)
        E0 = coadjoint_invariants(d).energy
        max_rel_edrift = zero(T)

        for step in 1:10
            coadjoint_step!(d, method, ws, τ_big)
            @test all(isfinite, d.U)
            E = coadjoint_invariants(d).energy
            max_rel_edrift = max(max_rel_edrift, abs(E - E0) / abs(E0))
            if step in (1, 5, 10)
                H = husimi_distribution(d, x_eval, v_eval)
                @test eltype(H) === T
                @test all(isfinite, H)
                @test minimum(H) >= zero(T)
            end
        end

        @test max_rel_edrift < T(0.2)
        @test _orthonormality_error(d) <= T(512) * eps(T) * sqrt(T(N))
    end

    # Paired negative control: oscillatory pure state has negative Wigner values while Husimi ≥ 0
    k1 = T(2) * T(π) / L
    psi_cat = [Complex{T}(cos(k1 * x) + cos(T(3) * k1 * x)) for x in fb.x]
    psi_cat ./= norm(psi_cat)
    d_cat = CoadjointOrbitDistribution(fb, reshape(psi_cat, N, 1), T[one(T)])
    coadjoint_step!(d_cat, CoadjointSplitting(2), T(0.25))
    W_cat = wigner_distribution(d_cat, x_eval, v_eval)
    H_cat = husimi_distribution(d_cat, x_eval, v_eval)
    @test minimum(W_cat) < -T(1e-3)
    @test minimum(H_cat) >= zero(T)
end

@testset "Spline Picard non-convergence rollback, $T" for T in (Float64, Float32)
    L = T(4π)
    N = 12
    r = 4
    hbar = coadjoint_hbar(L, T(4.0), r)
    sb = CoadjointSplineBasis((zero(T), L), N, 3; hbar)
    d = CoadjointOrbitDistribution(sb, _modulated_maxwellian(T, L; alpha = T(0.4)); rmax = r)
    ws = CoadjointWorkspace(d)
    U0 = copy(d.U)

    # Order 2 failure on substep 1
    m2_fail = CoadjointSplitting(2; tol = zero(T), max_iterations = 1)
    err_m2 = try
        coadjoint_step!(d, m2_fail, ws, T(0.25))
        nothing
    catch e
        e
    end
    @test err_m2 isa ErrorException
    @test_throws r"^coadjoint_step!: spline Picard iteration failed to converge" coadjoint_step!(
        d, m2_fail, ws, T(0.25))
    @test d.U == U0

    # Order 4 failure on substep 1
    m4_fail = CoadjointSplitting(4; tol = zero(T), max_iterations = 1)
    @test_throws r"^coadjoint_step!: spline Picard iteration failed to converge" coadjoint_step!(
        d, m4_fail, ws, T(0.25))
    @test d.U == U0

    # Order 4 failure specifically on Yoshida substep 2 (where |w_0| > w_1):
    # Find an iteration budget well above round-off where Strang(w_1 * τ) succeeds
    # (mutating d.U on substep 1) while Strang(w_0 * τ) fails on substep 2.
    w1 = inv(T(2) - cbrt(T(2)))
    τ_mid = T(3.0)
    tol_mid = T === Float64 ? 1.0e-10 : 1.0f-5
    chosen_it = nothing
    for it in 1:15
        d_sub1 = CoadjointOrbitDistribution(sb, copy(U0), copy(d.Λ))
        m_sub = CoadjointSplitting(2; tol = tol_mid, max_iterations = it)
        ok1 = try
            coadjoint_step!(d_sub1, m_sub, ws, w1 * τ_mid)
            true
        catch e
            e isa ErrorException ? false : rethrow()
        end
        ok1 || continue
        d_yosh = CoadjointOrbitDistribution(sb, copy(U0), copy(d.Λ))
        m_yosh = CoadjointSplitting(4; tol = tol_mid, max_iterations = it)
        ok4 = try
            coadjoint_step!(d_yosh, m_yosh, ws, τ_mid)
            true
        catch e
            e isa ErrorException ? false : rethrow()
        end
        if !ok4
            chosen_it = it
            break
        end
    end
    @test chosen_it !== nothing
    d_y = CoadjointOrbitDistribution(sb, copy(U0), copy(d.Λ))
    m_y = CoadjointSplitting(4; tol = tol_mid, max_iterations = chosen_it)
    @test_throws r"^coadjoint_step!: spline Picard iteration failed to converge" coadjoint_step!(
        d_y, m_y, ws, τ_mid)
    @test d_y.U == U0

    # Scaled substep τ/hbar overflow throws ErrorException and rolls back d.U
    sb_small_h = CoadjointSplineBasis((zero(T), L), N, 3; hbar = T(0.25))
    d_small_h = CoadjointOrbitDistribution(sb_small_h, copy(U0), copy(d.Λ))
    ws_small_h = CoadjointWorkspace(d_small_h)
    @test_throws r"^coadjoint_step!: scaled substep τ/hbar overflowed" coadjoint_step!(
        d_small_h, CoadjointSplitting(2), ws_small_h, floatmax(T))
    @test d_small_h.U == U0

    # Verify spline potential assembly table reproduces mass matrix M for unit potential
    V_unit = VlasovMethods._assemble_spline_potential!(ws.data, sb, ones(T, N))
    @test isapprox(V_unit, nonzeros(sb.M); rtol = 32 * eps(T))
end

@testset "Spline Picard scale on uniform, small-amplitude, zero, and tiny-scale states, $T" for T in (Float64,
    Float32)
    L = T(4π)
    N = 12
    r = 4
    hbar = coadjoint_hbar(L, T(4.0), r)
    sb = CoadjointSplineBasis((zero(T), L), N, 3; hbar)
    fb = CoadjointFourierBasis((zero(T), L), N; hbar)
    tol_struct = T(512) * eps(T) * sqrt(T(N))

    # Exact uniform Maxwellian (alpha = 0) and small-amplitude perturbation (alpha = 1e-3)
    N_uni = 32
    r_uni = 6
    hbar_uni = coadjoint_hbar(L, T(4.0), r_uni)
    sb_uni = CoadjointSplineBasis((zero(T), L), N_uni, 3; hbar = hbar_uni)
    tol_uni = T(512) * eps(T) * sqrt(T(N_uni))
    for alpha in (zero(T), T(1e-3))
        f_small = (x, v) -> (one(T) + alpha * cos(T(0.5) * T(x))) *
                            exp(-T(0.5) * T(v)^2) / sqrt(T(2π))
        ds_init = CoadjointOrbitDistribution(sb_uni, f_small; rmax = r_uni)
        ws_s = CoadjointWorkspace(ds_init)
        inv0 = coadjoint_invariants(ds_init)
        for ord in (2, 4)
            d = CoadjointOrbitDistribution(sb_uni, copy(ds_init.U), copy(ds_init.Λ))
            coadjoint_step!(d, CoadjointSplitting(ord), ws_s, T(0.1))
            @test eltype(d) === T
            @test all(isfinite, d.U)
            @test _orthonormality_error(d) <= tol_uni
            inv1 = coadjoint_invariants(d)
            @test abs(inv1.mass - inv0.mass) / inv0.mass <= tol_uni
        end
    end

    # Zero-weight state (Λ == 0) converges cleanly on both bases and both orders
    d_base_s = CoadjointOrbitDistribution(sb, _modulated_maxwellian(T, L); rmax = r)
    d_base_f = CoadjointOrbitDistribution(fb, _modulated_maxwellian(T, L); rmax = r)
    for (basis, d_base) in ((sb, d_base_s), (fb, d_base_f))
        ws_z = CoadjointWorkspace(d_base)
        for ord in (2, 4)
            dz = CoadjointOrbitDistribution(basis, copy(d_base.U), zeros(T, size(d_base.U, 2)))
            coadjoint_step!(dz, CoadjointSplitting(ord), ws_z, T(0.1))
            @test eltype(dz) === T
            @test all(isfinite, dz.U)
            @test _orthonormality_error(dz) <= tol_struct
        end
    end

    # Tiny-scale perturbation (Λ * 1e-8): scale must shrink linearly with Λ (not floor at 1)
    d_mod = CoadjointOrbitDistribution(sb, _modulated_maxwellian(T, L; alpha = T(0.4)); rmax = r)
    Λ_tiny = d_mod.Λ .* T(1e-8)
    ws_tiny = CoadjointWorkspace(d_mod)
    τ_tiny = T(1e9)
    # With default max_iterations, tiny-scale step converges cleanly
    d_tiny_ok = CoadjointOrbitDistribution(sb, copy(d_mod.U), copy(Λ_tiny))
    coadjoint_step!(d_tiny_ok, CoadjointSplitting(2), ws_tiny, τ_tiny)
    @test all(isfinite, d_tiny_ok.U)
    @test _orthonormality_error(d_tiny_ok) <= tol_struct

    # With tol = 1e-6 and max_iterations = 1, mass-scaled phi_floor ≈ 1.4e-7 rejects iteration 1
    # (residual ≈ 6.2e-11, res / phi_floor ≈ 4.5e-4 > 1e-6), whereas a floor of one(T) accepts it.
    d_tiny_strict = CoadjointOrbitDistribution(sb, copy(d_mod.U), copy(Λ_tiny))
    U_tiny_before = copy(d_tiny_strict.U)
    @test_throws r"^coadjoint_step!: spline Picard iteration failed to converge" coadjoint_step!(
        d_tiny_strict, CoadjointSplitting(2; tol = T(1e-6), max_iterations = 1), ws_tiny, τ_tiny)
    @test d_tiny_strict.U == U_tiny_before
end

@testset "Phase overflow guards and Fourier rollback, $T" for T in (Float64, Float32)
    L = T(4π)
    N = 12
    r = 4
    hbar = coadjoint_hbar(L, T(4.0), r)
    f0 = _modulated_maxwellian(T, L)
    fb = CoadjointFourierBasis((zero(T), L), N; hbar)
    df0 = CoadjointOrbitDistribution(fb, f0; rmax = r)
    ws_f = CoadjointWorkspace(df0)

    # Extreme finite τ throws ErrorException (never DomainError) and leaves d.U bit-exact
    for ord in (2, 4), τ in (floatmax(T) / T(2), floatmax(T))

        d = CoadjointOrbitDistribution(fb, copy(df0.U), copy(df0.Λ))
        U_before = copy(d.U)
        @test_throws r"^coadjoint_step!: Fourier (potential kick|kinetic) phase overflowed" coadjoint_step!(
            d, CoadjointSplitting(ord), ws_f, τ)
        @test d.U == U_before
    end

    # Extreme Λ overflows Fourier potential kick phase specifically and rolls back d.U
    for ord in (2, 4)
        d_bigL = CoadjointOrbitDistribution(
            fb, copy(df0.U), fill(floatmax(T) / T(2), size(df0.U, 2)))
        U_before = copy(d_bigL.U)
        @test_throws r"^coadjoint_step!: Fourier potential kick phase overflowed" coadjoint_step!(
            d_bigL, CoadjointSplitting(ord), ws_f, T(0.1))
        @test d_bigL.U == U_before
    end

    # The first half kick is skipped (uniform density, zero potential) and the second half
    # kick overflows: the message names the Fourier kick, and d.U rolls back bit-exact.
    bf = CoadjointFourierBasis((zero(T), one(T)), 8; hbar = T(1e-3))
    v = Complex{T}[1 + im, 1 - im, -1 + im, 1 + im, -1 - im, 1 + im, 1 - im, 1 + im] ./ 4
    d_second = CoadjointOrbitDistribution(bf, reshape(v, 8, 1), T[floatmax(T) / 16])
    ws_second = CoadjointWorkspace(d_second)
    U_second = copy(d_second.U)
    @test all(iszero,
        VlasovMethods._fourier_density_potential!(
            ws_second.data, bf, copy(d_second.U), d_second.Λ))
    @test_throws r"^coadjoint_step!: Fourier potential kick phase overflowed" coadjoint_step!(
        d_second, CoadjointSplitting(2), ws_second, T(64))
    @test d_second.U == U_second

    # Zero-weight state skips potential kick and hits Fourier kinetic phase overflow guard
    d_zeroL = CoadjointOrbitDistribution(fb, copy(df0.U), zeros(T, size(df0.U, 2)))
    U_before_z = copy(d_zeroL.U)
    @test_throws r"^coadjoint_step!: Fourier kinetic phase overflowed" coadjoint_step!(
        d_zeroL, CoadjointSplitting(2), ws_f, floatmax(T) / T(2))
    @test d_zeroL.U == U_before_z

    # Yoshida substep 1 mutates d.U, substep 2 (|w_0| > w_1) overflows the kinetic phase product
    # τ_sub * T_kin -> full rollback
    w1 = inv(T(2) - cbrt(T(2)))
    τ_yosh_ovf = floatmax(T) / (T(1.5) * maximum(fb.T_kin))
    d_sub1 = CoadjointOrbitDistribution(fb, copy(df0.U), zeros(T, size(df0.U, 2)))
    coadjoint_step!(d_sub1, CoadjointSplitting(2), ws_f, w1 * τ_yosh_ovf)
    @test d_sub1.U != df0.U

    d_yosh = CoadjointOrbitDistribution(fb, copy(df0.U), zeros(T, size(df0.U, 2)))
    U_before_y = copy(d_yosh.U)
    @test_throws r"^coadjoint_step!: Fourier kinetic phase overflowed" coadjoint_step!(
        d_yosh, CoadjointSplitting(4), ws_f, τ_yosh_ovf)
    @test d_yosh.U == U_before_y

    # Spline kinetic exponential phase overflow (s_T = half_τ / hbar finite, τ_sub * T_eig overflows)
    sb_kin = CoadjointSplineBasis((zero(T), L), N, 3; hbar = T(10.0))
    ds_kin0 = CoadjointOrbitDistribution(sb_kin, f0; rmax = r)
    ds_kin = CoadjointOrbitDistribution(
        sb_kin, copy(ds_kin0.U), zeros(T, size(ds_kin0.U, 2)))
    ws_kin = CoadjointWorkspace(ds_kin)
    U_before_sk = copy(ds_kin.U)
    @test_throws r"^coadjoint_step!: spline kinetic phase overflowed" coadjoint_step!(
        ds_kin, CoadjointSplitting(2), ws_kin, floatmax(T) / T(2))
    @test ds_kin.U == U_before_sk
end

@testset "Spline Picard dimensional floor scaling, $T" for T in (Float64, Float32)
    # Small-L uniform Maxwellians converge cleanly (phi_floor scales as sqrt(N) * mass * L / (4π^2))
    for (L_val, N_small, ord) in ((0.001, 128, 2), (4π * 1e-4, 64, 4))
        L_s = T(L_val)
        r_s = 6
        hbar_s = coadjoint_hbar(L_s, T(4.0), r_s)
        sb_s = CoadjointSplineBasis((zero(T), L_s), N_small, 3; hbar = hbar_s)
        f_uni = (x, v) -> (one(T) / L_s) * exp(-T(0.5) * (T(v) - T(0.5))^2) / sqrt(T(2π))
        ds_s = CoadjointOrbitDistribution(sb_s, f_uni; rmax = r_s)
        ws_s = CoadjointWorkspace(ds_s)
        d_s = CoadjointOrbitDistribution(sb_s, copy(ds_s.U), copy(ds_s.Λ))
        coadjoint_step!(d_s, CoadjointSplitting(ord), ws_s, one(T))
        @test eltype(d_s) === T
        @test all(isfinite, d_s.U)
        @test _orthonormality_error(d_s) <= T(512) * eps(T) * sqrt(T(N_small))
    end

    # Large-L reversibility holds without early Picard termination from an inflated L^2 floor
    let N_lg = 16, r_lg = 4, tol_lg = T(512) * eps(T) * sqrt(T(N_lg))
        alpha_lg = T === Float64 ? T(0.01) : T(0.05)
        v_drift_lg = T === Float64 ? T(2.0) : T(4.0)
        for L_val in (500.0, 1000.0)
            L_lg = T(L_val)
            hbar_lg = coadjoint_hbar(L_lg, T(4.0), r_lg)
            sb_lg = CoadjointSplineBasis((zero(T), L_lg), N_lg, 3; hbar = hbar_lg)
            f_lg = (x, v) -> (one(T) + alpha_lg * cos(T(2π) * T(x) / L_lg)) *
                             exp(-T(0.5) * (T(v) - v_drift_lg)^2) / sqrt(T(2π))
            d0_lg = CoadjointOrbitDistribution(sb_lg, f_lg; rmax = r_lg)
            ws_lg = CoadjointWorkspace(d0_lg)
            d_lg = CoadjointOrbitDistribution(sb_lg, copy(d0_lg.U), copy(d0_lg.Λ))
            coadjoint_step!(d_lg, CoadjointSplitting(2), ws_lg, T(0.5))
            coadjoint_step!(d_lg, CoadjointSplitting(2), ws_lg, -T(0.5))
            @test eltype(d_lg) === T
            @test norm(d_lg.U - d0_lg.U) / norm(d0_lg.U) <= tol_lg
        end
    end

    # Concentrated spike state where norm(ϕ_bar) > phi_floor: must use max(norm(ϕ_bar), phi_floor)
    let L_sp = T(4π), N_sp = 64, r_sp = 2
        hbar_sp = coadjoint_hbar(L_sp, T(4.0), r_sp)
        sb_sp = CoadjointSplineBasis((zero(T), L_sp), N_sp, 3; hbar = hbar_sp)
        f_spike = (x, v) -> exp(-T(0.5) * ((T(x) - L_sp / T(2)) / (L_sp / T(64)))^2) *
                            exp(-T(0.5) * T(v)^2)
        d_sp = CoadjointOrbitDistribution(sb_sp, f_spike; rmax = r_sp)
        ws_sp = CoadjointWorkspace(d_sp)
        coadjoint_step!(d_sp, CoadjointSplitting(2; tol = T(8.5e-7), max_iterations = 1),
            ws_sp, T(50.0))
        @test eltype(d_sp) === T
        @test all(isfinite, d_sp.U)
        @test _orthonormality_error(d_sp) <= T(512) * eps(T) * sqrt(T(N_sp))
    end

    # sqrt(N) factor in phi_floor: small-amplitude state on N = 64 where scale == phi_floor
    let L_n = T(4π), N_n = 64, r_n = 4
        hbar_n = coadjoint_hbar(L_n, T(4.0), r_n)
        sb_n = CoadjointSplineBasis((zero(T), L_n), N_n, 3; hbar = hbar_n)
        f_n = (x, v) -> (one(T) + T(0.25) * cos(T(2) * T(2π) * T(x) / L_n)) *
                        exp(-T(0.5) * (T(v) - T(0.5))^2) / sqrt(T(2π))
        d_n = CoadjointOrbitDistribution(sb_n, f_n; rmax = r_n)
        ws_n = CoadjointWorkspace(d_n)
        coadjoint_step!(d_n, CoadjointSplitting(2; tol = T(2.5e-4), max_iterations = 1),
            ws_n, T(200.0))
        @test eltype(d_n) === T
        @test all(isfinite, d_n.U)
        @test _orthonormality_error(d_n) <= T(512) * eps(T) * sqrt(T(N_n))
    end

    # Sub-eps(T) scale invariance: no hardcoded eps(T) clamp in phi_floor
    let N_se = 12, r_se = 4, tol_se = T(512) * eps(T) * sqrt(T(N_se))
        L_se, hbar_se, Λ_se = T === Float64 ? (1.0e-20, 1.0e-90, 1.0e-70) :
                              (1.0f-10, 1.0f-20, 1.0f-15)
        sb_se = CoadjointSplineBasis((zero(T), L_se), N_se, 3; hbar = hbar_se)
        f_se = (x, v) -> (one(T) + T(0.3) * cos(T(2π) * T(x) / L_se)) *
                         exp(-T(0.5) * (T(v) / sb_se.hv)^2)
        d0_se = CoadjointOrbitDistribution(sb_se, f_se; rmax = r_se)
        d_se = CoadjointOrbitDistribution(
            sb_se, copy(d0_se.U), fill(Λ_se, size(d0_se.U, 2)))
        U0_se = copy(d_se.U)
        ws_se = CoadjointWorkspace(d_se)
        coadjoint_step!(d_se, CoadjointSplitting(2), ws_se, one(T))
        @test norm(d_se.U - U0_se) > T(1e-3) * norm(U0_se)
        coadjoint_step!(d_se, CoadjointSplitting(2), ws_se, -one(T))
        @test eltype(d_se) === T
        @test all(isfinite, d_se.U)
        @test norm(d_se.U - U0_se) / norm(U0_se) <= tol_se
    end

    # Picard floor mass * L * c beyond floatmax(T) while the potential stays finite -> overflow
    # error, not a Picard failure, and d.U restored
    let N_fl = 8
        L_fl, Λ_fl, hbar_fl = T === Float64 ? (2.0^30, 1.0e301, 1.0e301) :
                              (1.0f6, 1.0f34, 1.0f34)
        sb_fl = CoadjointSplineBasis((zero(T), L_fl), N_fl, 3; hbar = hbar_fl)
        U_fl = fill(Complex{T}(one(T) / sqrt(sum(sb_fl.M))), N_fl, 1)
        d_fl = CoadjointOrbitDistribution(sb_fl, U_fl, T[Λ_fl])
        ws_fl = CoadjointWorkspace(d_fl)
        U_before_fl = copy(d_fl.U)
        @test_throws r"^coadjoint_step!: spline Picard floor overflowed" coadjoint_step!(
            d_fl, CoadjointSplitting(2), ws_fl, T(0.1))
        @test d_fl.U == U_before_fl
    end

    # c V beyond floatmax(T) while τ/hbar and the Picard floor stay finite -> overflow error
    # before any factorisation, and d.U restored
    let sb_pd = CoadjointSplineBasis((zero(T), T(4π)), 16, 3; hbar = T(0.1))
        d_pd = CoadjointOrbitDistribution(
            sb_pd, Matrix{Complex{T}}(I, 16, 2), T[6000, 4000])
        ws_pd = CoadjointWorkspace(d_pd)
        U_before_pd = copy(d_pd.U)
        @test_throws r"^coadjoint_step!: spline Padé matrix overflowed" coadjoint_step!(
            d_pd, CoadjointSplitting(2), ws_pd, T(0.05) * floatmax(T))
        @test d_pd.U == U_before_pd
    end
end

@testset "Forward-time analytical free streaming and basis cross-check, $T" for T in (
    Float64, Float32)
    L = T(4π)
    N = 32
    k_fund = T(2) * T(π) / L
    k1 = k_fund
    k2 = T(2) * k_fund
    τ_free = T(0.5)
    tol_free = T(32) * eps(T)

    # Free-streaming two-mode superposition: exact Fourier evolution and +x wavepacket drift
    for hbar in (one(T), T(0.7))
        fb = CoadjointFourierBasis((zero(T), L), N; hbar)
        c1 = Complex{T}(T(0.8))
        c2 = Complex{T}(T(0.6))
        ψ0 = [c1 * cis(k1 * x) + c2 * cis(k2 * x) for x in fb.x]
        nrm = norm(ψ0)
        ψ0 ./= nrm
        c1n = c1 / nrm
        c2n = c2 / nrm
        ψ_exact = [c1n * cis(k1 * x - τ_free * (hbar * k1^2 / T(2))) +
                   c2n * cis(k2 * x - τ_free * (hbar * k2^2 / T(2))) for x in fb.x]
        v_group = hbar * (k1 + k2) / T(2)
        circular_center(ψ) = angle(sum(abs2(ψ[j]) * cis(k_fund * fb.x[j]) for j in 1:N)) /
                             k_fund

        @test abs(circular_center(ψ0)) <= tol_free

        for ord in (2, 4)
            d = CoadjointOrbitDistribution(fb, reshape(copy(ψ0), N, 1), T[zero(T)])
            ws = CoadjointWorkspace(d)
            coadjoint_step!(d, CoadjointSplitting(ord), ws, τ_free)
            @test eltype(d) === T
            @test all(isfinite, d.U)
            @test norm(d.U[:, 1] - ψ_exact) / norm(ψ_exact) <= tol_free
            xc = circular_center(d.U[:, 1])
            @test xc > zero(T)
            @test isapprox(xc, v_group * τ_free; rtol = tol_free)
        end
    end

    # Smooth interacting (Λ > 0) forward-time cross-check between Fourier and cubic B-spline bases
    r_int = 6
    hbar_int = coadjoint_hbar(L, T(4.0), r_int)
    f0 = _modulated_maxwellian(T, L)
    fb_int = CoadjointFourierBasis((zero(T), L), N; hbar = hbar_int)
    sb_int = CoadjointSplineBasis((zero(T), L), N, 3; hbar = hbar_int)
    df0 = CoadjointOrbitDistribution(fb_int, f0; rmax = r_int)
    ds0 = CoadjointOrbitDistribution(sb_int, f0; rmax = r_int)
    x_eval = collect(range(zero(T), L - L / T(N); length = N))
    v_eval = collect(range(-T(4.0), T(4.0); length = 17))
    W0 = wigner_distribution(df0, x_eval, v_eval)
    τ_int = T(0.4)
    tol_cross = T === Float64 ? 1.0e-5 : 1.0f-4

    for ord in (2, 4)
        df = CoadjointOrbitDistribution(fb_int, copy(df0.U), copy(df0.Λ))
        ds = CoadjointOrbitDistribution(sb_int, copy(ds0.U), copy(ds0.Λ))
        coadjoint_step!(df, CoadjointSplitting(ord), τ_int)
        coadjoint_step!(ds, CoadjointSplitting(ord), τ_int)

        @test eltype(df) === T
        @test eltype(ds) === T
        Wf = wigner_distribution(df, x_eval, v_eval)
        Ws = wigner_distribution(ds, x_eval, v_eval)
        @test eltype(Wf) === T
        @test eltype(Ws) === T
        @test norm(Wf - W0) / norm(W0) > T(0.1)
        @test norm(Wf - Ws) / norm(Ws) <= tol_cross

        inv_f = coadjoint_invariants(df)
        inv_s = coadjoint_invariants(ds)
        @test abs(inv_f.energy_potential - inv_s.energy_potential) /
              inv_s.energy_potential <= tol_cross
        @test abs(inv_f.energy_kinetic - inv_s.energy_kinetic) /
              inv_s.energy_kinetic <= tol_cross
    end
end

@testset "Non-cubic spline degrees (p = 1, 2), $T" for T in (Float64, Float32)
    L = T(4π)
    N = 16
    r = 4
    hbar = coadjoint_hbar(L, T(4.0), r)
    f0 = _modulated_maxwellian(T, L)
    tol_struct = T(512) * eps(T) * sqrt(T(N))
    τ = T(0.12)

    for p in (1, 2)
        sb = CoadjointSplineBasis((zero(T), L), N, p; hbar)
        d0 = CoadjointOrbitDistribution(sb, f0; rmax = r)
        ws = CoadjointWorkspace(d0)
        inv0 = coadjoint_invariants(d0)
        for ord in (2, 4)
            method = CoadjointSplitting(ord)
            d = CoadjointOrbitDistribution(sb, copy(d0.U), copy(d0.Λ))
            for _ in 1:4
                coadjoint_step!(d, method, ws, τ)
            end
            @test eltype(d) === T
            @test norm(d.U - d0.U) > T(1e-3)
            @test _orthonormality_error(d) <= tol_struct
            inv1 = coadjoint_invariants(d)
            @test abs(inv1.mass - inv0.mass) / inv0.mass <= tol_struct
            @test abs(inv1.purity_casimir - inv0.purity_casimir) /
                  inv0.purity_casimir <= tol_struct

            # Exact time-reversibility on non-cubic spline degree
            for _ in 1:4
                coadjoint_step!(d, method, ws, -τ)
            end
            @test norm(d.U - d0.U) / norm(d0.U) <= tol_struct
        end
    end
end

@testset "CoadjointIntegrator and HDF5 run!, $T" for T in (Float64, Float32)
    L = T(4π)
    N = 12
    r = 4
    hbar = coadjoint_hbar(L, T(4.0), r)
    f0 = _modulated_maxwellian(T, L)
    fb = CoadjointFourierBasis((zero(T), L), N; hbar)
    sb = CoadjointSplineBasis((zero(T), L), N, 3; hbar)
    df = CoadjointOrbitDistribution(fb, f0; rmax = r)
    ds = CoadjointOrbitDistribution(sb, f0; rmax = r)
    m2 = CoadjointSplitting(2)
    m4 = CoadjointSplitting(4)

    # Constructor guards
    for bad_dt in (zero(T), -T(0.1), T(NaN), T(Inf))
        @test_throws r"^ArgumentError: CoadjointIntegrator takes a finite and positive step" CoadjointIntegrator(
            df, m2, (zero(T), one(T)), bad_dt)
    end
    for bad_span in ((one(T), zero(T)), (T(NaN), one(T)), (zero(T), T(Inf)))
        @test_throws r"^ArgumentError: CoadjointIntegrator takes a finite span" CoadjointIntegrator(
            df, m2, bad_span, T(0.1))
    end
    @test_throws r"^ArgumentError: CoadjointIntegrator takes a span of fewer than typemax" CoadjointIntegrator(
        df, m2, (0.0, 1.0e20), 1.0)
    if T === Float32
        @test_throws r"^ArgumentError: CoadjointIntegrator takes a span whose times" CoadjointIntegrator(
            df, m2, (16777216.0, 16777218.0), 1.0)
    end
    @test_throws r"^ArgumentError: CoadjointIntegrator: workspace basis kind" CoadjointIntegrator(
        df, m2, CoadjointWorkspace(ds), (zero(T), one(T)), T(0.1))

    mktempdir() do dir
        # Invalid HDF5 time type fails BEFORE opening/creating h5file
        h5_no_create = joinpath(dir, "should_not_exist.h5")
        int_bad_type = CoadjointIntegrator(df, m2, (Int128(0), Int128(2)), Int128(1))
        @test_throws r"^ArgumentError: run! writes the times and the state to HDF5" run!(
            int_bad_type, h5_no_create)
        @test !isfile(h5_no_create)

        # Existing sentinel file is untouched on pre-open error
        sentinel = joinpath(dir, "sentinel.h5")
        write(sentinel, "untouched")
        @test_throws r"^ArgumentError: run! writes the times and the state to HDF5" run!(
            int_bad_type, sentinel)
        @test read(sentinel, String) == "untouched"

        if T === Float32
            h5_underflow = joinpath(dir, "underflow_step.h5")
            int_uf = CoadjointIntegrator(df, m2, (0.0, 0.0), 1.0e-50)
            @test_throws r"^ArgumentError: the step .* is zero or not finite" run!(
                int_uf, h5_underflow)
            @test !isfile(h5_underflow)
        end

        # Non-finite d.U or d.Λ fails before opening h5file
        h5_nan = joinpath(dir, "nan_state_$(T).h5")
        d_nan_u = CoadjointOrbitDistribution(fb, copy(df.U), copy(df.Λ))
        int_nan_u = CoadjointIntegrator(d_nan_u, m2, (zero(T), T(0.2)), T(0.1))
        d_nan_u.U[1, 1] = Complex{T}(T(NaN), zero(T))
        @test_throws r"^ArgumentError: run!: d\.U contains non-finite" run!(int_nan_u, h5_nan)
        @test !isfile(h5_nan)

        d_nan_l = CoadjointOrbitDistribution(fb, copy(df.U), copy(df.Λ))
        int_nan_l = CoadjointIntegrator(d_nan_l, m2, (zero(T), T(0.2)), T(0.1))
        d_nan_l.Λ[1] = T(Inf)
        @test_throws r"^ArgumentError: run!: d\.Λ contains non-finite" run!(int_nan_l, h5_nan)
        @test !isfile(h5_nan)

        # Full round-trip for Fourier (order 2) and Spline (order 4)
        for (tag, d_init, method) in (("fourier", df, m2), ("spline", ds, m4))
            d_run = CoadjointOrbitDistribution(d_init.basis, copy(d_init.U), copy(d_init.Λ))
            d_man = CoadjointOrbitDistribution(d_init.basis, copy(d_init.U), copy(d_init.Λ))
            U0 = copy(d_run.U)
            dt = T(0.1)
            tspan = (zero(T), T(0.3))
            times = tspan[1]:dt:tspan[2]
            nt = length(times)
            h5path = joinpath(dir, "$(tag)_$(T).h5")

            int = CoadjointIntegrator(d_run, method, tspan, dt)
            @test int isa VlasovMethod
            ret = run!(int, h5path)
            @test ret === d_run

            ws_man = CoadjointWorkspace(d_man)
            for _ in 1:(nt - 1)
                coadjoint_step!(d_man, method, ws_man, dt)
            end
            @test d_run.U == d_man.U

            h5open(h5path, "r") do h5
                @test attrs(h5)["status"] == "ok"
                @test attrs(h5)["hbar"] == d_run.basis.hbar
                @test read(h5, "t") == collect(times)
                Λ_read = read(h5, "Lambda")
                @test eltype(Λ_read) === T
                @test size(Λ_read) == (length(d_run.Λ),)
                @test Λ_read == d_run.Λ
                Ur = read(h5, "U_real")
                Ui = read(h5, "U_imag")
                @test eltype(Ur) === T && eltype(Ui) === T
                @test size(Ur) == (N, size(d_run.U, 2), nt)
                @test size(Ui) == (N, size(d_run.U, 2), nt)
                @test complex.(Ur[:, :, 1], Ui[:, :, 1]) == U0
                @test complex.(Ur[:, :, nt], Ui[:, :, nt]) == d_run.U
            end
        end

        # Valid 5-argument CoadjointIntegrator(d, method, workspace, tspan, tstep) round-trip
        for (tag, d_init, method) in (("fourier5", df, m2), ("spline5", ds, m4))
            d_run5 = CoadjointOrbitDistribution(d_init.basis, copy(d_init.U), copy(d_init.Λ))
            d_man5 = CoadjointOrbitDistribution(d_init.basis, copy(d_init.U), copy(d_init.Λ))
            ws_explicit = CoadjointWorkspace(d_run5)
            dt = T(0.1)
            tspan = (zero(T), T(0.2))
            times = tspan[1]:dt:tspan[2]
            nt = length(times)
            h5path5 = joinpath(dir, "$(tag)_$(T).h5")

            int5 = CoadjointIntegrator(d_run5, method, ws_explicit, tspan, dt)
            @test int5.workspace === ws_explicit
            ret5 = run!(int5, h5path5)
            @test ret5 === d_run5

            ws_man5 = CoadjointWorkspace(d_man5)
            for _ in 1:(nt - 1)
                coadjoint_step!(d_man5, method, ws_man5, dt)
            end
            @test d_run5.U == d_man5.U
            h5open(h5path5, "r") do h5
                @test attrs(h5)["status"] == "ok"
                @test attrs(h5)["hbar"] == d_run5.basis.hbar
                @test read(h5, "t") == collect(times)
                @test read(h5, "Lambda") == d_run5.Λ
                @test complex.(read(h5, "U_real")[:, :, nt],
                    read(h5, "U_imag")[:, :, nt]) == d_run5.U
            end
        end

        # Zero-step span (t0 == t1)
        d_zero = CoadjointOrbitDistribution(fb, copy(df.U), copy(df.Λ))
        U0_z = copy(d_zero.U)
        h5_zero = joinpath(dir, "zero_span_$(T).h5")
        run!(CoadjointIntegrator(d_zero, m2, (T(1.0), T(1.0)), T(0.1)), h5_zero)
        @test d_zero.U == U0_z
        h5open(h5_zero, "r") do h5
            @test attrs(h5)["status"] == "ok"
            @test length(read(h5, "t")) == 1
            @test complex.(read(h5, "U_real")[:, :, 1], read(h5, "U_imag")[:, :, 1]) == U0_z
        end

        # Failure status attribute and clean file close on Picard throw
        d_fail = CoadjointOrbitDistribution(sb, copy(ds.U), copy(ds.Λ))
        U0_f = copy(d_fail.U)
        m_fail = CoadjointSplitting(2; tol = zero(T), max_iterations = 1)
        h5_fail = joinpath(dir, "fail_$(T).h5")
        @test_throws r"^coadjoint_step!: spline Picard iteration failed to converge" run!(
            CoadjointIntegrator(d_fail, m_fail, (zero(T), T(0.5)), T(0.25)), h5_fail)
        @test d_fail.U == U0_f
        h5open(h5_fail, "r") do h5
            @test attrs(h5)["status"] == "failed at step 1: ErrorException"
            @test attrs(h5)["hbar"] == d_fail.basis.hbar
            @test complex.(read(h5, "U_real")[:, :, 1], read(h5, "U_imag")[:, :, 1]) == U0_f
        end
    end
end

function _alloc_step(d::D, method::M, ws::W, τ::T) where {D, M, W, T}
    coadjoint_step!(d, method, ws, τ)
    return @allocated coadjoint_step!(d, method, ws, τ)
end

function _alloc_control(a::A) where {A}
    collect(a)
    return @allocated collect(a)
end

@testset "Fourier and spline warm-step allocation, $T" for T in (Float64, Float32)
    # Orbitals localised on two grid points or two B-splines give a nonzero potential, so the
    # kicks run; on the spline basis each Picard iteration refactorises both Padé matrices.
    for basis in (CoadjointFourierBasis((zero(T), one(T)), 16; hbar = T(0.1)),
        CoadjointSplineBasis((zero(T), one(T)), 16, 3; hbar = T(0.1)))
        d = CoadjointOrbitDistribution(basis, Matrix{Complex{T}}(I, 16, 2), T[0.6, 0.4])
        ws = CoadjointWorkspace(d)
        U0 = copy(d.U)
        @test _alloc_control(d.Λ) > 0
        for order in (2, 4)
            @test _alloc_step(d, CoadjointSplitting(order), ws, T(0.01)) == 0
        end
        @test d.U != U0
    end
end

@testset "Fourier order-4 Yoshida composition and workspace reuse, $T" for T in (
    Float64, Float32)
    L = T(4π)
    N = 32
    r = 4
    hbar = coadjoint_hbar(L, T(4.0), r)
    basis = CoadjointFourierBasis((zero(T), L), N; hbar)
    d0 = CoadjointOrbitDistribution(basis, _modulated_maxwellian(T, L); rmax = r)
    τ = T(0.15)
    c = cbrt(T(2))
    w1 = inv(T(2) - c)
    w0 = -c * w1

    # One order-4 step vs three order-2 substeps (each with its own density/potential solves).
    d4 = CoadjointOrbitDistribution(basis, copy(d0.U), copy(d0.Λ))
    d2 = CoadjointOrbitDistribution(basis, copy(d0.U), copy(d0.Λ))
    ws4 = CoadjointWorkspace(d4)
    ws2 = CoadjointWorkspace(d2)
    coadjoint_step!(d4, CoadjointSplitting(4), ws4, τ)
    coadjoint_step!(d2, CoadjointSplitting(2), ws2, w1 * τ)
    coadjoint_step!(d2, CoadjointSplitting(2), ws2, w0 * τ)
    coadjoint_step!(d2, CoadjointSplitting(2), ws2, w1 * τ)
    @test eltype(d4.U) === Complex{T}
    @test d4.U != d0.U
    @test norm(d4.U - d2.U) / norm(d2.U) <= 256 * eps(T)

    # Order-4 time-reversibility: forward τ then backward -τ recovers d0.U to round-off.
    coadjoint_step!(d4, CoadjointSplitting(4), ws4, -τ)
    @test eltype(d4.U) === Complex{T}
    @test norm(d4.U - d0.U) / norm(d0.U) <= 256 * eps(T)

    # 1D spline order-4 composition stays unmerged and agrees with three order-2 substeps.
    bs = CoadjointSplineBasis((zero(T), L), N, 3; hbar)
    ds0 = CoadjointOrbitDistribution(bs, _modulated_maxwellian(T, L); rmax = r)
    ds4 = CoadjointOrbitDistribution(bs, copy(ds0.U), copy(ds0.Λ))
    ds2 = CoadjointOrbitDistribution(bs, copy(ds0.U), copy(ds0.Λ))
    wss4 = CoadjointWorkspace(ds4)
    wss2 = CoadjointWorkspace(ds2)
    coadjoint_step!(ds4, CoadjointSplitting(4), wss4, τ)
    coadjoint_step!(ds2, CoadjointSplitting(2), wss2, w1 * τ)
    coadjoint_step!(ds2, CoadjointSplitting(2), wss2, w0 * τ)
    coadjoint_step!(ds2, CoadjointSplitting(2), wss2, w1 * τ)
    @test eltype(ds4.U) === Complex{T}
    @test ds4.U != ds0.U
    @test ds4.U == ds2.U

    # No cross-call potential carry: two order-4 steps on one workspace with d.U changed
    # between them match a second step on a fresh workspace bitwise.
    for mutate_kind in (:phase, :swap)
        d_reused = CoadjointOrbitDistribution(basis, copy(d0.U), copy(d0.Λ))
        ws_reused = CoadjointWorkspace(d_reused)
        coadjoint_step!(d_reused, CoadjointSplitting(4), ws_reused, τ)
        if mutate_kind === :phase
            d_reused.U[1, :] .*= cis(one(T))
        else
            row1 = copy(d_reused.U[1, :])
            d_reused.U[1, :] .= d_reused.U[N ÷ 2, :]
            d_reused.U[N ÷ 2, :] .= row1
        end
        d_fresh = CoadjointOrbitDistribution(basis, copy(d_reused.U), copy(d_reused.Λ))
        ws_fresh = CoadjointWorkspace(d_fresh)
        coadjoint_step!(d_reused, CoadjointSplitting(4), ws_reused, τ)
        coadjoint_step!(d_fresh, CoadjointSplitting(4), ws_fresh, τ)
        @test eltype(d_reused.U) === Complex{T}
        @test d_reused.U == d_fresh.U
    end

    # Direct check that reuse_potential = true reads workspace.data.ϕ without recomputing it.
    d_a = CoadjointOrbitDistribution(basis, copy(d0.U), copy(d0.Λ))
    d_b = CoadjointOrbitDistribution(basis, copy(d0.U), copy(d0.Λ))
    ws_a = CoadjointWorkspace(d_a)
    ws_b = CoadjointWorkspace(d_b)
    fill!(ws_a.data.ϕ, T(2.5))
    VlasovMethods._strang_substep!(d_a.U, d_a.Λ, basis, ws_a.data, τ, true)
    VlasovMethods._strang_substep!(d_b.U, d_b.Λ, basis, ws_b.data, τ, false)
    @test norm(d_a.U - d_b.U) / norm(d_b.U) > T(1e-2)
end

@testset "Three-argument coadjoint_step! infers state type in 1D, 2D and 3D, $T" for T in (
    Float64, Float32)
    L = T(4π)
    N = 16
    r = 4
    hbar = coadjoint_hbar(L, T(4.0), r)
    f0 = _modulated_maxwellian(T, L)
    τ = T(0.02)

    for basis in (CoadjointFourierBasis((zero(T), L), N; hbar),
        CoadjointSplineBasis((zero(T), L), N, 3; hbar))
        d = CoadjointOrbitDistribution(basis, f0; rmax = r)
        for ord in (2, 4)
            ret = @inferred coadjoint_step!(d, CoadjointSplitting(ord), τ)
            @test ret === d && eltype(ret.U) === Complex{T}
        end
    end

    b2 = CoadjointFourierBasis2D((zero(T), L), (zero(T), T(3π)), 8, 6; hbar = one(T))
    f2(x, y, vx, vy) = (one(T) + T(0.2) * cos(T(2π) * T(x) / L + T(2π) * T(y) / T(3π))) *
                       exp(-T(0.5) * (T(vx)^2 + T(vy)^2)) / (T(2) * T(π))
    d2 = CoadjointOrbitDistribution2D(b2, f2; rmax = r)
    for ord in (2, 4)
        ret = @inferred coadjoint_step!(d2, CoadjointSplitting(ord), τ)
        @test ret === d2 && eltype(ret.U) === Complex{T}
    end

    b3 = CoadjointFourierBasis3D(
        (zero(T), L), (zero(T), T(3π)), (zero(T), T(2.5π)), 6, 4, 4; hbar = one(T))
    f3x(x, vx) = (one(T) + T(0.2) * cos(T(2π) * T(x) / L)) * exp(-T(0.5) * T(vx)^2) /
                 sqrt(T(2π))
    f3y(y, vy) = (one(T) + T(0.15) * sin(T(2π) * T(y) / T(3π))) * exp(-T(0.5) * T(vy)^2) /
                 sqrt(T(2π))
    f3z(z, vz) = (one(T) + T(0.1) * cos(T(2π) * T(z) / T(2.5π))) * exp(-T(0.5) * T(vz)^2) /
                 sqrt(T(2π))
    d3 = CoadjointOrbitDistribution3D(b3, f3x, f3y, f3z; rmax = r)
    for ord in (2, 4)
        ret = @inferred coadjoint_step!(d3, CoadjointSplitting(ord), τ)
        @test ret === d3 && eltype(ret.U) === Complex{T}
    end
end
