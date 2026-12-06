using LinearAlgebra
using SparseArrays
using Test
using VlasovMethods

struct _ZeroBasedMaxwellVector{T} <: AbstractVector{T}
    data::Vector{T}
end
Base.size(v::_ZeroBasedMaxwellVector) = size(v.data)
Base.axes(v::_ZeroBasedMaxwellVector) = (0:(length(v.data) - 1),)
Base.getindex(v::_ZeroBasedMaxwellVector, i::Int) = v.data[i + 1]

struct _ZeroBasedMaxwellMatrix{T} <: AbstractMatrix{T}
    data::Matrix{T}
end
Base.size(m::_ZeroBasedMaxwellMatrix) = size(m.data)
Base.axes(m::_ZeroBasedMaxwellMatrix) = (0:(size(m.data, 1) - 1), 0:(size(m.data, 2) - 1))
Base.getindex(m::_ZeroBasedMaxwellMatrix, i::Int, j::Int) = m.data[i + 1, j + 1]

function _project_maxwell_spline_orbital(sb::CoadjointSplineBasis{T}, ψ) where {T}
    vals = Complex{T}[ψ(x) for x in sb.xq]
    rhs = sb.B0 * (sb.wq .* vals)
    c = Matrix{Complex{T}}(undef, sb.N, 1)
    c[:, 1] .= Matrix(sb.M) \ rhs
    nrm = sqrt(real(dot(view(c, :, 1), sb.M * view(c, :, 1))))
    c ./= nrm
    return c
end

function _project_maxwell_spline_real(sb::CoadjointSplineBasis{T}, g) where {T}
    vals = T[g(x) for x in sb.xq]
    rhs = sb.B0 * (sb.wq .* vals)
    return Vector{T}(Matrix(sb.M) \ rhs)
end

const MAXWELL_COADJOINT_EXPORTS = (
    :CoadjointMaxwellState,
    :coadjoint_maxwell_fields,
    :coadjoint_maxwell_invariants
)

@testset "Exports and docstrings" begin
    exported = names(VlasovMethods)
    for sym in MAXWELL_COADJOINT_EXPORTS
        @test sym in exported
        @test Base.Docs.hasdoc(VlasovMethods, sym)
    end
end

@testset "CoadjointMaxwellState direct constructor, copying, and validation, $T" for T in (
    Float64, Float32)
    N = 16
    L = T(4π)
    hbar = T(0.37)
    bases = (
        CoadjointFourierBasis((zero(T), L), N; hbar),
        CoadjointSplineBasis((zero(T), L), N, 3; hbar)
    )

    for b in bases
        R_tot = 4
        U_ok = zeros(Complex{T}, N, R_tot)
        for c in 1:R_tot
            U_ok[c, c] = one(Complex{T})
        end
        Λ_ok = T[1.7, 0.5, 0.9, 0.3]
        p2_nodes_ok = T[-1.4, 0.25, 1.8]
        p2_weights_ok = T[0.6, 1.1, 0.8]
        sr_ok = UnitRange{Int}[1:2, 3:3, 4:4]
        A2_ok = T[T(0.2) * sin(T(2π) * T(j - 1) / T(N)) for j in 1:N]
        E2_ok = T[T(0.3) * cos(T(2π) * T(j - 1) / T(N)) for j in 1:N]

        st_def = CoadjointMaxwellState(
            b, U_ok, Λ_ok, p2_nodes_ok, p2_weights_ok, sr_ok, A2_ok, E2_ok)
        @test eltype(st_def) === T
        @test size(st_def) == (N, R_tot)
        @test size(st_def, 1) == N
        @test size(st_def, 2) == R_tot
        @test size(st_def, 3) == 1
        @test st_def.basis === b
        @test st_def.q === -one(T)
        @test st_def.A1_bar === zero(T)
        @test st_def.E1_bar === zero(T)
        @test st_def.U isa Matrix{Complex{T}}
        @test st_def.Λ isa Vector{T}
        @test st_def.p2_nodes isa Vector{T}
        @test st_def.p2_weights isa Vector{T}
        @test st_def.p2_col isa Vector{T}
        @test st_def.slice_ranges isa Vector{UnitRange{Int}}
        @test st_def.A2 isa Vector{T}
        @test st_def.E2 isa Vector{T}
        @test st_def.p2_col == T[-1.4, -1.4, 0.25, 1.8]
        @test all(f -> isconcretetype(fieldtype(typeof(st_def), f)), fieldnames(typeof(st_def)))

        # Non-default scalar kwargs
        st_kw = CoadjointMaxwellState(
            b, U_ok, Λ_ok, p2_nodes_ok, p2_weights_ok, sr_ok, A2_ok, E2_ok;
            q = T(1.3), A1_bar = T(-0.45), E1_bar = T(0.27))
        @test st_kw.q === T(1.3)
        @test st_kw.A1_bar === T(-0.45)
        @test st_kw.E1_bar === T(0.27)

        # Mutation isolation: direct constructor copies mutable input arrays
        U_snap = copy(U_ok)
        Λ_snap = copy(Λ_ok)
        p2n_snap = copy(p2_nodes_ok)
        p2w_snap = copy(p2_weights_ok)
        sr_snap = copy(sr_ok)
        A2_snap = copy(A2_ok)
        E2_snap = copy(E2_ok)

        U_ok[1, 1] = Complex{T}(99, -3)
        Λ_ok[1] = T(99)
        p2_nodes_ok[1] = T(99)
        p2_weights_ok[1] = T(99)
        sr_ok[1] = 1:1
        A2_ok[1] = T(99)
        E2_ok[1] = T(99)

        @test st_def.U == U_snap
        @test st_def.Λ == Λ_snap
        @test st_def.p2_nodes == p2n_snap
        @test st_def.p2_weights == p2w_snap
        @test st_def.slice_ranges == sr_snap
        @test st_def.A2 == A2_snap
        @test st_def.E2 == E2_snap

        # Views, real matrices, mixed float/integer inputs convert cleanly
        U_real = zeros(Float64, N, 2)
        U_real[1, 1] = 1.0
        U_real[2, 2] = 1.0
        st_view = CoadjointMaxwellState(
            b, view(U_real, :, :), view(Float64[1.0, 0.0], :),
            Float64[-0.5, 0.5], Float64[1.0, 1.0],
            UnitRange{Int32}[Int32(1):Int32(1), Int32(2):Int32(2)],
            view(zeros(Float64, N), :), view(zeros(Float64, N), :);
            q = -1, A1_bar = 0, E1_bar = 0)
        @test eltype(st_view) === T
        @test st_view.Λ == T[one(T), zero(T)]

        # Restore snapshots for validation tests
        U_ok = U_snap
        Λ_ok = Λ_snap
        p2_nodes_ok = p2n_snap
        p2_weights_ok = p2w_snap
        sr_ok = sr_snap
        A2_ok = A2_snap
        E2_ok = E2_snap

        # Shape mismatches throw DimensionMismatch
        @test_throws r"^DimensionMismatch: CoadjointMaxwellState: U has " CoadjointMaxwellState(
            b, zeros(Complex{T}, N - 1, R_tot), Λ_ok, p2_nodes_ok, p2_weights_ok, sr_ok,
            A2_ok, E2_ok)
        @test_throws r"^DimensionMismatch: CoadjointMaxwellState: U has " CoadjointMaxwellState(
            b, zeros(Complex{T}, N + 1, R_tot), Λ_ok, p2_nodes_ok, p2_weights_ok, sr_ok,
            A2_ok, E2_ok)
        @test_throws r"^DimensionMismatch: CoadjointMaxwellState: Λ has length " CoadjointMaxwellState(
            b, U_ok, Λ_ok[1:(end - 1)], p2_nodes_ok, p2_weights_ok, sr_ok, A2_ok, E2_ok)
        @test_throws r"^DimensionMismatch: CoadjointMaxwellState: p2_weights has length " CoadjointMaxwellState(
            b, U_ok, Λ_ok, p2_nodes_ok, p2_weights_ok[1:(end - 1)], sr_ok, A2_ok, E2_ok)
        @test_throws r"^DimensionMismatch: CoadjointMaxwellState: slice_ranges has length " CoadjointMaxwellState(
            b, U_ok, Λ_ok, p2_nodes_ok, p2_weights_ok, sr_ok[1:(end - 1)], A2_ok, E2_ok)
        @test_throws r"^DimensionMismatch: CoadjointMaxwellState: A2 has length " CoadjointMaxwellState(
            b, U_ok, Λ_ok, p2_nodes_ok, p2_weights_ok, sr_ok, A2_ok[1:(end - 1)], E2_ok)
        @test_throws r"^DimensionMismatch: CoadjointMaxwellState: E2 has length " CoadjointMaxwellState(
            b, U_ok, Λ_ok, p2_nodes_ok, p2_weights_ok, sr_ok, A2_ok, E2_ok[1:(end - 1)])

        # q, A1_bar, E1_bar validation (rejects q == 0 and non-finite scalars)
        for bad_q in (zero(T), -zero(T), T(NaN), T(Inf), -T(Inf))
            @test_throws r"^ArgumentError: CoadjointMaxwellState: q must be finite and nonzero" CoadjointMaxwellState(
                b, U_ok, Λ_ok, p2_nodes_ok, p2_weights_ok, sr_ok, A2_ok, E2_ok; q = bad_q)
        end
        for bad_s in (T(NaN), T(Inf), -T(Inf))
            @test_throws r"^ArgumentError: CoadjointMaxwellState: A1_bar must be finite" CoadjointMaxwellState(
                b, U_ok, Λ_ok, p2_nodes_ok, p2_weights_ok, sr_ok, A2_ok, E2_ok;
                A1_bar = bad_s)
            @test_throws r"^ArgumentError: CoadjointMaxwellState: E1_bar must be finite" CoadjointMaxwellState(
                b, U_ok, Λ_ok, p2_nodes_ok, p2_weights_ok, sr_ok, A2_ok, E2_ok;
                E1_bar = bad_s)
        end

        # Empty Np2 / R_tot and invalid slice_ranges
        @test_throws r"^ArgumentError: CoadjointMaxwellState: requires Np2 ≥ 1" CoadjointMaxwellState(
            b, zeros(Complex{T}, N, 0), T[], T[], T[], UnitRange{Int}[], A2_ok, E2_ok)
        @test_throws r"^ArgumentError: CoadjointMaxwellState: total rank R_tot" CoadjointMaxwellState(
            b, zeros(Complex{T}, N, 0), T[], T[zero(T)], T[one(T)], UnitRange{Int}[1:0],
            A2_ok, E2_ok)
        @test_throws r"^ArgumentError: CoadjointMaxwellState: slice_ranges\[2\]" CoadjointMaxwellState(
            b, U_ok, Λ_ok, p2_nodes_ok, p2_weights_ok, UnitRange{Int}[1:2, 3:2, 3:4],
            A2_ok, E2_ok)
        @test_throws r"^ArgumentError: CoadjointMaxwellState: slice_ranges\[1\]" CoadjointMaxwellState(
            b, zeros(Complex{T}, N, N + 1), ones(T, N + 1), T[zero(T)], T[one(T)],
            UnitRange{Int}[1:(N + 1)], A2_ok, E2_ok)
        @test_throws r"^ArgumentError: CoadjointMaxwellState: slice_ranges must be contiguous" CoadjointMaxwellState(
            b, U_ok, Λ_ok, p2_nodes_ok, p2_weights_ok, UnitRange{Int}[2:2, 3:3, 4:4],
            A2_ok, E2_ok)
        @test_throws r"^ArgumentError: CoadjointMaxwellState: slice_ranges must be contiguous" CoadjointMaxwellState(
            b, U_ok, Λ_ok, p2_nodes_ok, p2_weights_ok, UnitRange{Int}[1:1, 3:3, 4:4],
            A2_ok, E2_ok)
        @test_throws r"^ArgumentError: CoadjointMaxwellState: slice_ranges must be contiguous" CoadjointMaxwellState(
            b, U_ok, Λ_ok, p2_nodes_ok, p2_weights_ok, UnitRange{Int}[1:2, 2:3, 4:4],
            A2_ok, E2_ok)
        @test_throws r"^ArgumentError: CoadjointMaxwellState: slice_ranges cover " CoadjointMaxwellState(
            b, U_ok, Λ_ok, p2_nodes_ok, p2_weights_ok, UnitRange{Int}[1:1, 2:2, 3:3],
            A2_ok, E2_ok)

        # Negative / non-finite Λ, U, p2_nodes, p2_weights, A2, E2 (rejects p2_weights <= 0)
        @test_throws r"^ArgumentError: CoadjointMaxwellState: Λ entries must be non-negative" CoadjointMaxwellState(
            b, U_ok, T[1.0, -T(1e-5), 0.5, 0.2], p2_nodes_ok, p2_weights_ok, sr_ok,
            A2_ok, E2_ok)
        for bad_val in (T(NaN), T(Inf), -T(Inf))
            @test_throws r"^ArgumentError: CoadjointMaxwellState: Λ contains non-finite" CoadjointMaxwellState(
                b, U_ok, T[bad_val, 0.5, 0.9, 0.3], p2_nodes_ok, p2_weights_ok, sr_ok,
                A2_ok, E2_ok)
            U_bad = copy(U_ok)
            U_bad[2, 1] = Complex{T}(bad_val, zero(T))
            @test_throws r"^ArgumentError: CoadjointMaxwellState: U contains non-finite" CoadjointMaxwellState(
                b, U_bad, Λ_ok, p2_nodes_ok, p2_weights_ok, sr_ok, A2_ok, E2_ok)
            @test_throws r"^ArgumentError: CoadjointMaxwellState: p2_nodes contains non-finite" CoadjointMaxwellState(
                b, U_ok, Λ_ok, T[bad_val, 0.25, 1.8], p2_weights_ok, sr_ok, A2_ok, E2_ok)
            @test_throws r"^ArgumentError: CoadjointMaxwellState: p2_weights entries must be finite and positive" CoadjointMaxwellState(
                b, U_ok, Λ_ok, p2_nodes_ok, T[bad_val, 1.1, 0.8], sr_ok, A2_ok, E2_ok)
            A2_bad = copy(A2_ok)
            A2_bad[3] = bad_val
            @test_throws r"^ArgumentError: CoadjointMaxwellState: A2 contains non-finite" CoadjointMaxwellState(
                b, U_ok, Λ_ok, p2_nodes_ok, p2_weights_ok, sr_ok, A2_bad, E2_ok)
            E2_bad = copy(E2_ok)
            E2_bad[3] = bad_val
            @test_throws r"^ArgumentError: CoadjointMaxwellState: E2 contains non-finite" CoadjointMaxwellState(
                b, U_ok, Λ_ok, p2_nodes_ok, p2_weights_ok, sr_ok, A2_ok, E2_bad)
        end
        for bad_w in (zero(T), -zero(T), -T(0.1))
            @test_throws r"^ArgumentError: CoadjointMaxwellState: p2_weights entries must be finite and positive" CoadjointMaxwellState(
                b, U_ok, Λ_ok, p2_nodes_ok, T[0.6, bad_w, 0.8], sr_ok, A2_ok, E2_ok)
        end

        if T === Float32
            @test_throws r"^ArgumentError: CoadjointMaxwellState: q must be finite and nonzero" CoadjointMaxwellState(
                b, U_ok, Λ_ok, p2_nodes_ok, p2_weights_ok, sr_ok, A2_ok, E2_ok; q = 1.0e300)
            @test_throws r"^ArgumentError: CoadjointMaxwellState: q must be finite and nonzero" CoadjointMaxwellState(
                b, U_ok, Λ_ok, p2_nodes_ok, p2_weights_ok, sr_ok, A2_ok, E2_ok; q = 1.0e-50)
            @test_throws r"^ArgumentError: CoadjointMaxwellState: A1_bar must be finite" CoadjointMaxwellState(
                b, U_ok, Λ_ok, p2_nodes_ok, p2_weights_ok, sr_ok, A2_ok, E2_ok;
                A1_bar = 1.0e300)
            @test_throws r"^ArgumentError: CoadjointMaxwellState: E1_bar must be finite" CoadjointMaxwellState(
                b, U_ok, Λ_ok, p2_nodes_ok, p2_weights_ok, sr_ok, A2_ok, E2_ok;
                E1_bar = 1.0e300)
            @test_throws r"^ArgumentError: CoadjointMaxwellState: p2_weights entries must be finite and positive" CoadjointMaxwellState(
                b, U_ok, Λ_ok, p2_nodes_ok, Float64[0.6, 1.0e-50, 0.8], sr_ok, A2_ok, E2_ok)
            @test_throws r"^ArgumentError: CoadjointMaxwellState: A2 contains non-finite" CoadjointMaxwellState(
                b, U_ok, Λ_ok, p2_nodes_ok, p2_weights_ok, sr_ok,
                fill(1.0e300, N), E2_ok)
        end

        # Offset / non-1-based arrays rejected
        @test_throws r"^ArgumentError: offset arrays are not supported" CoadjointMaxwellState(
            b, _ZeroBasedMaxwellMatrix(U_ok), Λ_ok, p2_nodes_ok, p2_weights_ok, sr_ok,
            A2_ok, E2_ok)
        @test_throws r"^ArgumentError: offset arrays are not supported" CoadjointMaxwellState(
            b, U_ok, _ZeroBasedMaxwellVector(Λ_ok), p2_nodes_ok, p2_weights_ok, sr_ok,
            A2_ok, E2_ok)
        @test_throws r"^ArgumentError: offset arrays are not supported" CoadjointMaxwellState(
            b, U_ok, Λ_ok, _ZeroBasedMaxwellVector(p2_nodes_ok), p2_weights_ok, sr_ok,
            A2_ok, E2_ok)
        @test_throws r"^ArgumentError: offset arrays are not supported" CoadjointMaxwellState(
            b, U_ok, Λ_ok, p2_nodes_ok, _ZeroBasedMaxwellVector(p2_weights_ok), sr_ok,
            A2_ok, E2_ok)
        @test_throws r"^ArgumentError: offset arrays are not supported" CoadjointMaxwellState(
            b, U_ok, Λ_ok, p2_nodes_ok, p2_weights_ok, _ZeroBasedMaxwellVector(sr_ok),
            A2_ok, E2_ok)
        @test_throws r"^ArgumentError: offset arrays are not supported" CoadjointMaxwellState(
            b, U_ok, Λ_ok, p2_nodes_ok, p2_weights_ok, sr_ok,
            _ZeroBasedMaxwellVector(A2_ok), E2_ok)
        @test_throws r"^ArgumentError: offset arrays are not supported" CoadjointMaxwellState(
            b, U_ok, Λ_ok, p2_nodes_ok, p2_weights_ok, sr_ok, A2_ok,
            _ZeroBasedMaxwellVector(E2_ok))

        # Rebinding a mutable field: the same shape is accepted, any other shape throws
        rebuild() = CoadjointMaxwellState(b, st_def.U, st_def.Λ, st_def.p2_nodes,
            st_def.p2_weights, st_def.slice_ranges, st_def.A2, st_def.E2)
        inv_ref = coadjoint_maxwell_invariants(st_def)
        st_same = rebuild()
        st_same.U = copy(st_def.U)
        st_same.Λ = copy(st_def.Λ)
        st_same.A2 = copy(st_def.A2)
        st_same.E2 = copy(st_def.E2)
        @test coadjoint_maxwell_invariants(st_same) == inv_ref
        @test coadjoint_maxwell_fields(st_same) == coadjoint_maxwell_fields(st_def)
        bad_rebinds = (
            (st -> (st.U = zeros(Complex{T}, N, R_tot + 1)), "st\\.U has size"),
            (st -> (st.U = zeros(Complex{T}, N + 1, R_tot)), "st\\.U has size"),
            (st -> (st.Λ = ones(T, R_tot - 1)), "st\\.Λ has length"),
            (st -> (st.A2 = zeros(T, N - 1)), "st\\.A2 has length"),
            (st -> (st.E2 = zeros(T, N + 1)), "st\\.E2 has length"))
        for (rebind!, phrase) in bad_rebinds
            st_bad = rebuild()
            rebind!(st_bad)
            @test_throws Regex("^DimensionMismatch: coadjoint_maxwell_fields: $phrase") coadjoint_maxwell_fields(st_bad)
            @test_throws Regex("^DimensionMismatch: coadjoint_maxwell_invariants: $phrase") coadjoint_maxwell_invariants(st_bad)
        end
    end
end

@testset "Canonical-p2 Weibel initialisation and kinetic constructor edge cases, $T" for T in (
    Float64, Float32)
    e = eps(T)
    N = 32
    L = T(4π)
    k0 = T(2π) / L
    V_eff = T(5.0)
    hbar = coadjoint_hbar(L, V_eff, 20)
    Np2 = 40
    P2 = T(9.0)

    for dom in ((zero(T), L), (-L / T(2), L / T(2)))
        a = dom[1]
        fb = CoadjointFourierBasis(dom, N; hbar)
        sb = CoadjointSplineBasis(dom, N, 3; hbar)

        # Symmetric Weibel Maxwellian with non-unit thermal speeds and nonzero A2(x)
        vth1 = T(0.7)
        vth2 = T(1.2)
        α = T(0.15)
        β = T(1e-3)
        f0(x, v1, v2) = (one(T) + α * cos(k0 * (x - a))) *
                        exp(-v1^2 / (T(2) * vth1^2) - v2^2 / (T(2) * vth2^2)) /
                        (T(2π) * vth1 * vth2)
        A2_fn(x) = (β / k0) * sin(k0 * (x - a))
        E2_fn(x) = zero(T)

        for (kind, b) in ((:fourier, fb), (:spline, sb))
            for q_val in (-one(T), T(1.4))
                st = CoadjointMaxwellState(
                    b, f0, (-P2, P2), Np2, A2_fn, E2_fn;
                    q = q_val, rmax = 24, rtol = T(1e-12))
                @test eltype(st) === T
                @test size(st, 1) == N
                @test size(st) == (N, length(st.Λ))
                @test length(st.p2_nodes) == Np2
                @test length(st.p2_weights) == Np2
                @test length(st.slice_ranges) == Np2
                @test st.q === q_val

                invs = coadjoint_maxwell_invariants(st)
                fields = coadjoint_maxwell_fields(st)

                ortho_tol = T === Float64 ? 1.0e-12 : 1.0f-5
                @test invs.max_orthonormality_error < ortho_tol

                # Canonical shift v2 = p2 - q * A2(x) cancels the diamagnetic current so J2 ≈ 0
                j2_tol = T === Float64 ? 1.0e-10 : 1.0f-4
                @test maximum(abs, fields.J2) < j2_tol

                # Density reproduces n(x) = 1 + α cos(k0 (x - a))
                if kind === :fourier
                    n_exact = T[one(T) + α * cos(k0 * (xj - a)) for xj in b.x]
                    @test norm(fields.n - n_exact, Inf) < (T === Float64 ? 1.0e-6 : 1.0f-4)
                else
                    n_exact = _project_maxwell_spline_real(
                        b, x -> one(T) + α * cos(k0 * (x - a)))
                    @test norm(fields.n - n_exact, Inf) < (T === Float64 ? 1.0e-3 : 1.0f-3)
                end
                @test isapprox(invs.mass, L; rtol = T === Float64 ? 1.0e-6 : 1.0f-4)
            end

            # Non-default A1_bar / E1_bar forwarded by kinetic constructor
            A1_kw = T(-0.37)
            E1_kw = T(0.29)
            st_base_kw = CoadjointMaxwellState(
                b, f0, (-P2, P2), 8, A2_fn, E2_fn; q = T(1.4), rmax = 4)
            st_shift_kw = CoadjointMaxwellState(
                b, f0, (-P2, P2), 8, A2_fn, E2_fn;
                q = T(1.4), A1_bar = A1_kw, E1_bar = E1_kw, rmax = 4)
            @test st_shift_kw.A1_bar === A1_kw
            @test st_shift_kw.E1_bar === E1_kw
            f_base_kw = coadjoint_maxwell_fields(st_base_kw)
            f_shift_kw = coadjoint_maxwell_fields(st_shift_kw)
            @test norm((f_shift_kw.E1 .- f_base_kw.E1) .- E1_kw, Inf) ≤
                  128 * e * max(one(T), abs(E1_kw))
            inv_base_kw = coadjoint_maxwell_invariants(st_base_kw)
            inv_shift_kw = coadjoint_maxwell_invariants(st_shift_kw)
            @test isapprox(
                inv_shift_kw.energy_E1 - inv_base_kw.energy_E1,
                T(0.5) * L * E1_kw^2; rtol = 256 * e)
            # With E2 == 0, inv_base_kw.momentum_x == P_kin_x(A1_bar = 0), so:
            # ΔE_kin_x = -(q * A1_bar) * P_kin_x(0) + 0.5 * mass * (q * A1_bar)^2
            @test isapprox(
                inv_shift_kw.energy_kinetic_x - inv_base_kw.energy_kinetic_x,
                -(T(1.4) * A1_kw) * inv_base_kw.momentum_x +
                T(0.5) * inv_base_kw.mass * (T(1.4) * A1_kw)^2;
                rtol = 256 * e)

            # Vector A2_init / E2_init matches callable initialiser and does not alias
            E2_nonzero_fn(x) = T(0.25) * cos(k0 * (x - a))
            st_fn = CoadjointMaxwellState(
                b, f0, (-P2, P2), 8, A2_fn, E2_nonzero_fn; q = -one(T), rmax = 4)
            A2_vec = copy(st_fn.A2)
            E2_vec = copy(st_fn.E2)
            st_vec = CoadjointMaxwellState(
                b, f0, (-P2, P2), 8, A2_vec, E2_vec; q = -one(T), rmax = 4)
            @test norm(st_vec.A2 - st_fn.A2, Inf) ≤ 16 * e
            @test norm(st_vec.E2 - st_fn.E2, Inf) ≤ 16 * e
            @test norm(st_vec.Λ - st_fn.Λ, Inf) ≤ 64 * e * norm(st_fn.Λ, Inf)
            f_fn = coadjoint_maxwell_fields(st_fn)
            f_vec = coadjoint_maxwell_fields(st_vec)
            @test norm(f_vec.n - f_fn.n, Inf) ≤ 128 * e * norm(f_fn.n, Inf)
            @test norm(f_vec.J2 - f_fn.J2, Inf) ≤ 128 * e * max(one(T), norm(f_fn.n, Inf))
            A2_vec[1] = T(77)
            E2_vec[1] = T(77)
            @test st_vec.A2[1] != T(77)
            @test st_vec.E2[1] != T(77)

            # Truncation kwargs (rmax, rtol, rescale_mass) have observable effect
            st_full = CoadjointMaxwellState(
                b, f0, (-P2, P2), 4, A2_fn, E2_fn;
                rmax = N, rtol = zero(T), rescale_mass = false)
            @test size(st_full, 2) == 4 * N
            st_r2_res = CoadjointMaxwellState(
                b, f0, (-P2, P2), 4, A2_fn, E2_fn;
                rmax = 2, rtol = zero(T), rescale_mass = true)
            st_r2_raw = CoadjointMaxwellState(
                b, f0, (-P2, P2), 4, A2_fn, E2_fn;
                rmax = 2, rtol = zero(T), rescale_mass = false)
            @test size(st_r2_res, 2) == 8 && size(st_r2_raw, 2) == 8
            @test isapprox(sum(st_r2_res.Λ), sum(st_full.Λ); rtol = 64 * e)
            @test sum(st_r2_raw.Λ) < sum(st_full.Λ)

            st_rtol = CoadjointMaxwellState(
                b, f0, (-P2, P2), 4, A2_fn, E2_fn;
                rmax = N, rtol = T(1e-2), rescale_mass = false)
            @test size(st_rtol, 2) < size(st_full, 2)

            # Partially negative f0 clipped to 0
            f_part(x, v1, v2) = cos(k0 * (x - a)) * exp(-v1^2 / T(2) - v2^2 / T(2))
            st_part = CoadjointMaxwellState(b, f_part, (-P2, P2), 6, A2_fn, E2_fn; rmax = 4)
            @test all(>=(zero(T)), st_part.Λ)
            @test sum(st_part.Λ) > zero(T)

            # Identically zero and everywhere negative f0 return rank 1 per slice with canonical orbitals
            for f_zero in ((x, v1, v2) -> zero(T), (x, v1, v2) -> -one(T))
                st_z = CoadjointMaxwellState(b, f_zero, (-P2, P2), 5, A2_fn, E2_fn)
                @test size(st_z) == (N, 5)
                @test st_z.Λ == zeros(T, 5)
                @test st_z.slice_ranges == [l:l for l in 1:5]
                inv_z = coadjoint_maxwell_invariants(st_z)
                @test inv_z.mass == zero(T)
                @test inv_z.max_orthonormality_error < (T === Float64 ? 1.0e-12 : 1.0f-5)
            end
        end
    end

    # Kinetic constructor validation
    fb = CoadjointFourierBasis((zero(T), L), 16; hbar)
    sb = CoadjointSplineBasis((zero(T), L), 16, 3; hbar)
    f_ok(x, v1, v2) = exp(-v1^2 - v2^2)
    g_zero(x) = zero(T)
    for b in (fb, sb)
        @test_throws r"^ArgumentError: CoadjointMaxwellState: q must be finite and nonzero" CoadjointMaxwellState(
            b, f_ok, (-P2, P2), 4, g_zero, g_zero; q = zero(T))
        @test_throws r"^ArgumentError: CoadjointMaxwellState: q must be finite and nonzero" CoadjointMaxwellState(
            b, f_ok, (-P2, P2), 4, g_zero, g_zero; q = T(NaN))
        @test_throws r"^ArgumentError: CoadjointMaxwellState: A1_bar must be finite" CoadjointMaxwellState(
            b, f_ok, (-P2, P2), 4, g_zero, g_zero; A1_bar = T(Inf))
        @test_throws r"^ArgumentError: CoadjointMaxwellState: E1_bar must be finite" CoadjointMaxwellState(
            b, f_ok, (-P2, P2), 4, g_zero, g_zero; E1_bar = T(NaN))

        @test_throws r"^ArgumentError: CoadjointMaxwellState: requires Np2 ≥ 1" CoadjointMaxwellState(
            b, f_ok, (-P2, P2), 0, g_zero, g_zero)
        @test_throws r"^ArgumentError: CoadjointMaxwellState: requires Np2 ≥ 1" CoadjointMaxwellState(
            b, f_ok, (-P2, P2), -3, g_zero, g_zero)

        for bad_dom in (
            (T(2), T(1)), (T(1), T(1)), (-T(Inf), one(T)), (zero(T), T(Inf)),
            (T(NaN), one(T)), (-floatmax(T), floatmax(T)))
            @test_throws r"^ArgumentError: CoadjointMaxwellState: p2_domain must be finite with p2_hi > p2_lo" CoadjointMaxwellState(
                b, f_ok, bad_dom, 4, g_zero, g_zero)
        end
        # p2_nodes grid collapse in T
        @test_throws r"^ArgumentError: CoadjointMaxwellState: p2_nodes collapse" CoadjointMaxwellState(
            b, f_ok, (T(2) / eps(T), T(2) / eps(T) + T(2)), 4, g_zero, g_zero)

        @test_throws r"^ArgumentError: CoadjointMaxwellState: rmax = 0 must lie in" CoadjointMaxwellState(
            b, f_ok, (-P2, P2), 4, g_zero, g_zero; rmax = 0)
        @test_throws r"^ArgumentError: CoadjointMaxwellState: rmax = .* must lie in" CoadjointMaxwellState(
            b, f_ok, (-P2, P2), 4, g_zero, g_zero; rmax = 17)
        @test_throws r"^ArgumentError: CoadjointMaxwellState: rtol must be finite and ≥ 0" CoadjointMaxwellState(
            b, f_ok, (-P2, P2), 4, g_zero, g_zero; rtol = -T(1e-3))
        @test_throws r"^ArgumentError: CoadjointMaxwellState: rtol must be finite and ≥ 0" CoadjointMaxwellState(
            b, f_ok, (-P2, P2), 4, g_zero, g_zero; rtol = T(NaN))
        @test_throws r"^ArgumentError: CoadjointMaxwellState: rtol must be finite and ≥ 0" CoadjointMaxwellState(
            b, f_ok, (-P2, P2), 4, g_zero, g_zero; rtol = T(Inf))

        # Invalid A2_init / E2_init (vector & callable) and f0
        @test_throws r"^DimensionMismatch: CoadjointMaxwellState: A2_init has length " CoadjointMaxwellState(
            b, f_ok, (-P2, P2), 4, zeros(T, 15), zeros(T, 16))
        @test_throws r"^DimensionMismatch: CoadjointMaxwellState: E2_init has length " CoadjointMaxwellState(
            b, f_ok, (-P2, P2), 4, zeros(T, 16), zeros(T, 15))
        @test_throws r"^ArgumentError: offset arrays are not supported" CoadjointMaxwellState(
            b, f_ok, (-P2, P2), 4, _ZeroBasedMaxwellVector(zeros(T, 16)), zeros(T, 16))
        @test_throws r"^ArgumentError: offset arrays are not supported" CoadjointMaxwellState(
            b, f_ok, (-P2, P2), 4, zeros(T, 16), _ZeroBasedMaxwellVector(zeros(T, 16)))
        @test_throws r"^ArgumentError: CoadjointMaxwellState: A2_init contains non-finite" CoadjointMaxwellState(
            b, f_ok, (-P2, P2), 4, fill(T(NaN), 16), zeros(T, 16))
        @test_throws r"^ArgumentError: CoadjointMaxwellState: E2_init contains non-finite" CoadjointMaxwellState(
            b, f_ok, (-P2, P2), 4, zeros(T, 16), fill(T(Inf), 16))
        @test_throws r"^ArgumentError: CoadjointMaxwellState: A2_init returned non-finite" CoadjointMaxwellState(
            b, f_ok, (-P2, P2), 4, x -> T(NaN), g_zero)
        @test_throws r"^ArgumentError: CoadjointMaxwellState: E2_init returned non-finite" CoadjointMaxwellState(
            b, f_ok, (-P2, P2), 4, g_zero, x -> T(Inf))
        @test_throws r"^ArgumentError: CoadjointMaxwellState: f0 returned non-finite" CoadjointMaxwellState(
            b, (x, v1, v2) -> T(NaN), (-P2, P2), 4, g_zero, g_zero)
        @test_throws r"^ArgumentError: CoadjointMaxwellState: f0 returned non-finite" CoadjointMaxwellState(
            b, (x, v1, v2) -> T(Inf), (-P2, P2), 4, g_zero, g_zero)
        @test_throws r"^ArgumentError: CoadjointMaxwellState: f0 returned non-finite" CoadjointMaxwellState(
            b, (x, v1, v2) -> -T(Inf), (-P2, P2), 4, g_zero, g_zero)
        # Non-vector arrays and non-callable A2_init / E2_init rejected cleanly at entry
        @test_throws r"^DimensionMismatch: CoadjointMaxwellState: A2_init must be a 1D vector" CoadjointMaxwellState(
            b, f_ok, (-P2, P2), 4, zeros(T, 4, 4), g_zero)
        @test_throws r"^DimensionMismatch: CoadjointMaxwellState: E2_init must be a 1D vector" CoadjointMaxwellState(
            b, f_ok, (-P2, P2), 4, g_zero, zeros(T, 4, 4))
        @test_throws r"^ArgumentError: CoadjointMaxwellState: A2_init must have real entries" CoadjointMaxwellState(
            b, f_ok, (-P2, P2), 4, zeros(Complex{T}, 16), g_zero)
        @test_throws r"^ArgumentError: CoadjointMaxwellState: E2_init must have real entries" CoadjointMaxwellState(
            b, f_ok, (-P2, P2), 4, g_zero, Any[zero(T) for _ in 1:16])
        for bad_init in (one(T), "bad", nothing)
            @test_throws r"^ArgumentError: CoadjointMaxwellState: A2_init must be an AbstractVector\{<:Real\} or callable" CoadjointMaxwellState(
                b, f_ok, (-P2, P2), 4, bad_init, g_zero)
            @test_throws r"^ArgumentError: CoadjointMaxwellState: E2_init must be an AbstractVector\{<:Real\} or callable" CoadjointMaxwellState(
                b, f_ok, (-P2, P2), 4, g_zero, bad_init)
        end
        if T === Float32
            @test_throws r"^ArgumentError: CoadjointMaxwellState: A2_init returned non-finite" CoadjointMaxwellState(
                b, f_ok, (-P2, P2), 4, x -> 1.0e300, g_zero)
            @test_throws r"^ArgumentError: CoadjointMaxwellState: f0 returned non-finite" CoadjointMaxwellState(
                b, (x, v1, v2) -> 1.0e300, (-P2, P2), 4, g_zero, g_zero)
        end
    end
end

@testset "Exact analytical fields, energies, momenta, and Poisson Gauss's law, $T" for T in (
    Float64, Float32)
    e = eps(T)
    N = 32
    L = T(4π)
    hbar = T(0.37)

    for dom in ((zero(T), L), (-L / T(2), L / T(2)))
        a = dom[1]
        fb = CoadjointFourierBasis(dom, N; hbar)
        sb = CoadjointSplineBasis(dom, N, 3; hbar)
        k1 = fb.k[2]  # 2π / L

        # Two-mode orbital superposition with density modulation n(x) = n̄ (1 + α cos(k1(x - a)))
        γ = T(0.4)
        α = (T(2) * γ) / (one(T) + γ^2)
        ψ_mod(x) = (one(T) + γ * cis(k1 * (x - a))) / sqrt(L * (one(T) + γ^2))

        Uf_col = Complex{T}[(one(T) + γ * cis(k1 * (xj - a))) /
                            sqrt(T(N) * (one(T) + γ^2)) for xj in fb.x]
        Cs_col = _project_maxwell_spline_orbital(sb, ψ_mod)[:, 1]

        # Three p2 slices with distinct nodes, weights, and orbital weights
        p2_nodes = T[-1.3, 0.4, 2.1]
        p2_weights = T[0.7, 1.2, 0.9]
        Λ_slices = T[1.4, 0.9, 0.6]
        sr = UnitRange{Int}[1:1, 2:2, 3:3]
        M_tot = sum(Λ_slices)
        n_bar = M_tot / L

        Uf = hcat(Uf_col, Uf_col, Uf_col)
        Cs = hcat(Cs_col, Cs_col, Cs_col)

        # Electromagnetic fields with nonzero A1_bar, E1_bar, mean A2, and phase θ so both
        # Poynting terms (∫ E2 B3 dx and -∫ E1 B3 dx) and ∫ A2 dx are simultaneously nonzero.
        A1_bar = T(0.63)
        E1_bar = T(-0.41)
        a0 = T(0.85)
        e0 = T(1.15)
        θ = T(0.7)

        for a_mean in (zero(T), T(0.35))
            A2_fn(x) = a0 * sin(k1 * (x - a) + θ) + a_mean
            E2_fn(x) = e0 * cos(k1 * (x - a))
            B3_exact(x) = a0 * k1 * cos(k1 * (x - a) + θ)

            A2_f = T[A2_fn(xj) for xj in fb.x]
            E2_f = T[E2_fn(xj) for xj in fb.x]
            A2_s = _project_maxwell_spline_real(sb, A2_fn)
            E2_s = _project_maxwell_spline_real(sb, E2_fn)

            x_nodes = T[a + T(j - 1) * fb.hx for j in 1:N]

            for q_val in (-one(T), T(1.7))
                for (kind, b, U_mat, A2_v, E2_v) in (
                    (:fourier, fb, Uf, A2_f, E2_f),
                    (:spline, sb, Cs, A2_s, E2_s)
                )
                    st = CoadjointMaxwellState(
                        b, U_mat, Λ_slices, p2_nodes, p2_weights, sr, A2_v, E2_v;
                        q = q_val, A1_bar = A1_bar, E1_bar = E1_bar)

                    fields = coadjoint_maxwell_fields(st)
                    @test keys(fields) == (:n, :ϕ, :E1, :E2, :B3, :J2)
                    for fv in values(fields)
                        @test fv isa Vector{T}
                        @test length(fv) == N
                    end
                    @test fields.E2 == st.E2 && fields.E2 !== st.E2

                    # Analytical fields at uniform nodes (Fourier) and quadrature nodes (Spline)
                    B3_ref = T[B3_exact(xj) for xj in x_nodes]
                    E1_ref = T[(q_val * n_bar * α / k1) * sin(k1 * (xj - a)) + E1_bar
                               for xj in x_nodes]
                    if kind === :fourier
                        n_ref = T[n_bar * (one(T) + α * cos(k1 * (xj - a)))
                                  for xj in x_nodes]
                        @test norm(fields.n - n_ref, Inf) ≤ 128 * e * norm(n_ref, Inf)
                        @test norm(fields.B3 - B3_ref, Inf) ≤ 128 * e * norm(B3_ref, Inf)
                        @test norm(fields.E1 - E1_ref, Inf) ≤ 128 * e * norm(E1_ref, Inf)
                        ϕ_ref = T[(q_val * n_bar * α / (k1^2)) * cos(k1 * (xj - a))
                                  for xj in x_nodes]
                        @test norm(fields.ϕ - ϕ_ref, Inf) ≤ 128 * e * norm(ϕ_ref, Inf)
                        J2_ref = T[q_val *
                                   sum(Λ_slices[l] * (p2_nodes[l] - q_val * A2_f[j]) *
                                       abs2(Uf_col[j]) / b.hx for l in 1:3)
                                   for j in 1:N]
                        @test norm(fields.J2 - J2_ref, Inf) ≤ 128 * e * norm(J2_ref, Inf)
                    else
                        @test norm(fields.B3 - B3_ref, Inf) ≤ T(1e-3) * norm(B3_ref, Inf)
                        @test norm(fields.E1 - E1_ref, Inf) ≤ T(1e-3) * norm(E1_ref, Inf)
                        n_eval = Vector{T}(b.B0T * fields.n)
                        ϕ_eval = Vector{T}(b.B0T * fields.ϕ)
                        J2_eval = Vector{T}(b.B0T * fields.J2)
                        n_ref_q = T[n_bar * (one(T) + α * cos(k1 * (xq - a)))
                                    for xq in b.xq]
                        ϕ_ref_q = T[(q_val * n_bar * α / (k1^2)) * cos(k1 * (xq - a))
                                    for xq in b.xq]
                        J2_ref_q = T[q_val *
                                     (sum(Λ_slices[l] * (p2_nodes[l] - q_val * A2_fn(xq))
                                     for l in 1:3) / L) *
                                     (one(T) + α * cos(k1 * (xq - a)))
                                     for xq in b.xq]
                        @test norm(n_eval - n_ref_q, Inf) ≤ T(1e-3) * norm(n_ref_q, Inf)
                        @test norm(ϕ_eval - ϕ_ref_q, Inf) ≤ T(1e-3) * norm(ϕ_ref_q, Inf)
                        @test norm(J2_eval - J2_ref_q, Inf) ≤ T(1e-3) * norm(J2_ref_q, Inf)
                    end

                    invs = coadjoint_maxwell_invariants(st)
                    @test keys(invs) == (
                        :mass, :energy_kinetic_x, :energy_kinetic_y, :energy_E1, :energy_E2,
                        :energy_B3, :energy, :purity_casimir, :momentum_x,
                        :momentum_y_canonical, :momentum_y_physical, :gauss_error,
                        :max_orthonormality_error)
                    for iv in values(invs)
                        @test typeof(iv) === T
                    end

                    # Exact discrete Gauss's law and exact energy additivity
                    gauss_tol = T === Float64 ? 1.0e-13 : 1.0f-5
                    @test invs.gauss_error < gauss_tol
                    @test invs.energy ==
                          invs.energy_kinetic_x + invs.energy_kinetic_y +
                          invs.energy_E1 + invs.energy_E2 + invs.energy_B3

                    # Exact analytical energies (including L * E1_bar^2 / 2 and -q * A1_bar shift)
                    e_B3_exact = (L * a0^2 * k1^2) / T(4)
                    e_E2_exact = (L * e0^2) / T(4)
                    e_E1_exact = (L / T(4)) * (q_val * n_bar * α)^2 / (k1^2) +
                                 T(0.5) * L * E1_bar^2
                    p_can_x_unit = (γ^2 / (one(T) + γ^2)) * hbar * k1
                    e_kin_x_exact = T(0.5) * M_tot *
                                    (
                                        (one(T) / (one(T) + γ^2)) * (-q_val * A1_bar)^2 +
                                        (γ^2 / (one(T) + γ^2)) *
                                        (hbar * k1 - q_val * A1_bar)^2)

                    # Analytical kinetic y energy:
                    # 0.5 ∑_l Λ_l ∫ (p2_l - q(a0 sin(k1 ξ + θ) + a_mean))^2 (1 + α cos(k1 ξ))/L dξ
                    # Using ∫ cos(k1 ξ) sin(k1 ξ + θ) dξ = (L/2) sin(θ),
                    # ∫ sin^2(k1 ξ + θ) dξ = L/2, ∫ sin^2(k1 ξ + θ) cos(k1 ξ) dξ = 0:
                    e_kin_y_exact = zero(T)
                    for l in 1:3
                        d_l = p2_nodes[l] - q_val * a_mean
                        avg_v2_sq = d_l^2 - q_val * a0 * α * d_l * sin(θ) +
                                    T(0.5) * (q_val * a0)^2
                        e_kin_y_exact += T(0.5) * Λ_slices[l] * avg_v2_sq
                    end

                    # Analytical momenta:
                    p_kin_x_exact = M_tot * (p_can_x_unit - q_val * A1_bar)
                    poynting_x_exact = (L / T(2)) * e0 * a0 * k1 * cos(θ)
                    mom_x_exact = p_kin_x_exact + poynting_x_exact
                    mom_y_can_exact = sum(p2_nodes[l] * Λ_slices[l] for l in 1:3)
                    int_A2 = L * a_mean

                    rtol_ana = kind === :fourier ? 256 * e : T(1e-3)
                    @test isapprox(invs.mass, M_tot; rtol = 256 * e)
                    @test isapprox(invs.energy_B3, e_B3_exact; rtol = rtol_ana)
                    @test isapprox(invs.energy_E2, e_E2_exact; rtol = rtol_ana)
                    @test isapprox(invs.energy_E1, e_E1_exact; rtol = rtol_ana)
                    @test isapprox(invs.energy_kinetic_x, e_kin_x_exact; rtol = rtol_ana)
                    @test isapprox(invs.energy_kinetic_y, e_kin_y_exact; rtol = rtol_ana)
                    @test isapprox(invs.momentum_x, mom_x_exact; rtol = rtol_ana)
                    @test isapprox(invs.momentum_y_canonical, mom_y_can_exact; rtol = 256 *
                                                                                      e)

                    # Exact canonical-p2 identity:
                    # momentum_y_physical + q * (mass / L) * ∫ A2 dx == momentum_y_canonical
                    int_A2_disc = kind === :fourier ? b.hx * sum(st.A2) :
                                  dot(b.m_int, st.A2)
                    @test isapprox(int_A2_disc, int_A2;
                        rtol = rtol_ana, atol = 256 * e * L)
                    @test isapprox(
                        invs.momentum_y_physical + q_val * (invs.mass / L) * int_A2_disc,
                        invs.momentum_y_canonical;
                        rtol = 256 * e, atol = 256 * e * M_tot)

                    # Also check the electromagnetic part -∫ E1 B3 dx != 0 directly via P_kin_y
                    p_kin_y_exact = sum(
                        Λ_slices[l] * (p2_nodes[l] - q_val * a_mean -
                         T(0.5) * q_val * a0 * α * sin(θ)) for l in 1:3)
                    @test abs(invs.momentum_y_physical - p_kin_y_exact) > T(1e-2)
                    @test abs(poynting_x_exact) > T(1e-2)
                end
            end
        end

        # Non-orthonormal orbital detected by max_orthonormality_error (diagonal and off-diagonal)
        # and weighted by orbital norm diag(G_ov_l) in momentum_y_canonical
        ψ_orth(x) = (γ - cis(k1 * (x - a))) / sqrt(L * (one(T) + γ^2))
        Uf_orth = Complex{T}[(γ - cis(k1 * (xj - a))) /
                             sqrt(T(N) * (one(T) + γ^2)) for xj in fb.x]
        Cs_orth_raw = _project_maxwell_spline_orbital(sb, ψ_orth)[:, 1]
        # M-orthogonalise Cs_orth_raw against Cs_col so ⟨u1, u_perp⟩ = 0 to machine precision
        Cs_orth = Cs_orth_raw .- dot(Cs_col, sb.M * Cs_orth_raw) .* Cs_col
        Cs_orth ./= sqrt(real(dot(Cs_orth, sb.M * Cs_orth)))
        ov = Complex{T}(T(0.3), T(0.4))  # |ov| = 0.5
        perp_w = sqrt(one(T) - abs2(ov))
        for (kind, b, u1, u_perp) in (
            (:fourier, fb, Uf_col, Uf_orth), (:spline, sb, Cs_col, Cs_orth))
            st_nonorth = CoadjointMaxwellState(
                b, reshape(T(1.1) .* u1, N, 1), T[one(T)],
                T[zero(T)], T[one(T)], UnitRange{Int}[1:1], zeros(T, N), zeros(T, N))
            @test isapprox(
                coadjoint_maxwell_invariants(st_nonorth).max_orthonormality_error,
                T(0.21); rtol = 256 * e)

            # Single orbital with squared norm 4, Λ = 1, p2 = 1 -> momentum_y_canonical == 4
            st_norm4 = CoadjointMaxwellState(
                b, reshape(T(2) .* u1, N, 1), T[one(T)],
                T[one(T)], T[one(T)], UnitRange{Int}[1:1], zeros(T, N), zeros(T, N);
                q = one(T))
            inv_norm4 = @inferred coadjoint_maxwell_invariants(st_norm4)
            @test inv_norm4.momentum_y_canonical isa T
            @test isapprox(inv_norm4.momentum_y_canonical, T(4); rtol = 128 * e)
            @test isapprox(inv_norm4.momentum_y_physical, T(4); rtol = 128 * e)
            @test isapprox(inv_norm4.mass, T(4); rtol = 128 * e)

            # Multi-column non-orthonormal slice (squared norms 4 and 9) with nonzero A2
            A2_no = kind === :fourier ?
                    T[T(0.6) * sin(k1 * (xj - a) + T(0.4)) + T(0.25) for xj in b.x] :
                    _project_maxwell_spline_real(
                b, x -> T(0.6) * sin(k1 * (x - a) + T(0.4)) + T(0.25))
            st_norm2col = CoadjointMaxwellState(
                b, hcat(T(2) .* u1, T(3) .* u_perp), T[T(1.3), T(0.7)],
                T[T(-1.7)], T[one(T)], UnitRange{Int}[1:2], A2_no, zeros(T, N);
                q = T(1.5))
            inv_norm2col = @inferred coadjoint_maxwell_invariants(st_norm2col)
            can_ref = T(-1.7) * (T(4) * T(1.3) + T(9) * T(0.7))
            int_A2_no = kind === :fourier ? b.hx * sum(A2_no) : dot(b.m_int, A2_no)
            @test isapprox(inv_norm2col.momentum_y_canonical, can_ref; rtol = 256 * e)
            @test isapprox(
                inv_norm2col.momentum_y_physical +
                T(1.5) * (inv_norm2col.mass / L) * int_A2_no,
                inv_norm2col.momentum_y_canonical; rtol = 256 * e, atol = 256 * e)

            # Rank-2 unit-norm non-orthogonal columns: diagonal Gram entries == 1, off-diagonal |ov| == 0.5
            u2 = ov .* u1 .+ perp_w .* u_perp
            st_offdiag = CoadjointMaxwellState(
                b, hcat(u1, u2), T[one(T), T(0.5)],
                T[zero(T)], T[one(T)], UnitRange{Int}[1:2], zeros(T, N), zeros(T, N))
            @test isapprox(
                coadjoint_maxwell_invariants(st_offdiag).max_orthonormality_error,
                T(0.5); rtol = 256 * e)
        end
    end

    # Fourier Nyquist mode in transverse field momentum (4-node grid, L = 4, A2 = [1, -1, 1, -1])
    fb_nyq = CoadjointFourierBasis((zero(T), T(4)), 4; hbar = one(T))
    U_nyq = reshape(Complex{T}[inv(sqrt(T(2))), zero(T), inv(sqrt(T(2))), zero(T)], 4, 1)
    A2_nyq = T[1, -1, 1, -1]
    st_nyq = CoadjointMaxwellState(
        fb_nyq, U_nyq, T[one(T)], T[zero(T)], T[one(T)],
        UnitRange{Int}[1:1], A2_nyq, zeros(T, 4); q = one(T))
    f_nyq = coadjoint_maxwell_fields(st_nyq)
    inv_nyq = @inferred coadjoint_maxwell_invariants(st_nyq)
    @test f_nyq.E1 == zeros(T, 4)
    @test f_nyq.B3 == zeros(T, 4)
    @test inv_nyq.momentum_y_canonical === zero(T)
    @test inv_nyq.momentum_y_physical isa T
    @test abs(inv_nyq.momentum_y_physical) ≤ 8 * e
    @test inv_nyq.gauss_error < (T === Float64 ? 1.0e-13 : 1.0f-5)

    # Phase-shifted complex non-Nyquist modes (imag(ϕ_hat) != 0 and imag(A2_hat) != 0)
    # plus optional Nyquist component: matches -hx * dot(E1, B3) without Nyquist and satisfies
    # the canonical-p2 identity with Nyquist
    fb_mix = CoadjointFourierBasis((zero(T), L), 8; hbar)
    k1_m = fb_mix.k[2]
    u_raw = Complex{T}[one(T) + T(0.45) * cis(k1_m * xj + T(0.6)) +
                       T(0.3) * Complex{T}(isodd(j) ? one(T) : -one(T))
                       for (j, xj) in enumerate(fb_mix.x)]
    u_mix = reshape(u_raw ./ norm(u_raw), 8, 1)
    for a_nyq in (zero(T), T(0.75))
        A2_mix = T[T(0.8) * sin(k1_m * xj + T(0.35)) +
                   a_nyq * (isodd(j) ? one(T) : -one(T)) + T(0.2)
                   for (j, xj) in enumerate(fb_mix.x)]
        st_mix = CoadjointMaxwellState(
            fb_mix, u_mix, T[T(1.3)], T[T(0.9)], T[one(T)],
            UnitRange{Int}[1:1], A2_mix, zeros(T, 8); q = T(1.4))
        f_mix = coadjoint_maxwell_fields(st_mix)
        inv_mix = coadjoint_maxwell_invariants(st_mix)
        int_A2_mix = fb_mix.hx * sum(A2_mix)
        @test isapprox(
            inv_mix.momentum_y_physical + T(1.4) * (inv_mix.mass / L) * int_A2_mix,
            inv_mix.momentum_y_canonical; rtol = 128 * e, atol = 128 * e)
        if iszero(a_nyq)
            p_kin_mix = sum(T(1.3) * abs2(u_mix[j, 1]) * (T(0.9) - T(1.4) * A2_mix[j])
            for j in 1:8)
            @test isapprox(inv_mix.momentum_y_physical,
                p_kin_mix - fb_mix.hx * dot(f_mix.E1, f_mix.B3); rtol = 128 * e)
        end
    end
end

@testset "Purity Casimir continuum 3D L² integral and overflow safety, $T" for T in (
    Float64, Float32)
    e = eps(T)
    N = 24
    L = T(4π)
    hbar = coadjoint_hbar(L, T(5.0), 12)
    fb = CoadjointFourierBasis((zero(T), L), N; hbar)
    sb = CoadjointSplineBasis((zero(T), L), N, 3; hbar)

    # Continuum 3D Gaussian: (1/2) ∭ f^2 dx dv1 dv2 = L * C^2 / (8 π σ1 σ2)
    # Use hp2 != 1 (P2 = 7, Np2 = 32 -> hp2 = 0.4375) so omitting 1/p2_weights[l] fails
    C_amp = T(1.7)
    σ1 = T(0.9)
    σ2 = T(1.3)
    P2 = T(7.0)
    Np2 = 32
    f_gauss(x, v1, v2) = C_amp * exp(-v1^2 / (T(2) * σ1^2) - v2^2 / (T(2) * σ2^2)) /
                         (T(2π) * σ1 * σ2)
    purity_exact = (L * C_amp^2) / (T(8) * T(π) * σ1 * σ2)

    for b in (fb, sb)
        st_g = CoadjointMaxwellState(
            b, f_gauss, (-P2, P2), Np2, x -> zero(T), x -> zero(T);
            rmax = N, rtol = T(1e-10))
        invs_g = coadjoint_maxwell_invariants(st_g)
        @test invs_g.purity_casimir isa T
        @test isapprox(invs_g.purity_casimir, purity_exact; rtol = T(1e-2))
    end

    # Direct non-uniform p2_weights check against the exact discrete formula
    p2_n = T[-0.5, 0.8]
    p2_w = T[0.3, 2.7]
    Λ_d = T[1.2, 0.7]
    sr_d = UnitRange{Int}[1:1, 2:2]
    pur_disc = (Λ_d[1]^2 / p2_w[1] + Λ_d[2]^2 / p2_w[2]) / (T(4) * T(π) * hbar)
    Uf_d = hcat(
        fill(Complex{T}(inv(sqrt(T(N)))), N, 1),
        fill(Complex{T}(inv(sqrt(T(N)))), N, 1))
    st_df = CoadjointMaxwellState(
        fb, Uf_d, Λ_d, p2_n, p2_w, sr_d, zeros(T, N), zeros(T, N))
    @test isapprox(coadjoint_maxwell_invariants(st_df).purity_casimir, pur_disc;
        rtol = 128 * e)

    c_unif = fill(Complex{T}(inv(sqrt(L))), N, 1)
    st_ds = CoadjointMaxwellState(
        sb, hcat(c_unif, c_unif), Λ_d, p2_n, p2_w, sr_d, zeros(T, N), zeros(T, N))
    @test isapprox(coadjoint_maxwell_invariants(st_ds).purity_casimir, pur_disc;
        rtol = 256 * e)

    # Overflow safety in Float32: Λ ~ 1e20 (Λ^2 overflows Float32, scaled purity stays finite)
    if T === Float32
        fb_sc = CoadjointFourierBasis((0.0f0, Float32(4π)), 16; hbar = 1.0f16)
        u_sc = fill(ComplexF32(0.25f0), 16, 2)
        st_sc_f = CoadjointMaxwellState(
            fb_sc, u_sc, Float32[1.0f20, 2.0f20], Float32[-1.0f0, 1.0f0],
            Float32[0.4f0, 2.5f0], UnitRange{Int}[1:1, 2:2],
            zeros(Float32, 16), zeros(Float32, 16))
        pur_f = coadjoint_maxwell_invariants(st_sc_f).purity_casimir
        pur_f_ref = Float32((1.0e40 / 0.4 + 4.0e40 / 2.5) / (4 * π * 1.0e16))
        @test isfinite(pur_f) && isapprox(pur_f, pur_f_ref; rtol = 128 * e)

        sb_sc = CoadjointSplineBasis((0.0f0, Float32(4π)), 16, 3; hbar = 1.0f20)
        cs_sc = fill(ComplexF32(inv(sqrt(Float32(4π)))), 16, 1)
        st_sc_s = CoadjointMaxwellState(
            sb_sc, cs_sc, Float32[1.0f20], Float32[0.0f0], Float32[1.0f20],
            UnitRange{Int}[1:1], zeros(Float32, 16), zeros(Float32, 16))
        pur_s = coadjoint_maxwell_invariants(st_sc_s).purity_casimir
        pur_s_ref = Float32(1.0e40 / (4 * π * 1.0e20 * 1.0e20))
        @test isfinite(pur_s) && isapprox(pur_s, pur_s_ref; rtol = 256 * e)

        # Small and subnormal p2_weights overflow safety on both Fourier and Spline
        fb_sw = CoadjointFourierBasis((0.0f0, 1.0f20), 4; hbar = 5.0f37)
        Uf_sw = fill(ComplexF32(0.5f0), 4, 1)
        sb_sw = CoadjointSplineBasis((0.0f0, 1.0f20), 4, 1; hbar = 5.0f37)
        Cs_sw = VlasovMethods._canonical_unit_orbital(sb_sw)
        ref_small_w = Float32((4.0e22)^2 / (4 * π * 5.0e37 * 1.0e-32))
        ref_sub_w = Float32((1.5e16)^2 / (4 * π * 5.0e37 * Float64(nextfloat(0.0f0))))
        for (b_sw, U_sw) in ((fb_sw, Uf_sw), (sb_sw, Cs_sw))
            st_small_w = CoadjointMaxwellState(
                b_sw, U_sw, Float32[4.0f22], Float32[0.0f0], Float32[1.0f-32],
                UnitRange{Int}[1:1], zeros(Float32, 4), zeros(Float32, 4))
            p_small_w = coadjoint_maxwell_invariants(st_small_w).purity_casimir
            @test isfinite(p_small_w) && isapprox(p_small_w, ref_small_w; rtol = 256 * e)

            st_sub_w = CoadjointMaxwellState(
                b_sw, U_sw, Float32[1.5f16], Float32[0.0f0], Float32[nextfloat(0.0f0)],
                UnitRange{Int}[1:1], zeros(Float32, 4), zeros(Float32, 4))
            p_sub_w = coadjoint_maxwell_invariants(st_sub_w).purity_casimir
            @test isfinite(p_sub_w) && isapprox(p_sub_w, ref_sub_w; rtol = 256 * e)
        end

        # Genuinely overflowing purity returns +Inf32, never NaN32
        fb_ovf = CoadjointFourierBasis((0.0f0, Float32(4π)), 16; hbar = 0.37f0)
        st_ovf = CoadjointMaxwellState(
            fb_ovf, fill(ComplexF32(0.25f0), 16, 1), Float32[1.0f35],
            Float32[0.0f0], Float32[1.0f0], UnitRange{Int}[1:1],
            zeros(Float32, 16), zeros(Float32, 16))
        pur_ovf = coadjoint_maxwell_invariants(st_ovf).purity_casimir
        @test !isnan(pur_ovf) && isinf(pur_ovf) && pur_ovf > 0.0f0
    end
end

@testset "Extreme scales, NaN propagation, and Float32 overflow/underflow safety" begin
    e32 = eps(Float32)

    # NaN in Poisson potential propagates into gauss_error instead of being dropped as 0
    fb_nan = CoadjointFourierBasis((0.0f0, Float32(4π)), 16; hbar = 0.5f0)
    st_nan = CoadjointMaxwellState(
        fb_nan, fill(ComplexF32(1.0f18), 16, 2), Float32[1.0f5, 1.0f5],
        Float32[-1.0f0, 1.0f0], Float32[1.0f0, 1.0f0], UnitRange{Int}[1:1, 2:2],
        zeros(Float32, 16), zeros(Float32, 16))
    @test any(isnan, coadjoint_maxwell_fields(st_nan).ϕ)
    @test isnan(coadjoint_maxwell_invariants(st_nan).gauss_error)

    # Fourier J2 avoids premature overflow/underflow in q * inv(hx)
    fb_tiny = CoadjointFourierBasis((0.0f0, 1.0f-19), 4; hbar = 1.0f-19)
    U_z = zeros(ComplexF32, 4, 1)
    U_z[1, 1] = 1.0f0
    st_j2_ovf = CoadjointMaxwellState(
        fb_tiny, U_z, Float32[0.0f0], Float32[0.0f0], Float32[1.0f0],
        UnitRange{Int}[1:1], zeros(Float32, 4), zeros(Float32, 4); q = 1.0f20)
    @test coadjoint_maxwell_fields(st_j2_ovf).J2 == zeros(Float32, 4)

    fb_huge = CoadjointFourierBasis((0.0f0, 1.0f18), 4; hbar = 1.0f18)
    st_j2_unf = CoadjointMaxwellState(
        fb_huge, fill(ComplexF32(0.5f0), 4, 1), Float32[1.0f30],
        Float32[1.0f0], Float32[1.0f0], UnitRange{Int}[1:1],
        zeros(Float32, 4), zeros(Float32, 4); q = 1.0f-28)
    j2_unf = coadjoint_maxwell_fields(st_j2_unf).J2
    @test all(x -> isfinite(x) && isapprox(x, 1.0f-16; rtol = 64 * e32), j2_unf)

    # Field and kinetic energies avoid premature Float32 overflow at extreme scales
    fb_small = CoadjointFourierBasis((0.0f0, 0.1f0), 8; hbar = 0.01f0)
    U_sm = zeros(ComplexF32, 8, 1)
    U_sm[1, 1] = 1.0f0
    e_e1 = coadjoint_maxwell_invariants(CoadjointMaxwellState(
        fb_small, U_sm, Float32[1.0f0], Float32[0.0f0], Float32[1.0f0],
        UnitRange{Int}[1:1], zeros(Float32, 8), zeros(Float32, 8); E1_bar = 2.0f19)).energy_E1
    @test isfinite(e_e1) && isapprox(e_e1, Float32(0.5 * 0.1 * 4.0e38); rtol = 64 * e32)

    e_e2 = coadjoint_maxwell_invariants(CoadjointMaxwellState(
        fb_small, U_sm, Float32[1.0f0], Float32[0.0f0], Float32[1.0f0],
        UnitRange{Int}[1:1], zeros(Float32, 8), fill(2.0f19, 8))).energy_E2
    @test isfinite(e_e2) && isapprox(e_e2, Float32(0.5 * 0.1 * 4.0e38); rtol = 64 * e32)

    for (N_b3, L_b3) in ((16, Float32(2π)), (32, Float32(4π)))
        fb_b3 = CoadjointFourierBasis((0.0f0, L_b3), N_b3; hbar = 0.1f0)
        k1_b3 = fb_b3.k[2]
        A2_b3 = Float32[1.0f19 * sin(k1_b3 * xj) for xj in fb_b3.x]
        e_b3 = coadjoint_maxwell_invariants(CoadjointMaxwellState(
            fb_b3, fill(ComplexF32(inv(sqrt(Float32(N_b3)))), N_b3, 1), Float32[1.0f0],
            Float32[0.0f0], Float32[1.0f0], UnitRange{Int}[1:1],
            A2_b3, zeros(Float32, N_b3))).energy_B3
        e_b3_ref = Float32(Float64(L_b3) * (1.0e19)^2 * Float64(k1_b3)^2 / 4)
        @test isfinite(e_b3) && isapprox(e_b3, e_b3_ref; rtol = 128 * e32)
    end

    sb_kx = CoadjointSplineBasis((0.0f0, Float32(4π)), 8, 3; hbar = 0.5f0)
    C_kx = VlasovMethods._canonical_unit_orbital(sb_kx)
    e_kx_s = coadjoint_maxwell_invariants(CoadjointMaxwellState(
        sb_kx, C_kx, Float32[1.0f-4], Float32[0.0f0], Float32[1.0f0],
        UnitRange{Int}[1:1], zeros(Float32, 8), zeros(Float32, 8);
        q = 1.0f0, A1_bar = -3.0f19)).energy_kinetic_x
    @test isfinite(e_kx_s) &&
          isapprox(e_kx_s, Float32(0.5 * 1.0e-4 * 9.0e38); rtol = 256 * e32)

    # Spline callable L² projection avoids overflow/underflow at extreme domain lengths L
    sb_bigL = CoadjointSplineBasis((0.0f0, 1.0f18), 16, 3; hbar = 1.0f36)
    st_bigL = CoadjointMaxwellState(
        sb_bigL, (x, v1, v2) -> exp(-v1^2 - v2^2), (-1.0f0, 1.0f0), 2,
        x -> 1.0f25, x -> 0.0f0)
    @test all(x -> isfinite(x) && isapprox(x, 1.0f25; rtol = 1.0f-4), st_bigL.A2)

    sb_tinyL = CoadjointSplineBasis((0.0f0, 1.0f-20), 16, 3; hbar = 1.0f-20)
    st_tinyL = CoadjointMaxwellState(
        sb_tinyL, (x, v1, v2) -> exp(-v1^2 - v2^2), (-1.0f0, 1.0f0), 2,
        x -> 1.0f-25, x -> 0.0f0)
    @test all(x -> isfinite(x) && isapprox(x, 1.0f-25; rtol = 1.0f-4), st_tinyL.A2)

    # Subnormal callable projection on huge L preserves amplitude via magnitude scaling
    st_sub_bigL = CoadjointMaxwellState(
        sb_bigL, (x, v1, v2) -> exp(-v1^2 - v2^2), (-1.0f0, 1.0f0), 2,
        x -> nextfloat(0.0f0), x -> 0.0f0)
    @test all(
        x -> isfinite(x) && isapprox(x, nextfloat(0.0f0); rtol = 1.0f-4), st_sub_bigL.A2)

    # Direct _solve_M_circulant scaling avoids FFT overflow and propagates NaN
    sb32_16 = CoadjointSplineBasis((0.0f0, Float32(4π)), 16, 3; hbar = 0.5f0)
    sol_big_b = VlasovMethods._solve_M_circulant(sb32_16, fill(1.0f38, 16))
    @test all(
        x -> isfinite(x) && isapprox(x, Float32(1.0e38 / sb32_16.hx); rtol = 128 * e32),
        sol_big_b)
    @test all(isnan, VlasovMethods._solve_M_circulant(sb32_16, fill(NaN32, 16)))

    # Unified Spline quadrature-to-spline projection on extreme L, Λ, q (fields.n and fields.J2)
    sb_tiny20 = CoadjointSplineBasis((0.0f0, 1.0f-20), 4, 1; hbar = 1.0f-20)
    st_tiny20 = CoadjointMaxwellState(
        sb_tiny20, fill(ComplexF32(1.0f10), 4, 1), Float32[1.0f-20],
        Float32[1.0f0], Float32[1.0f0], UnitRange{Int}[1:1],
        zeros(Float32, 4), zeros(Float32, 4); q = 1.0f-25)
    f_tiny20 = coadjoint_maxwell_fields(st_tiny20)
    @test all(x -> isfinite(x) && isapprox(x, 1.0f0; rtol = 128 * e32), f_tiny20.n)
    @test all(
        i -> isfinite(f_tiny20.J2[i]) &&
             isapprox(f_tiny20.J2[i], 1.0f-25 * f_tiny20.n[i]; rtol = 128 * e32),
        1:4)

    st_wn_unf = CoadjointMaxwellState(
        sb_tiny20, fill(ComplexF32(1.0f0), 4, 1), Float32[1.0f-25],
        Float32[1.0f0], Float32[1.0f0], UnitRange{Int}[1:1],
        zeros(Float32, 4), zeros(Float32, 4); q = 1.0f0)
    f_wn_unf = coadjoint_maxwell_fields(st_wn_unf)
    @test all(x -> isfinite(x) && isapprox(x, 1.0f-25; rtol = 128 * e32), f_wn_unf.n)
    inv_wn_unf = coadjoint_maxwell_invariants(st_wn_unf)
    @test inv_wn_unf.mass isa Float32 && inv_wn_unf.mass > 0.0f0
    @test inv_wn_unf.gauss_error == 0.0f0

    st_wn_e1 = CoadjointMaxwellState(
        sb_tiny20, reshape(ComplexF32[1.0f0, 0.0f0, 0.0f0, 0.0f0], 4, 1), Float32[1.0f-25],
        Float32[1.0f0], Float32[1.0f0], UnitRange{Int}[1:1],
        zeros(Float32, 4), zeros(Float32, 4); q = 1.0f38)
    f_wn_e1 = coadjoint_maxwell_fields(st_wn_e1)
    inv_wn_e1 = coadjoint_maxwell_invariants(st_wn_e1)
    Ψ_wn64 = Matrix{ComplexF64}(sb_tiny20.B0T) * Matrix{ComplexF64}(st_wn_e1.U)
    b_wn64 = Matrix{Float64}(sb_tiny20.B0) *
             (Float64.(sb_tiny20.wq) .* (Float64(1.0f-25) .* abs2.(Ψ_wn64[:, 1])))
    rhs_wn64 = Float64(1.0f38) .*
               (b_wn64 .- (sum(b_wn64) / Float64(sb_tiny20.L)) .* Float64.(sb_tiny20.m_int))
    ϕ_wn64 = real.(VlasovMethods.ifft(VlasovMethods.fft(ComplexF64.(rhs_wn64)) .*
                                      Float64.(sb_tiny20.K_pinv_eig)))
    e1_wn_ref = Float32(0.5 * dot(ϕ_wn64, rhs_wn64))
    @test all(isfinite, f_wn_e1.ϕ) &&
          norm(f_wn_e1.ϕ - Float32.(ϕ_wn64), Inf) ≤ 256 * e32 * norm(Float32.(ϕ_wn64), Inf)
    @test isfinite(inv_wn_e1.energy_E1) && inv_wn_e1.energy_E1 > 0.0f0 &&
          isapprox(inv_wn_e1.energy_E1, e1_wn_ref; rtol = 256 * e32)

    sb_big20 = CoadjointSplineBasis((0.0f0, 1.0f20), 4, 1; hbar = 1.0f20)
    C_big20 = VlasovMethods._canonical_unit_orbital(sb_big20)
    st_big20 = CoadjointMaxwellState(
        sb_big20, C_big20, Float32[1.0f38],
        Float32[1.0f0], Float32[1.0f0], UnitRange{Int}[1:1],
        zeros(Float32, 4), zeros(Float32, 4); q = 1.0f20)
    f_big20 = coadjoint_maxwell_fields(st_big20)
    @test all(isfinite, f_big20.J2[2:4])
    @test isapprox(f_big20.J2[2:4], 1.0f20 .* f_big20.n[2:4]; rtol = 256 * e32)
    inv_big20 = coadjoint_maxwell_invariants(st_big20)
    @test !isnan(inv_big20.gauss_error) && !isnan(inv_big20.energy_E1) &&
          isinf(inv_big20.energy_E1) && inv_big20.energy_E1 > 0.0f0

    st_big20_e1 = CoadjointMaxwellState(
        sb_big20, reshape(ComplexF32[2.0f0, 0.0f0, 0.0f0, 0.0f0], 4, 1), Float32[1.0f20],
        Float32[1.0f0], Float32[1.0f0], UnitRange{Int}[1:1],
        zeros(Float32, 4), zeros(Float32, 4); q = 1.0f-30)
    inv_big20_e1 = coadjoint_maxwell_invariants(st_big20_e1)
    Ψ_b20_64 = Matrix{ComplexF64}(sb_big20.B0T) * Matrix{ComplexF64}(st_big20_e1.U)
    b_b20_64 = Matrix{Float64}(sb_big20.B0) *
               (Float64.(sb_big20.wq) .* (Float64(1.0f20) .* abs2.(Ψ_b20_64[:, 1])))
    rhs_b20_64 = Float64(1.0f-30) .*
                 (b_b20_64 .-
                  (sum(b_b20_64) / Float64(sb_big20.L)) .* Float64.(sb_big20.m_int))
    ϕ_b20_64 = real.(VlasovMethods.ifft(VlasovMethods.fft(ComplexF64.(rhs_b20_64)) .*
                                        Float64.(sb_big20.K_pinv_eig)))
    e1_b20_ref = Float32(0.5 * dot(ϕ_b20_64, rhs_b20_64))
    @test isfinite(inv_big20_e1.energy_E1) &&
          isapprox(inv_big20_e1.energy_E1, e1_b20_ref; rtol = 256 * e32)
    @test isfinite(inv_big20_e1.gauss_error) &&
          inv_big20_e1.gauss_error ≤ 256 * e32 * Float32(norm(rhs_b20_64, Inf))

    # Spline J2 e_Λ scaling avoids overflow in j2_q before small q is applied (plus zero/NaN guards)
    sb_j2_el = CoadjointSplineBasis((0.0f0, 4.0f0), 4, 1; hbar = 1.0f0)
    st_j2_el = CoadjointMaxwellState(
        sb_j2_el, fill(ComplexF32(1.0f0), 4, 1), Float32[1.0f38],
        Float32[10.0f0], Float32[1.0f0], UnitRange{Int}[1:1],
        zeros(Float32, 4), zeros(Float32, 4); q = 1.0f-20)
    f_j2_el = coadjoint_maxwell_fields(st_j2_el)
    @test all(x -> isfinite(x) && isapprox(x, 1.0f19; rtol = 256 * e32), f_j2_el.J2)

    st_j2_z = CoadjointMaxwellState(
        sb_j2_el, fill(ComplexF32(1.0f0), 4, 1), Float32[0.0f0],
        Float32[10.0f0], Float32[1.0f0], UnitRange{Int}[1:1],
        zeros(Float32, 4), zeros(Float32, 4); q = 1.0f0)
    @test coadjoint_maxwell_fields(st_j2_z).J2 == zeros(Float32, 4)

    st_j2_nan = CoadjointMaxwellState(
        sb_j2_el, fill(ComplexF32(1.0f0), 4, 1), Float32[1.0f0],
        Float32[10.0f0], Float32[1.0f0], UnitRange{Int}[1:1],
        zeros(Float32, 4), zeros(Float32, 4); q = 1.0f0)
    st_j2_nan.Λ[1] = NaN32
    @test all(isnan, coadjoint_maxwell_fields(st_j2_nan).J2)

    # Public Spline J2 with large Λ and q, plus (Λ * abs2) * (p2 - qA2) associativity (Fourier & Spline)
    sb16 = CoadjointSplineBasis((0.0f0, 16.0f0), 16, 3; hbar = 1.0f0)
    st_sb16 = CoadjointMaxwellState(
        sb16, fill(ComplexF32(0.25f0), 16, 1), Float32[1.0f38],
        Float32[1.0f0], Float32[1.0f0], UnitRange{Int}[1:1],
        zeros(Float32, 16), zeros(Float32, 16); q = 10.0f0)
    f_sb16 = coadjoint_maxwell_fields(st_sb16)
    @test all(x -> isfinite(x) && isapprox(x, 6.25f37; rtol = 256 * e32), f_sb16.J2)

    fb16 = CoadjointFourierBasis((0.0f0, 16.0f0), 16; hbar = 1.0f0)
    for b_assoc in (fb16, sb16)
        st_assoc = CoadjointMaxwellState(
            b_assoc, fill(ComplexF32(0.25f0), 16, 1), Float32[1.0f38],
            Float32[10.0f0], Float32[1.0f0], UnitRange{Int}[1:1],
            zeros(Float32, 16), zeros(Float32, 16); q = 1.0f0)
        f_assoc = coadjoint_maxwell_fields(st_assoc)
        @test all(x -> isfinite(x) && isapprox(x, 6.25f37; rtol = 256 * e32), f_assoc.J2)
    end
    st_assoc_p2 = CoadjointMaxwellState(
        sb16, fill(ComplexF32(0.25f0), 16, 1), Float32[1.99f0],
        Float32[3.0f38], Float32[1.0f0], UnitRange{Int}[1:1],
        zeros(Float32, 16), zeros(Float32, 16); q = 1.0f-10)
    f_assoc_p2 = coadjoint_maxwell_fields(st_assoc_p2)
    @test all(
        x -> isfinite(x) && isapprox(x, Float32(1.99 * 0.0625 * 3.0e38 * 1.0e-10);
            rtol = 256 * e32), f_assoc_p2.J2)

    # Fourier J2 scaling avoids overflow in q * s when hx is large
    fb_big = CoadjointFourierBasis((0.0f0, 4.0f18), 4; hbar = 1.0f18)
    st_big_j2 = CoadjointMaxwellState(
        fb_big, fill(ComplexF32(0.5f0), 4, 1), Float32[1.0f20],
        Float32[1.0f0], Float32[1.0f0], UnitRange{Int}[1:1],
        zeros(Float32, 4), zeros(Float32, 4); q = 1.0f20)
    f_big_j2 = coadjoint_maxwell_fields(st_big_j2)
    @test all(x -> isfinite(x) && isapprox(x, 2.5f21; rtol = 64 * e32), f_big_j2.J2)

    # Fourier A2 differentiation and energy_B3 scaling (zero, huge constant, tiny L, huge k, NaN)
    fb32_16 = CoadjointFourierBasis((0.0f0, Float32(4π)), 16; hbar = 0.5f0)
    st_a2_zero = CoadjointMaxwellState(
        fb32_16, fill(ComplexF32(0.25f0), 16, 1), Float32[1.0f0],
        Float32[0.0f0], Float32[1.0f0], UnitRange{Int}[1:1],
        zeros(Float32, 16), zeros(Float32, 16))
    @test coadjoint_maxwell_fields(st_a2_zero).B3 == zeros(Float32, 16)
    @test coadjoint_maxwell_invariants(st_a2_zero).energy_B3 == 0.0f0

    st_a2_const = CoadjointMaxwellState(
        fb32_16, fill(ComplexF32(0.25f0), 16, 1), Float32[0.0f0],
        Float32[0.0f0], Float32[1.0f0], UnitRange{Int}[1:1],
        fill(1.0f38, 16), zeros(Float32, 16))
    f_a2_const = coadjoint_maxwell_fields(st_a2_const)
    inv_a2_const = coadjoint_maxwell_invariants(st_a2_const)
    @test f_a2_const.B3 == zeros(Float32, 16)
    @test inv_a2_const.energy_B3 == 0.0f0
    @test inv_a2_const.momentum_y_physical == 0.0f0
    @test isfinite(inv_a2_const.energy)

    st_a2_nan = CoadjointMaxwellState(
        fb32_16, fill(ComplexF32(0.25f0), 16, 1), Float32[1.0f0],
        Float32[0.0f0], Float32[1.0f0], UnitRange{Int}[1:1],
        ones(Float32, 16), zeros(Float32, 16))
    st_a2_nan.A2[1] = NaN32
    @test any(isnan, coadjoint_maxwell_fields(st_a2_nan).B3)
    inv_a2_nan = coadjoint_maxwell_invariants(st_a2_nan)
    @test isnan(inv_a2_nan.energy_B3)
    @test isnan(inv_a2_nan.momentum_y_physical)

    # Extreme-scale Fourier Nyquist transverse field momentum scaling (e_b3, e_phi, and NaN U)
    U_nyq32 = reshape(ComplexF32[inv(sqrt(2.0f0)), 0.0f0, inv(sqrt(2.0f0)), 0.0f0], 4, 1)
    fb_nyq_tinyL = CoadjointFourierBasis((0.0f0, 1.0f-15), 4; hbar = 1.0f-15)
    st_nyq_tinyL = CoadjointMaxwellState(
        fb_nyq_tinyL, U_nyq32, Float32[1.0f0], Float32[0.0f0], Float32[1.0f0],
        UnitRange{Int}[1:1], Float32[1.0f25, -1.0f25, 1.0f25, -1.0f25], zeros(Float32, 4);
        q = 1.0f-20)
    inv_nyq_tinyL = coadjoint_maxwell_invariants(st_nyq_tinyL)
    @test inv_nyq_tinyL.momentum_y_physical isa Float32 &&
          isfinite(inv_nyq_tinyL.momentum_y_physical) &&
          abs(inv_nyq_tinyL.momentum_y_physical) ≤ 16 * e32 * 1.0f5

    fb_nyq_bigq = CoadjointFourierBasis((0.0f0, 4.0f0), 4; hbar = 1.0f0)
    st_nyq_bigq = CoadjointMaxwellState(
        fb_nyq_bigq, U_nyq32, Float32[1.0f0], Float32[0.0f0], Float32[1.0f0],
        UnitRange{Int}[1:1], Float32[1.0f-38, -1.0f-38, 1.0f-38, -1.0f-38], zeros(Float32, 4);
        q = 3.0f38)
    inv_nyq_bigq = coadjoint_maxwell_invariants(st_nyq_bigq)
    @test inv_nyq_bigq.momentum_y_physical isa Float32 &&
          isfinite(inv_nyq_bigq.momentum_y_physical) &&
          abs(inv_nyq_bigq.momentum_y_physical) ≤ 16 * e32 * 3.0f0

    st_nyq_unan = CoadjointMaxwellState(
        fb_nyq_bigq, U_nyq32, Float32[1.0f0], Float32[0.0f0], Float32[1.0f0],
        UnitRange{Int}[1:1], zeros(Float32, 4), zeros(Float32, 4); q = 1.0f0)
    st_nyq_unan.U[1, 1] = ComplexF32(NaN32, 0.0f0)
    @test isnan(coadjoint_maxwell_invariants(st_nyq_unan).momentum_y_physical)
    @test isnan(VlasovMethods._fourier_em_momentum_y(
        fb_nyq_bigq, zeros(ComplexF32, 4), fill(ComplexF32(NaN32), 4), 0))

    fb_tinyk = CoadjointFourierBasis((0.0f0, 1.0f-20), 16; hbar = 1.0f-20)
    k1_tk = fb_tinyk.k[2]
    for (amp, check_e) in ((1.0f-30, true), (1.0f-44, false))
        A2_tk = Float32[amp * sin(k1_tk * xj) for xj in fb_tinyk.x]
        st_tk = CoadjointMaxwellState(
            fb_tinyk, fill(ComplexF32(0.25f0), 16, 1), Float32[1.0f0],
            Float32[0.0f0], Float32[1.0f0], UnitRange{Int}[1:1],
            A2_tk, zeros(Float32, 16))
        f_tk = coadjoint_maxwell_fields(st_tk)
        inv_tk = coadjoint_maxwell_invariants(st_tk)
        # Exact Float64 spectral derivative of the Float32 vector A2_tk (accounts for subnormal quantisation)
        N_tk = length(A2_tk)
        A2_hat64 = ComplexF64[sum(Float64(A2_tk[j]) * cis(-2π * (m - 1) * (j - 1) / N_tk)
                              for j in 1:N_tk) for m in 1:N_tk]
        B3_tk_ref = Float32[Float32(real(sum((im * Float64(fb_tinyk.k[m]) * A2_hat64[m]) *
                                             cis(2π * (m - 1) * (j - 1) / N_tk)
                            for m in 1:N_tk)) / N_tk)
                            for j in 1:N_tk]
        @test all(isfinite, f_tk.B3)
        @test norm(f_tk.B3 - B3_tk_ref, Inf) ≤ 256 * e32 * norm(B3_tk_ref, Inf)
        if check_e
            e_tk_ref = Float32(Float64(fb_tinyk.L) * Float64(amp)^2 * Float64(k1_tk)^2 / 4)
            @test isfinite(inv_tk.energy_B3)
            @test isapprox(inv_tk.energy_B3, e_tk_ref; rtol = 1.0f-3)
        end
    end

    # Huge k mode near floatmax(Float32) stays finite via wavenumber scaling in Fourier B3 and energy_B3
    fb_tiny36 = CoadjointFourierBasis((0.0f0, 1.0f-36), 32; hbar = 1.0f-36)
    k15_t36 = fb_tiny36.k[16]
    A2_t36 = Float32[1.0f-36 * sin(k15_t36 * xj) for xj in fb_tiny36.x]
    st_t36_f = CoadjointMaxwellState(
        fb_tiny36, fill(ComplexF32(inv(sqrt(32.0f0))), 32, 1), Float32[1.0f0],
        Float32[0.0f0], Float32[1.0f0], UnitRange{Int}[1:1],
        A2_t36, zeros(Float32, 32))
    f_t36_f = coadjoint_maxwell_fields(st_t36_f)
    inv_t36_f = coadjoint_maxwell_invariants(st_t36_f)
    B3_t36_ref = Float32[Float32(1.0e-36 * Float64(k15_t36) *
                                 cos(Float64(k15_t36) * Float64(xj)))
                         for xj in fb_tiny36.x]
    e_t36_ref = Float32(1.0e-36 * (1.0e-36)^2 * Float64(k15_t36)^2 / 4)
    @test all(isfinite, f_t36_f.B3)
    @test norm(f_t36_f.B3 - B3_t36_ref, Inf) ≤ 256 * e32 * norm(B3_t36_ref, Inf)
    @test isfinite(inv_t36_f.energy_B3) &&
          isapprox(inv_t36_f.energy_B3, e_t36_ref; rtol = 256 * e32)

    # Large N with tiny L keeps Fourier energy_B3 within a few ULPs (no subnormal hx * invN)
    fb_1000 = CoadjointFourierBasis((0.0f0, 1.0f-35), 1000; hbar = 1.0f-37)
    k1_1000 = fb_1000.k[2]
    A2_1000 = Float32[1.0f-35 * sin(k1_1000 * xj) for xj in fb_1000.x]
    st_1000 = CoadjointMaxwellState(
        fb_1000, fill(ComplexF32(inv(sqrt(1000.0f0))), 1000, 1), Float32[1.0f0],
        Float32[0.0f0], Float32[1.0f0], UnitRange{Int}[1:1],
        A2_1000, zeros(Float32, 1000))
    inv_1000 = coadjoint_maxwell_invariants(st_1000)
    e_1000_ref = Float32(Float64(fb_1000.L) * (1.0e-35)^2 * Float64(k1_1000)^2 / 4)
    @test isfinite(inv_1000.energy_B3) &&
          isapprox(inv_1000.energy_B3, e_1000_ref; rtol = 16 * e32)

    # _scaled_sum_abs2 uses componentwise _abs_inf (avoids complex hypot overflow) and propagates NaN
    @test isapprox(
        VlasovMethods._scaled_sum_abs2(1.0f-42, ComplexF32[ComplexF32(3.0f38, 3.0f38)]),
        Float32(Float64(1.0f-42) * 2 * Float64(3.0f38)^2); rtol = 64 * e32)
    @test isnan(VlasovMethods._scaled_sum_abs2(1.0f0, ComplexF32[ComplexF32(NaN32, 0.0f0)]))

    # Spline energy_kinetic_x and P_kin_x quadrature scaling:
    # 1. Genuinely overflowing states return +Inf32 rather than NaN32
    C_pw = _project_maxwell_spline_orbital(sb_kx, x -> cis(sb_kx.k[2] * x))
    for (C_ovf, lam_ovf, a1_ovf) in (
        (C_kx, 1.0f20, 1.0f20),
        (C_kx, 1.0f38, 10.0f0),
        (C_pw, 1.0f20, 1.0f20)
    )
        st_ovf = CoadjointMaxwellState(
            sb_kx, C_ovf, Float32[lam_ovf], Float32[0.0f0], Float32[1.0f0],
            UnitRange{Int}[1:1], zeros(Float32, 8), zeros(Float32, 8);
            q = 1.0f0, A1_bar = a1_ovf)
        ekx_ovf = coadjoint_maxwell_invariants(st_ovf).energy_kinetic_x
        @test !isnan(ekx_ovf) && isinf(ekx_ovf) && ekx_ovf > 0.0f0
    end

    # 2. Finite extreme-scale Spline energy_kinetic_x matches Float64 quadrature reference
    st_hugeC = CoadjointMaxwellState(
        sb_kx, 2.0f19 .* C_kx, Float32[1.0f-42], Float32[0.0f0], Float32[1.0f0],
        UnitRange{Int}[1:1], zeros(Float32, 8), zeros(Float32, 8);
        q = 1.0f0, A1_bar = 1.0f20)
    inv_hugeC = coadjoint_maxwell_invariants(st_hugeC)
    B1_kx = basis_values(sb_kx.quadrature, 1)
    Ψ_huge64 = Matrix{ComplexF64}(sb_kx.B0T) * Matrix{ComplexF64}(st_hugeC.U)
    Ψp_huge64 = transpose(Matrix{ComplexF64}(B1_kx)) * Matrix{ComplexF64}(st_hugeC.U)
    e_hugeC_ref = Float32(0.5 * Float64(1.0f-42) *
                          sum(Float64.(sb_kx.wq) .*
                              abs2.(-im * 0.5 .* Ψp_huge64[:, 1] .-
                                    Float64(1.0f20) .* Ψ_huge64[:, 1])))
    @test isfinite(inv_hugeC.energy_kinetic_x) &&
          isapprox(inv_hugeC.energy_kinetic_x, e_hugeC_ref; rtol = 256 * e32)

    sb_ext = CoadjointSplineBasis((0.0f0, 1.0f-10), 8, 3; hbar = 1.0f10)
    C_ext = _project_maxwell_spline_orbital(sb_ext, x -> cis(sb_ext.k[2] * x))
    st_ext = CoadjointMaxwellState(
        sb_ext, C_ext, Float32[1.0f-10], Float32[0.0f0], Float32[1.0f0],
        UnitRange{Int}[1:1], zeros(Float32, 8), zeros(Float32, 8);
        q = 1.0f0, A1_bar = 0.0f0)
    inv_ext = coadjoint_maxwell_invariants(st_ext)
    B1_ext = basis_values(sb_ext.quadrature, 1)
    Ψp_ext64 = transpose(Matrix{ComplexF64}(B1_ext)) * Matrix{ComplexF64}(C_ext)
    e_ext_ref = Float32(0.5 * 1.0e-10 *
                        sum(Float64.(sb_ext.wq) .* abs2.(1.0e10 .* Ψp_ext64[:, 1])))
    @test isfinite(inv_ext.energy_kinetic_x) &&
          isapprox(inv_ext.energy_kinetic_x, e_ext_ref; rtol = 256 * e32)

    # 3. Non-finite entries propagate into Spline energy_kinetic_x and fields.n
    st_nan_a1 = CoadjointMaxwellState(
        sb_kx, C_pw, Float32[1.0f0], Float32[0.0f0], Float32[1.0f0],
        UnitRange{Int}[1:1], zeros(Float32, 8), zeros(Float32, 8);
        q = 1.0f0, A1_bar = 1.0f0)
    st_nan_a1.A1_bar = NaN32
    @test isnan(coadjoint_maxwell_invariants(st_nan_a1).energy_kinetic_x)

    st_nan_u = CoadjointMaxwellState(
        sb_kx, C_pw, Float32[1.0f0], Float32[0.0f0], Float32[1.0f0],
        UnitRange{Int}[1:1], zeros(Float32, 8), zeros(Float32, 8);
        q = 1.0f0, A1_bar = 1.0f0)
    st_nan_u.U[1, 1] = NaN32
    @test isnan(coadjoint_maxwell_invariants(st_nan_u).energy_kinetic_x)
    @test any(isnan, coadjoint_maxwell_fields(st_nan_u).n)

    st_nan_lam = CoadjointMaxwellState(
        sb_kx, zeros(ComplexF32, 8, 1), Float32[1.0f0], Float32[0.0f0], Float32[1.0f0],
        UnitRange{Int}[1:1], zeros(Float32, 8), zeros(Float32, 8);
        q = 1.0f0, A1_bar = 0.0f0)
    st_nan_lam.Λ[1] = NaN32
    @test isnan(coadjoint_maxwell_invariants(st_nan_lam).energy_kinetic_x)

    # Pre-scaled B1T_s and per-column c_col keep energy_kinetic_x and momentum_x finite
    # whenever hbar * C / hx is representable (even when B1 * C overflows or underflows)
    sb_tiny36 = CoadjointSplineBasis((0.0f0, 1.0f-36), 4, 1; hbar = 1.0f-36)
    C_u36 = VlasovMethods._canonical_unit_orbital(sb_tiny36)
    st_u36 = CoadjointMaxwellState(
        sb_tiny36, C_u36, Float32[1.0f0], Float32[0.0f0], Float32[1.0f0],
        UnitRange{Int}[1:1], zeros(Float32, 4), zeros(Float32, 4);
        q = 1.0f0, A1_bar = 0.0f0)
    inv_u36 = coadjoint_maxwell_invariants(st_u36)
    C_u36_64 = Matrix{ComplexF64}(C_u36)
    K_u36_64 = Matrix{Float64}(sb_tiny36.K)
    ekx_u36_ref = Float32(0.5 * real(dot(Float64(sb_tiny36.hbar) * C_u36_64[:, 1],
        K_u36_64 * (Float64(sb_tiny36.hbar) * C_u36_64[:, 1]))))
    @test isfinite(inv_u36.energy_kinetic_x) &&
          isapprox(inv_u36.energy_kinetic_x, ekx_u36_ref; rtol = 256 * e32)
    @test isfinite(inv_u36.momentum_x) && inv_u36.momentum_x == 0.0f0

    C_100 = reshape(ComplexF32[100.0f0, -100.0f0, 0.0f0, 0.0f0], 4, 1)
    st_100 = CoadjointMaxwellState(
        sb_tiny36, C_100, Float32[1.0f0], Float32[0.0f0], Float32[1.0f0],
        UnitRange{Int}[1:1], zeros(Float32, 4), zeros(Float32, 4);
        q = 1.0f0, A1_bar = 0.0f0)
    inv_100 = coadjoint_maxwell_invariants(st_100)
    C_100_64 = Matrix{ComplexF64}(C_100)
    ekx_100_ref = Float32(0.5 * real(dot(Float64(sb_tiny36.hbar) * C_100_64[:, 1],
        K_u36_64 * (Float64(sb_tiny36.hbar) * C_100_64[:, 1]))))
    @test isfinite(inv_100.energy_kinetic_x) &&
          isapprox(inv_100.energy_kinetic_x, ekx_100_ref; rtol = 256 * e32)
    @test isfinite(inv_100.momentum_x) && inv_100.momentum_x == 0.0f0

    st_pinf = CoadjointMaxwellState(
        sb_tiny20, reshape(ComplexF32[1.0f20, 0.0f0, 0.0f0, 0.0f0], 4, 1), Float32[1.0f0],
        Float32[0.0f0], Float32[1.0f0], UnitRange{Int}[1:1],
        zeros(Float32, 4), zeros(Float32, 4); q = 1.0f0, A1_bar = 0.0f0)
    inv_pinf = coadjoint_maxwell_invariants(st_pinf)
    C_pinf_64 = Matrix{ComplexF64}(st_pinf.U)
    K_pinf_64 = Matrix{Float64}(sb_tiny20.K)
    ekx_pinf_ref = Float32(0.5 * real(dot(Float64(sb_tiny20.hbar) * C_pinf_64[:, 1],
        K_pinf_64 * (Float64(sb_tiny20.hbar) * C_pinf_64[:, 1]))))
    @test isfinite(inv_pinf.energy_kinetic_x) &&
          isapprox(inv_pinf.energy_kinetic_x, ekx_pinf_ref; rtol = 256 * e32)
    @test isfinite(inv_pinf.momentum_x) && inv_pinf.momentum_x == 0.0f0

    st_lam0_pinf = CoadjointMaxwellState(
        sb_tiny20, reshape(ComplexF32[1.0f20, 0.0f0, 0.0f0, 0.0f0], 4, 1), Float32[0.0f0],
        Float32[0.0f0], Float32[1.0f0], UnitRange{Int}[1:1],
        zeros(Float32, 4), zeros(Float32, 4); q = 1.0f0, A1_bar = 0.0f0)
    inv_lam0_pinf = coadjoint_maxwell_invariants(st_lam0_pinf)
    @test inv_lam0_pinf.energy_kinetic_x == 0.0f0
    @test inv_lam0_pinf.momentum_x == 0.0f0

    sb_hugeL = CoadjointSplineBasis((0.0f0, 1.0f36), 4, 1; hbar = 1.0f36)
    C_hugeL = reshape(ComplexF32[1.0f-20, -1.0f-20, 0.0f0, 0.0f0], 4, 1)
    st_hugeL_tinyC = CoadjointMaxwellState(
        sb_hugeL, C_hugeL, Float32[1.0f0], Float32[0.0f0], Float32[1.0f0],
        UnitRange{Int}[1:1], zeros(Float32, 4), zeros(Float32, 4);
        q = 1.0f0, A1_bar = 0.0f0)
    inv_hugeL = coadjoint_maxwell_invariants(st_hugeL_tinyC)
    C_hugeL_64 = Matrix{ComplexF64}(C_hugeL)
    K_hugeL_64 = Matrix{Float64}(sb_hugeL.K)
    ekx_hugeL_ref = Float32(0.5 * real(dot(Float64(sb_hugeL.hbar) * C_hugeL_64[:, 1],
        K_hugeL_64 * (Float64(sb_hugeL.hbar) * C_hugeL_64[:, 1]))))
    @test isfinite(inv_hugeL.energy_kinetic_x) &&
          isapprox(inv_hugeL.energy_kinetic_x, ekx_hugeL_ref; rtol = 256 * e32)
    @test isfinite(inv_hugeL.momentum_x) && inv_hugeL.momentum_x == 0.0f0

    # Per-column c_col scaling avoids B1T_s * C overflow at C ~ 3f38
    sb_c38 = CoadjointSplineBasis((0.0f0, 4.0f0), 4, 1; hbar = 1.0f-20)
    C_c38 = reshape(ComplexF32[3.0f38, -3.0f38, 0.0f0, 0.0f0], 4, 1)
    st_c38 = CoadjointMaxwellState(
        sb_c38, C_c38, Float32[1.0f-38], Float32[0.0f0], Float32[1.0f0],
        UnitRange{Int}[1:1], zeros(Float32, 4), zeros(Float32, 4);
        q = 1.0f0, A1_bar = 0.0f0)
    inv_c38 = coadjoint_maxwell_invariants(st_c38)
    C_c38_64 = Matrix{ComplexF64}(C_c38)
    K_c38_64 = Matrix{Float64}(sb_c38.K)
    ekx_c38_ref = Float32(0.5 * Float64(1.0f-38) *
                          real(dot(Float64(sb_c38.hbar) * C_c38_64[:, 1],
                              K_c38_64 * (Float64(sb_c38.hbar) * C_c38_64[:, 1]))))
    @test isfinite(inv_c38.energy_kinetic_x) &&
          isapprox(inv_c38.energy_kinetic_x, ekx_c38_ref; rtol = 256 * e32)

    # Genuine (hbar / hx) * C overflow produces +Inf32 (not NaN32) and finite zero momentum_x
    st_ovf_c = CoadjointMaxwellState(
        sb_kx, 1.0f20 .* C_kx, Float32[1.0f0], Float32[0.0f0], Float32[1.0f0],
        UnitRange{Int}[1:1], zeros(Float32, 8), zeros(Float32, 8);
        q = 1.0f0, A1_bar = 0.0f0)
    inv_ovf_c = coadjoint_maxwell_invariants(st_ovf_c)
    @test !isnan(inv_ovf_c.energy_kinetic_x) && isinf(inv_ovf_c.energy_kinetic_x) &&
          inv_ovf_c.energy_kinetic_x > 0.0f0
    @test inv_ovf_c.momentum_x == 0.0f0

    # Higher-degree subnormal orbital: scaled ψ_col = B0T * c_col avoids Ψ_q underflow
    sb_d7 = CoadjointSplineBasis((0.0f0, 1.0f-20), 8, 7; hbar = 1.0f-20)
    C_d7 = zeros(ComplexF32, 8, 1)
    C_d7[1, 1] = nextfloat(0.0f0)
    st_d7 = CoadjointMaxwellState(
        sb_d7, C_d7, Float32[1.0f0], Float32[0.0f0], Float32[1.0f0],
        UnitRange{Int}[1:1], zeros(Float32, 8), zeros(Float32, 8);
        q = 1.0f0, A1_bar = 0.0f0)
    inv_d7 = coadjoint_maxwell_invariants(st_d7)
    @test inv_d7.energy_kinetic_x == 0.0f0
    @test inv_d7.momentum_x == 0.0f0

    sb_d7_a1 = CoadjointSplineBasis((0.0f0, 1.0f-15), 8, 7; hbar = 1.0f5)
    B0_d7_64 = Matrix{Float64}(sb_d7_a1.B0T)
    B1_d7_64 = Matrix{Float64}(basis_values(sb_d7_a1.quadrature, 1))
    Ψ_d7_64 = B0_d7_64 * Matrix{ComplexF64}(C_d7)
    Ψp_d7_64 = transpose(B1_d7_64) * Matrix{ComplexF64}(C_d7)
    wq_d7_64 = Float64.(sb_d7_a1.wq)
    for a1_d7 in (0.0f0, 1.0f38)
        st_d7_a1 = CoadjointMaxwellState(
            sb_d7_a1, C_d7, Float32[1.0f38], Float32[0.0f0], Float32[1.0f0],
            UnitRange{Int}[1:1], zeros(Float32, 8), zeros(Float32, 8);
            q = 1.0f0, A1_bar = a1_d7)
        inv_d7_a1 = coadjoint_maxwell_invariants(st_d7_a1)
        z_d7_64 = (-im * Float64(sb_d7_a1.hbar)) .* Ψp_d7_64[:, 1] .-
                  Float64(a1_d7) .* Ψ_d7_64[:, 1]
        ekx_d7_ref = Float32(0.5 * Float64(1.0f38) * sum(wq_d7_64 .* abs2.(z_d7_64)))
        pkx_d7_ref = Float32(Float64(1.0f38) *
                             sum(wq_d7_64 .* real.(conj.(Ψ_d7_64[:, 1]) .* z_d7_64)))
        @test inv_d7_a1.energy_kinetic_x isa Float32 &&
              isfinite(inv_d7_a1.energy_kinetic_x) &&
              isapprox(inv_d7_a1.energy_kinetic_x, ekx_d7_ref; rtol = 64 * e32)
        if iszero(a1_d7)
            @test inv_d7_a1.momentum_x === 0.0f0
        else
            @test inv_d7_a1.momentum_x isa Float32 && isfinite(inv_d7_a1.momentum_x) &&
                  isapprox(inv_d7_a1.momentum_x, pkx_d7_ref; rtol = 64 * e32)
        end
    end

    # floatmax(Float32) and prevfloat(floatmax(Float32)) orbitals across degrees p ∈ (1, 3, 5, 7)
    for c_val in (prevfloat(floatmax(Float32)), floatmax(Float32))
        C_fm32 = fill(ComplexF32(c_val), 8, 1)
        for p_fm in (1, 3, 5, 7)
            sb_fm = CoadjointSplineBasis((0.0f0, 4.0f0), 8, p_fm; hbar = 1.0f0)
            st_fm = CoadjointMaxwellState(
                sb_fm, C_fm32, Float32[0.0f0], Float32[0.0f0], Float32[1.0f0],
                UnitRange{Int}[1:1], zeros(Float32, 8), zeros(Float32, 8);
                q = 1.0f0, A1_bar = 1.0f0)
            inv_fm = coadjoint_maxwell_invariants(st_fm)
            @test inv_fm.energy_kinetic_x === 0.0f0 && inv_fm.momentum_x === 0.0f0
        end
    end
    sb_fm32_nz = CoadjointSplineBasis((0.0f0, 4.0f0), 8, 3; hbar = 1.0f-25)
    st_fm32_nz = CoadjointMaxwellState(
        sb_fm32_nz, fill(ComplexF32(floatmax(Float32)), 8, 1), Float32[1.0f-38],
        Float32[0.0f0], Float32[1.0f0], UnitRange{Int}[1:1],
        zeros(Float32, 8), zeros(Float32, 8); q = 1.0f0, A1_bar = 1.0f-15)
    inv_fm32_nz = coadjoint_maxwell_invariants(st_fm32_nz)
    ekx_fm32_ref = Float32(0.5 * Float64(1.0f-38) * 4.0 *
                           (Float64(1.0f-15) * Float64(floatmax(Float32)))^2)
    pkx_fm32_ref = Float32(-Float64(1.0f-15) * Float64(1.0f-38) * 4.0 *
                           Float64(floatmax(Float32))^2)
    @test inv_fm32_nz.energy_kinetic_x isa Float32 &&
          isfinite(inv_fm32_nz.energy_kinetic_x) &&
          isapprox(inv_fm32_nz.energy_kinetic_x, ekx_fm32_ref; rtol = 64 * e32)
    @test inv_fm32_nz.momentum_x isa Float32 && isfinite(inv_fm32_nz.momentum_x) &&
          isapprox(inv_fm32_nz.momentum_x, pkx_fm32_ref; rtol = 64 * e32)

    # 4. Zero guards (c_max == 0, p_max == 0, A1_bar == 0)
    for a1_z in (0.0f0, 1.0f0)
        st_zero_c = CoadjointMaxwellState(
            sb_kx, zeros(ComplexF32, 8, 1), Float32[1.0f0], Float32[0.0f0], Float32[1.0f0],
            UnitRange{Int}[1:1], zeros(Float32, 8), zeros(Float32, 8);
            q = 1.0f0, A1_bar = a1_z)
        inv_zero_c = coadjoint_maxwell_invariants(st_zero_c)
        @test inv_zero_c.energy_kinetic_x == 0.0f0
        @test inv_zero_c.momentum_x == 0.0f0
    end

    # Degree-1 constant spline has p_max == 0 with ψ_max > 0
    sb_d1 = CoadjointSplineBasis((0.0f0, 4.0f0), 4, 1; hbar = 0.5f0)
    st_const_d1 = CoadjointMaxwellState(
        sb_d1, fill(ComplexF32(0.5f0), 4, 1), Float32[1.0f0], Float32[0.0f0], Float32[1.0f0],
        UnitRange{Int}[1:1], zeros(Float32, 4), zeros(Float32, 4);
        q = 1.0f0, A1_bar = 1.5f0)
    inv_const_d1 = coadjoint_maxwell_invariants(st_const_d1)
    @test isapprox(inv_const_d1.energy_kinetic_x, 0.5f0 * 1.5f0^2; rtol = 128 * e32)
    @test isapprox(inv_const_d1.momentum_x, -1.5f0; rtol = 128 * e32)

    # 5. e_hx shift on wq_s and B1T_s (tiny L and huge L)
    st_tiny36 = CoadjointMaxwellState(
        sb_tiny36, fill(ComplexF32(1.0f0), 4, 1), Float32[1.0f0], Float32[0.0f0], Float32[1.0f0],
        UnitRange{Int}[1:1], zeros(Float32, 4), zeros(Float32, 4);
        q = 1.0f0, A1_bar = 1.0f0)
    inv_tiny36 = coadjoint_maxwell_invariants(st_tiny36)
    @test isfinite(inv_tiny36.energy_kinetic_x) &&
          isapprox(inv_tiny36.energy_kinetic_x, 5.0f-37; rtol = 256 * e32)

    sb_big37 = CoadjointSplineBasis((0.0f0, 5.0f37), 4, 1; hbar = 1.0f36)
    st_big37 = CoadjointMaxwellState(
        sb_big37, fill(ComplexF32(1.0f0), 4, 1), Float32[1.0f-20], Float32[0.0f0], Float32[1.0f0],
        UnitRange{Int}[1:1], zeros(Float32, 4), zeros(Float32, 4);
        q = 1.99f0, A1_bar = 1.99f0)
    inv_big37 = coadjoint_maxwell_invariants(st_big37)
    e_big37_ref = Float32(0.5 * 1.0e-20 * 5.0e37 * (1.99 * 1.99)^2)
    @test isfinite(inv_big37.energy_kinetic_x) &&
          isapprox(inv_big37.energy_kinetic_x, e_big37_ref; rtol = 256 * e32)

    # Small orbital variation on huge L needs e_hx scaling on B1T_s to avoid subnormal loss
    sb_big37_d = CoadjointSplineBasis((0.0f0, 5.0f37), 4, 1; hbar = 5.0f37)
    C_big37_d = reshape(ComplexF32[1.0f0, 1.0f0, 1.0f0, 1.0f0 - 1.0f-5], 4, 1)
    st_big37_d = CoadjointMaxwellState(
        sb_big37_d, C_big37_d, Float32[1.0f-20], Float32[0.0f0], Float32[1.0f0],
        UnitRange{Int}[1:1], zeros(Float32, 4), zeros(Float32, 4);
        q = 1.0f0, A1_bar = 0.0f0)
    inv_big37_d = coadjoint_maxwell_invariants(st_big37_d)
    B1_b37_64 = Matrix{Float64}(basis_values(sb_big37_d.quadrature, 1))
    Ψp_b37_64 = transpose(B1_b37_64) * Matrix{ComplexF64}(C_big37_d)
    e_b37_d_ref = Float32(0.5 * Float64(1.0f-20) *
                          sum(Float64.(sb_big37_d.wq) .*
                              abs2.(Float64(sb_big37_d.hbar) .* Ψp_b37_64[:, 1])))
    @test isfinite(inv_big37_d.energy_kinetic_x) &&
          isapprox(inv_big37_d.energy_kinetic_x, e_b37_d_ref; rtol = 64 * e32)

    # Float64 extreme-scale companions
    e64 = eps(Float64)
    fb64_16 = CoadjointFourierBasis((0.0, 4π), 16; hbar = 0.5)
    st64_a2_const = CoadjointMaxwellState(
        fb64_16, fill(ComplexF64(0.25), 16, 1), Float64[1.0],
        Float64[0.0], Float64[1.0], UnitRange{Int}[1:1],
        fill(1.0e307, 16), zeros(Float64, 16))
    @test coadjoint_maxwell_fields(st64_a2_const).B3 == zeros(Float64, 16)
    @test coadjoint_maxwell_invariants(st64_a2_const).energy_B3 == 0.0
    fb64_nyq_bigq = CoadjointFourierBasis((0.0, 4.0), 4; hbar = 1.0)
    U_nyq64 = reshape(ComplexF64[inv(sqrt(2.0)), 0.0, inv(sqrt(2.0)), 0.0], 4, 1)
    st64_nyq_bigq = CoadjointMaxwellState(
        fb64_nyq_bigq, U_nyq64, Float64[1.0], Float64[0.0], Float64[1.0],
        UnitRange{Int}[1:1], Float64[1.0e-307, -1.0e-307, 1.0e-307, -1.0e-307],
        zeros(Float64, 4); q = 3.0e307)
    inv64_nyq_bigq = coadjoint_maxwell_invariants(st64_nyq_bigq)
    @test inv64_nyq_bigq.momentum_y_physical isa Float64 &&
          isfinite(inv64_nyq_bigq.momentum_y_physical) &&
          abs(inv64_nyq_bigq.momentum_y_physical) ≤ 16 * e64 * 3.0
    @test isapprox(
        VlasovMethods._scaled_sum_abs2(1.0e-312, ComplexF64[ComplexF64(1.3e308, 1.3e308)]),
        Float64(2 * big(1.3e308)^2 * big(1.0e-312)); rtol = 64 * e64)
    sb64_kx = CoadjointSplineBasis((0.0, 4π), 8, 3; hbar = 0.5)
    C64_kx = VlasovMethods._canonical_unit_orbital(sb64_kx)
    st64_ovf = CoadjointMaxwellState(
        sb64_kx, C64_kx, Float64[1.0e160], Float64[0.0], Float64[1.0],
        UnitRange{Int}[1:1], zeros(Float64, 8), zeros(Float64, 8);
        q = 1.0, A1_bar = 1.0e160)
    ekx64_ovf = coadjoint_maxwell_invariants(st64_ovf).energy_kinetic_x
    @test !isnan(ekx64_ovf) && isinf(ekx64_ovf) && ekx64_ovf > 0.0

    sb64_j2 = CoadjointSplineBasis((0.0, 4.0), 4, 1; hbar = 1.0)
    st64_j2 = CoadjointMaxwellState(
        sb64_j2, fill(ComplexF64(1.0), 4, 1), Float64[1.0e307],
        Float64[10.0], Float64[1.0], UnitRange{Int}[1:1],
        zeros(Float64, 4), zeros(Float64, 4); q = 1.0e-200)
    f64_j2 = coadjoint_maxwell_fields(st64_j2)
    @test eltype(f64_j2.J2) === Float64 &&
          all(x -> isfinite(x) && isapprox(x, 1.0e108; rtol = 256 * e64), f64_j2.J2)

    fb64_1000 = CoadjointFourierBasis((0.0, 1.0e-304), 1000; hbar = 1.0e-306)
    k1_64_1000 = fb64_1000.k[2]
    A2_64_1000 = Float64[1.0e-304 * sin(k1_64_1000 * xj) for xj in fb64_1000.x]
    st64_1000 = CoadjointMaxwellState(
        fb64_1000, fill(ComplexF64(inv(sqrt(1000.0))), 1000, 1), Float64[1.0],
        Float64[0.0], Float64[1.0], UnitRange{Int}[1:1],
        A2_64_1000, zeros(Float64, 1000))
    inv64_1000 = coadjoint_maxwell_invariants(st64_1000)
    e64_1000_ref = Float64(big(fb64_1000.L) * big(1.0e-304)^2 * big(k1_64_1000)^2 / 4)
    @test inv64_1000.energy_B3 isa Float64 && isfinite(inv64_1000.energy_B3) &&
          isapprox(inv64_1000.energy_B3, e64_1000_ref; rtol = 16 * e64)

    sb64_d7 = CoadjointSplineBasis((0.0, 1.0e-200), 8, 7; hbar = 1.0e-200)
    C64_d7 = zeros(ComplexF64, 8, 1)
    C64_d7[1, 1] = nextfloat(0.0)
    st64_d7 = CoadjointMaxwellState(
        sb64_d7, C64_d7, Float64[1.0], Float64[0.0], Float64[1.0],
        UnitRange{Int}[1:1], zeros(Float64, 8), zeros(Float64, 8);
        q = 1.0, A1_bar = 0.0)
    inv64_d7 = coadjoint_maxwell_invariants(st64_d7)
    @test inv64_d7.energy_kinetic_x === 0.0 && inv64_d7.momentum_x === 0.0

    sb64_d7_a1 = CoadjointSplineBasis((0.0, 1.0e-100), 8, 7; hbar = 1.0e100)
    B0_64_bf = Matrix{BigFloat}(sb64_d7_a1.B0T)
    B1_64_bf = Matrix{BigFloat}(basis_values(sb64_d7_a1.quadrature, 1))
    Ψ_64_bf = B0_64_bf * Matrix{Complex{BigFloat}}(C64_d7)
    Ψp_64_bf = transpose(B1_64_bf) * Matrix{Complex{BigFloat}}(C64_d7)
    wq_64_bf = BigFloat.(sb64_d7_a1.wq)
    for a1_64 in (0.0, 1.0e300)
        st64_d7_a1 = CoadjointMaxwellState(
            sb64_d7_a1, C64_d7, Float64[1.0e200], Float64[0.0], Float64[1.0],
            UnitRange{Int}[1:1], zeros(Float64, 8), zeros(Float64, 8);
            q = 1.0, A1_bar = a1_64)
        inv64_d7_a1 = coadjoint_maxwell_invariants(st64_d7_a1)
        z_64_bf = (-im * BigFloat(sb64_d7_a1.hbar)) .* Ψp_64_bf[:, 1] .-
                  BigFloat(a1_64) .* Ψ_64_bf[:, 1]
        ekx64_d7_ref = Float64(big(0.5) * big(1.0e200) * sum(wq_64_bf .* abs2.(z_64_bf)))
        pkx64_d7_ref = Float64(big(1.0e200) *
                               sum(wq_64_bf .* real.(conj.(Ψ_64_bf[:, 1]) .* z_64_bf)))
        @test inv64_d7_a1.energy_kinetic_x isa Float64 &&
              isfinite(inv64_d7_a1.energy_kinetic_x) &&
              isapprox(inv64_d7_a1.energy_kinetic_x, ekx64_d7_ref; rtol = 64 * e64)
        if iszero(a1_64)
            @test inv64_d7_a1.momentum_x === 0.0
        else
            @test inv64_d7_a1.momentum_x isa Float64 && isfinite(inv64_d7_a1.momentum_x) &&
                  isapprox(inv64_d7_a1.momentum_x, pkx64_d7_ref; rtol = 64 * e64)
        end
    end

    C_fm64 = fill(ComplexF64(floatmax(Float64)), 8, 1)
    for p_fm in (1, 3, 5, 7)
        sb_fm64 = CoadjointSplineBasis((0.0, 4.0), 8, p_fm; hbar = 1.0)
        st_fm64 = CoadjointMaxwellState(
            sb_fm64, C_fm64, Float64[0.0], Float64[0.0], Float64[1.0],
            UnitRange{Int}[1:1], zeros(Float64, 8), zeros(Float64, 8);
            q = 1.0, A1_bar = 1.0)
        inv_fm64 = coadjoint_maxwell_invariants(st_fm64)
        @test inv_fm64.energy_kinetic_x === 0.0 && inv_fm64.momentum_x === 0.0
    end
    sb_fm64_nz = CoadjointSplineBasis((0.0, 4.0), 8, 3; hbar = 1.0e-200)
    st_fm64_nz = CoadjointMaxwellState(
        sb_fm64_nz, C_fm64, Float64[1.0e-300], Float64[0.0], Float64[1.0],
        UnitRange{Int}[1:1], zeros(Float64, 8), zeros(Float64, 8);
        q = 1.0, A1_bar = 1.0e-150)
    inv_fm64_nz = coadjoint_maxwell_invariants(st_fm64_nz)
    ekx_fm64_ref = Float64(big(0.5) * big(1.0e-300) * big(4.0) *
                           (big(1.0e-150) * big(floatmax(Float64)))^2)
    pkx_fm64_ref = Float64(-big(1.0e-150) * big(1.0e-300) * big(4.0) *
                           big(floatmax(Float64))^2)
    @test inv_fm64_nz.energy_kinetic_x isa Float64 &&
          isfinite(inv_fm64_nz.energy_kinetic_x) &&
          isapprox(inv_fm64_nz.energy_kinetic_x, ekx_fm64_ref; rtol = 64 * e64)
    @test inv_fm64_nz.momentum_x isa Float64 && isfinite(inv_fm64_nz.momentum_x) &&
          isapprox(inv_fm64_nz.momentum_x, pkx_fm64_ref; rtol = 64 * e64)
end
