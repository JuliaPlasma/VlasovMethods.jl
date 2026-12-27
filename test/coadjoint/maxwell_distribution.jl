using LinearAlgebra
using SparseArrays
using Test
using VlasovMethods

include("../helpers/losses.jl")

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

        # The array fields are const: rebinding throws, in-place writes work
        rebuild() = CoadjointMaxwellState(b, st_def.U, st_def.Λ, st_def.p2_nodes,
            st_def.p2_weights, st_def.slice_ranges, st_def.A2, st_def.E2)
        inv_ref = coadjoint_maxwell_invariants(st_def)
        st_same = rebuild()
        @test_throws r"^setfield!: const field \.U of type" (st_same.U = copy(st_def.U))
        @test_throws r"^setfield!: const field \.Λ of type" (st_same.Λ = copy(st_def.Λ))
        @test_throws r"^setfield!: const field \.A2 of type" (st_same.A2 = copy(st_def.A2))
        @test_throws r"^setfield!: const field \.E2 of type" (st_same.E2 = copy(st_def.E2))
        st_same.U .= st_same.U
        st_same.Λ .= st_same.Λ
        st_same.A2 .= st_same.A2
        st_same.E2 .= st_same.E2
        @test coadjoint_maxwell_invariants(st_same) == inv_ref
        @test coadjoint_maxwell_fields(st_same) == coadjoint_maxwell_fields(st_def)

        # A resized vector field throws
        bad_resizes = (
            (st -> resize!(st.Λ, R_tot - 1), "st\\.Λ has length"),
            (st -> resize!(st.A2, N - 1), "st\\.A2 has length"),
            (st -> push!(st.E2, zero(T)), "st\\.E2 has length"))
        for (resize, phrase) in bad_resizes
            st_bad = rebuild()
            resize(st_bad)
            @test_throws Regex("^DimensionMismatch: coadjoint_maxwell_fields: $phrase") coadjoint_maxwell_fields(st_bad)
            @test_throws Regex("^DimensionMismatch: coadjoint_maxwell_invariants: $phrase") coadjoint_maxwell_invariants(st_bad)
        end
    end

    # Unsupported basis (CoadjointSineBasis) throws ArgumentError in both constructors
    sb_sine = CoadjointSineBasis((zero(T), one(T)), 4; hbar = T(0.1))
    U_sine = zeros(Complex{T}, 4, 1)
    U_sine[1, 1] = one(Complex{T})
    @test_throws r"^ArgumentError: CoadjointMaxwellState supports CoadjointFourierBasis and CoadjointSplineBasis" CoadjointMaxwellState(
        sb_sine, U_sine, T[1.0], T[0.0], T[1.0], [1:1], zeros(T, 4), zeros(T, 4))
    @test_throws r"^ArgumentError: CoadjointMaxwellState supports CoadjointFourierBasis and CoadjointSplineBasis" CoadjointMaxwellState(
        sb_sine, (x, v1, v2) -> one(T), (-one(T), one(T)), 2, zeros(T, 4), zeros(T, 4))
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
            # f0 takes v1 = p1 - q A1_bar, so f0(x, v1 + q A1_bar, v2) gives both states the same
            # orbitals. The sum rounds away from the node p1 of the lattice, which the truncation
            # to 4 orbitals amplifies, so it is set to the nearest node.
            node(p) = argmin(v -> abs(v - p), b.v)
            st_shift_kw = CoadjointMaxwellState(
                b, (x, v1, v2) -> f0(x, node(v1 + T(1.4) * A1_kw), v2), (-P2, P2), 8,
                A2_fn, E2_fn; q = T(1.4), A1_bar = A1_kw, E1_bar = E1_kw, rmax = 4)
            @test st_shift_kw.U == st_base_kw.U && st_shift_kw.Λ == st_base_kw.Λ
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

@testset "f0 takes the kinetic velocity, $T" for T in (Float64, Float32)
    dom = (zero(T), T(4π))
    zero_fn(x) = zero(T)
    maxwellian(v1, v2) = exp(-(v1^2 + v2^2) / 2) / T(2π)
    f0(x, v1, v2) = (1 + T(0.1) * cos(x / 2)) * maxwellian(v1, v2)
    bases = (CoadjointFourierBasis(dom, 32; hbar = T(0.75)),
        CoadjointSplineBasis(dom, 32, 3; hbar = T(0.75)))
    for b in bases
        state(f, q, A1; A2 = zero_fn, Np2 = 12) = CoadjointMaxwellState(
            b, f, (T(-6), T(6)), Np2, A2, zero_fn; q, A1_bar = A1)
        moments(st) = (i = coadjoint_maxwell_invariants(st);
            (i.momentum_x / i.mass, i.energy_kinetic_x / i.mass))

        # A Maxwellian at rest stays at rest, with 1/2 per mass along x, for every A1_bar. The
        # tolerance is the quadrature error of the spline basis.
        for (q, A1) in ((-one(T), zero(T)), (-one(T), one(T)), (T(1.4), T(0.37)))
            u, e = moments(state(f0, q, A1))
            @test abs(u) < 2e-3
            @test abs(e - 0.5) < 2e-3
        end
        # Control: f0 at the canonical p1 is a beam of velocity -q A1_bar.
        u, e = moments(state((x, v1, v2) -> f0(x, v1 - 1, v2), -one(T), one(T)))
        @test abs(u - 1) < 2e-3
        @test abs(e - 1) < 2e-3

        # Refusals, clipping and the zero state, with a uniform and with a non-uniform potential
        for A2 in (zero_fn, x -> T(0.3) * sin(x / 2))
            build(f; q = -one(T), A1 = one(T)) = state(f, q, A1; A2, Np2 = 2)
            @test_throws r"^ArgumentError: CoadjointMaxwellState: f0 returned non-finite" build(
                (x, v1, v2) -> v1 > 1 ? T(NaN) : f0(x, v1, v2))
            @test_throws r"^ArgumentError: CoadjointMaxwellState: kinetic velocity .* overflowed in" build(
                f0; q = sqrt(floatmax(T)), A1 = 2 * sqrt(floatmax(T)))
            clipped = build((x, v1, v2) -> v1 > 0 ? f0(x, v1, v2) : -one(T))
            reference = build((x, v1, v2) -> v1 > 0 ? f0(x, v1, v2) : zero(T))
            @test clipped.U == reference.U && clipped.Λ == reference.Λ
            @test sum(clipped.Λ) > 0
            empty = build((x, v1, v2) -> zero(T))
            @test empty.Λ == zeros(T, 2) && empty.slice_ranges == [1:1, 2:2]
        end
        @test_throws r"^ArgumentError: CoadjointMaxwellState: kinetic velocity .* overflowed in" state(
            f0, sqrt(floatmax(T)), zero(T); A2 = x -> 2 * sqrt(floatmax(T)))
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
                        :momentum_y_canonical, :momentum_y_physical,
                        :max_orthonormality_error)
                    for iv in values(invs)
                        @test typeof(iv) === T
                    end

                    # Exact energy additivity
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
    # The Nyquist mode carries the full weight k_N² = π² in the energies:
    # energy_B3 = k_N² hx ∑ A2² / 2 = 2π² (π² with half the weight), and
    # energy_E1 = hx ∑ (n - n̄)² / (2 k_N²) = 1 / (8π²) with n - n̄ = ±1/4
    @test isapprox(inv_nyq.energy_B3, 2 * T(π)^2; rtol = 16 * e)
    @test isapprox(inv_nyq.energy_E1, inv(8 * T(π)^2); rtol = 16 * e)
    @test inv_nyq.momentum_y_canonical === zero(T)
    @test inv_nyq.momentum_y_physical isa T
    @test abs(inv_nyq.momentum_y_physical) ≤ 8 * e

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

@testset "Purity Casimir continuum 3D L² integral, $T" for T in (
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
end

@testset "Zero and constant states, and NaN propagation" begin
    e32 = eps(Float32)

    # Zero A2 gives zero B3 and energy_B3; zero weight gives zero J2
    fb16 = CoadjointFourierBasis((0.0f0, Float32(4π)), 16; hbar = 0.5f0)
    st_a2_zero = CoadjointMaxwellState(
        fb16, fill(ComplexF32(0.25f0), 16, 1), Float32[1.0f0], Float32[0.0f0],
        Float32[1.0f0], UnitRange{Int}[1:1], zeros(Float32, 16), zeros(Float32, 16))
    @test coadjoint_maxwell_fields(st_a2_zero).B3 == zeros(Float32, 16)
    @test coadjoint_maxwell_invariants(st_a2_zero).energy_B3 == 0.0f0
    sb4 = CoadjointSplineBasis((0.0f0, 4.0f0), 4, 1; hbar = 1.0f0)
    st_lam_zero = CoadjointMaxwellState(
        sb4, fill(ComplexF32(1.0f0), 4, 1), Float32[0.0f0], Float32[10.0f0],
        Float32[1.0f0], UnitRange{Int}[1:1], zeros(Float32, 4), zeros(Float32, 4); q = 1.0f0)
    @test coadjoint_maxwell_fields(st_lam_zero).J2 == zeros(Float32, 4)

    # Zero orbital gives zero longitudinal kinetic energy and momentum
    sb8 = CoadjointSplineBasis((0.0f0, Float32(4π)), 8, 3; hbar = 0.5f0)
    for a1 in (0.0f0, 1.0f0)
        st_zero_c = CoadjointMaxwellState(
            sb8, zeros(ComplexF32, 8, 1), Float32[1.0f0], Float32[0.0f0], Float32[1.0f0],
            UnitRange{Int}[1:1], zeros(Float32, 8), zeros(Float32, 8);
            q = 1.0f0, A1_bar = a1)
        inv_zero_c = coadjoint_maxwell_invariants(st_zero_c)
        @test inv_zero_c.energy_kinetic_x == 0.0f0
        @test inv_zero_c.momentum_x == 0.0f0
    end

    # Degree-1 constant spline: only the -q A1_bar shift contributes
    sb_d1 = CoadjointSplineBasis((0.0f0, 4.0f0), 4, 1; hbar = 0.5f0)
    st_const_d1 = CoadjointMaxwellState(
        sb_d1, fill(ComplexF32(0.5f0), 4, 1), Float32[1.0f0], Float32[0.0f0], Float32[1.0f0],
        UnitRange{Int}[1:1], zeros(Float32, 4), zeros(Float32, 4);
        q = 1.0f0, A1_bar = 1.5f0)
    inv_const_d1 = coadjoint_maxwell_invariants(st_const_d1)
    @test isapprox(inv_const_d1.energy_kinetic_x, 0.5f0 * 1.5f0^2; rtol = 128 * e32)
    @test isapprox(inv_const_d1.momentum_x, -1.5f0; rtol = 128 * e32)

    # NaN entries propagate
    sb = CoadjointSplineBasis((0.0f0, Float32(4π)), 8, 3; hbar = 0.5f0)
    C_pw = _project_maxwell_spline_orbital(sb, x -> cis(sb.k[2] * x))
    new_spline() = CoadjointMaxwellState(
        sb, C_pw, Float32[1.0f0], Float32[0.0f0], Float32[1.0f0], UnitRange{Int}[1:1],
        zeros(Float32, 8), zeros(Float32, 8); q = 1.0f0, A1_bar = 1.0f0)
    st_a1 = new_spline()
    st_a1.A1_bar = NaN32
    @test isnan(coadjoint_maxwell_invariants(st_a1).energy_kinetic_x)
    st_u = new_spline()
    st_u.U[1, 1] = NaN32
    @test isnan(coadjoint_maxwell_invariants(st_u).energy_kinetic_x)
    @test any(isnan, coadjoint_maxwell_fields(st_u).n)
    st_lam = new_spline()
    st_lam.Λ[1] = NaN32
    @test isnan(coadjoint_maxwell_invariants(st_lam).energy_kinetic_x)
    @test all(isnan, coadjoint_maxwell_fields(st_lam).J2)

    fb = CoadjointFourierBasis((0.0f0, Float32(4π)), 16; hbar = 0.5f0)
    new_fourier() = CoadjointMaxwellState(
        fb, fill(ComplexF32(0.25f0), 16, 1), Float32[1.0f0], Float32[0.0f0],
        Float32[1.0f0], UnitRange{Int}[1:1], ones(Float32, 16), zeros(Float32, 16))
    st_a2 = new_fourier()
    st_a2.A2[1] = NaN32
    @test any(isnan, coadjoint_maxwell_fields(st_a2).B3)
    inv_a2 = coadjoint_maxwell_invariants(st_a2)
    @test isnan(inv_a2.energy_B3)
    @test isnan(inv_a2.momentum_y_physical)
    st_uf = new_fourier()
    st_uf.U[1, 1] = ComplexF32(NaN32, 0.0f0)
    inv_uf = coadjoint_maxwell_invariants(st_uf)
    @test isnan(inv_uf.momentum_y_physical)
    @test any(isnan, coadjoint_maxwell_fields(st_uf).ϕ)
end

@testset "losses, $T" for T in (Float64, Float32)
    L = T(4π)
    maxwellian(v) = exp(-v^2 / 2) / sqrt(T(2π))
    f(x, v1, v2) = (T(0.9) + cos(x / 2)) * maxwellian(v1 - T(0.2)) * maxwellian(v2)
    q, A1_bar = T(1.3), T(0.4)
    A2(x) = T(0.5) * sin(x / 2)
    lo, hi, Np2 = T(-1.8), T(2.2), 6
    hp2 = (hi - lo) / Np2
    nodes = T[lo + (l - T(0.5)) * hp2 for l in 1:Np2]
    for b in (CoadjointFourierBasis((zero(T), L), 16; hbar = T(0.75)),
        CoadjointSplineBasis((zero(T), L), 16, 3; hbar = T(0.75)))
        build(f0; kw...) = CoadjointMaxwellState(
            b, f0, (lo, hi), Np2, A2, x -> zero(T); q, A1_bar, kw...)
        raw = build(f; rmax = 7, rescale_mass = false)
        state, messages = with_warnings(() -> build(f; rmax = 7))
        # The positions carry their weight and the value of A2 that the state stores
        spline = b isa CoadjointSplineBasis
        x, w = spline ? (b.xq, b.wq) : (b.x, fill(b.hx, 16))
        a = spline ? b.B0T * state.A2 : state.A2
        kinetic(j, p1, p2) = w[j] * f(x[j], p1 - q * A1_bar, p2 - q * a[j])
        reference = reference_losses(kinetic, (eachindex(x),), (b.v, nodes))
        rank = 1 - sum(Float64, raw.Λ) / sum(Float64, build(f; rtol = 0).Λ)
        @test min(rank, reference.clipped, reference.outside) > 5e-3
        @test holds_losses(state, rank, reference.clipped, reference.outside)
        @test raw.losses === state.losses
        @test startswith(only(messages), "CoadjointMaxwellState: ")

        given(; kw...) = CoadjointMaxwellState(b, state.U, state.Λ, state.p2_nodes,
            state.p2_weights, state.slice_ranges, state.A2, state.E2; q, A1_bar, kw...)
        @test given().losses === map(T, NO_LOSSES)
        @test given(; state.losses).losses === state.losses
        @test given(;
            losses = (; clipped = state.losses.clipped, rank = state.losses.rank,
            outside = state.losses.outside)).losses === state.losses
        @test_throws r"^ArgumentError: CoadjointMaxwellState: losses\.rank must lie in \[0, 1\] or be NaN" given(;
            losses = (; rank = -0.1, clipped = 0.0, outside = 0.0))
        zero_state, messages = with_warnings(() -> build((x, v1, v2) -> zero(T)))
        @test zero_state.losses === map(T, NO_LOSSES) && isempty(messages)
        # A profile that is not finite at a kinetic velocity beyond the lattice only
        v_edge = maximum(abs, b.v) + b.hv / 2
        edge(x, v1, v2) = abs(v1 + q * A1_bar) > v_edge ? T(NaN) : f(x, v1, v2)
        nan_state, messages = with_warnings(() -> build(edge; rmax = 7))
        @test isnan(nan_state.losses.outside) && length(messages) == 1
        @test nan_state.U == state.U && nan_state.Λ == state.Λ
    end
    # One p2 node, and a lattice that holds f0
    b = CoadjointFourierBasis((zero(T), L), 32; hbar = T(0.75))
    narrow(x, v1, v2) = maxwellian(v1) * exp(-50 * v2^2)
    for (Np2, p2_domain) in ((1, (-1, 1)), (24, (-6, 6)))
        state, messages = with_warnings(
            () -> CoadjointMaxwellState(
            b, narrow, p2_domain, Np2, zeros(T, 32), zeros(T, 32)))
        @test maximum(state.losses) < 1e-6 && isempty(messages)
    end
end
