# Memory and runtime of the dense and the matrix-free implicit plasma substep of
# `CoadjointMaxwellSplitting(2; diamagnetic = true)` (1D2V), one size and one variant per process:
#
#     julia --startup-file=no --project=. scripts/maxwell_matrix_free_benchmark.jl \
#         <fourier|spline> <N> <dense|mf> [reps = 3] [ωp dt list = 1.2,3.5]
#     julia --startup-file=no --project=. scripts/maxwell_matrix_free_benchmark.jl getrf <N> [reps]
#     julia --startup-file=no --project=. scripts/maxwell_matrix_free_benchmark.jl krylov <N,N,...>
#
# State: `bench_state`, a non-uniform state on L = 4π, hbar = coadjoint_hbar(L, 4, 4), with Np2 = 2
# slices of rank 4 (R_tot = 8), Float64, ωp = 2.397, the same functions at every N; order 2, max_iterations = 40, tol = nothing (64 eps). Warm-up: one step per ωp dt on an N = 32
# state of the same types. Then, per ωp dt, `reps` timed steps at N, each from the same initial
# state, and (matrix-free only) the allocation of one more warm step. One `RESULT` line per ωp dt.
# The `getrf` mode times `LAPACK.getrf!` of a random complex N × N matrix, for an extrapolation of
# a dense step that does not finish in its time budget.

include(joinpath(@__DIR__, "maxwell_matrix_free_prototype.jl"))
using Random

function median(v)
    (s = sort(v); n = length(s); isodd(n) ? s[(n + 1) ÷ 2] : (s[n ÷ 2] + s[n ÷ 2 + 1]) / 2)
end

# A non-uniform state built directly, in O(N r²): the projection of `perturbed_state` costs
# minutes at N = 4096 under load. Per slice l ∈ 1:2 and mode j ∈ 0:3 the orbital is
# (1 + 0.2 cos k0x + 0.1 sin 2k0x) exp(0.3 cos((j+1) k0 x + l)) e^{i j k0 x}, orthonormalised in
# the metric of the basis (Euclidean on Fourier, M on splines); Λ = (0.5, 0.3, 0.15, 0.05) L hp2
# per slice at p2 = (-0.8, 0.9); A2, E2, q, A1_bar, E1_bar as in `perturbed_state`.
function bench_state(kind::String, N::Int)
    L = 4π
    hbar = coadjoint_hbar(L, 4.0, 4)
    spline = kind == "spline"
    basis = spline ? CoadjointSplineBasis((0.0, L), N, 3; hbar) :
            CoadjointFourierBasis((0.0, L), N; hbar)
    k0 = 2π / L
    x = [L * (i - 1) / N for i in 1:N]
    hp2 = 1.7
    U = zeros(ComplexF64, N, 8)
    Λ = zeros(8)
    for l in 1:2, j in 0:3

        c = 4 * (l - 1) + j + 1
        @. U[:, c] = (1 + 0.2 * cos(k0 * x) + 0.1 * sin(2 * k0 * x)) *
                     exp(0.3 * cos((j + 1) * k0 * x + l)) * cis(j * k0 * x)
        Λ[c] = (0.5, 0.3, 0.15, 0.05)[j + 1] * L * hp2
    end
    for rng in (1:4, 5:8)
        Ul = view(U, :, rng)
        G = spline ? Ul' * (basis.M * Ul) : Ul' * Ul
        Ul .= Ul / cholesky(Hermitian(G)).U
    end
    A2 = @. 0.22 * sin(k0 * x) + 0.08 * cos(2 * k0 * x)
    E2 = @. -0.15 * cos(k0 * x) + 0.07 * sin(2 * k0 * x)
    return CoadjointMaxwellState(basis, U, Λ, [-0.8, 0.9], [hp2, hp2], [1:4, 5:8], A2, E2;
        q = -1.3, A1_bar = 0.18, E1_bar = -0.14)
end

function alloc_step(st, method, data, mf, stats, dt, dense)
    variant_step!(st, method, data, mf, stats, dt; dense)
    return @allocated variant_step!(st, method, data, mf, stats, dt; dense)
end

mib(b) = b / 2^20

function bench(kind::String, N::Int, variant::String, reps::Int, ωpdts)
    dense = variant == "dense"
    method = CoadjointMaxwellSplitting(2; diamagnetic = true, max_iterations = 40)
    # Warm-up (compilation) on an N = 32 state of the same types, so that a slow dense step at
    # large N is not run once more only to compile it.
    let stw = bench_state(kind, 32)
        dw = dense ? CoadjointMaxwellWorkspace(stw).data : lean_workspace_data(stw)
        mfw = MFBuffers(Float64, 32, size(stw.U, 2))
        for ωpdt in ωpdts
            variant_step!(
                copy_state(stw), method, dw, mfw, MFStats(), ωpdt / ωp_of(stw); dense)
        end
    end
    t0 = time()
    st0 = bench_state(kind, N)
    size(st0.U, 2) == 8 || error("expected R_tot = 8, got $(size(st0.U, 2))")
    rss_state = Sys.maxrss()
    data = dense ? CoadjointMaxwellWorkspace(st0).data : lean_workspace_data(st0)
    mf = MFBuffers(Float64, N, size(st0.U, 2))
    bytes_imp = Base.summarysize(data.imp)
    bytes_data = Base.summarysize(data)
    bytes_mf = dense ? 0 : Base.summarysize(mf)
    @printf("setup %.1f s, state rank %d, imp %.3f MiB, workspace data %.3f MiB, MF buffers %.3f MiB\n",
        time() - t0, size(st0.U, 2), mib(bytes_imp), mib(bytes_data), mib(bytes_mf))
    flush(stdout)
    st = copy_state(st0)
    for ωpdt in ωpdts
        dt = ωpdt / ωp_of(st0)
        stats = MFStats()
        @printf("  ωp dt %.1f\n", ωpdt)
        flush(stdout)
        times = Float64[]
        for _ in 1:reps
            restore!(st, st0)
            reset!(stats)
            push!(times, @elapsed variant_step!(st, method, data, mf, stats, dt; dense))
            @printf("    rep %.3f s\n", times[end])
            flush(stdout)
        end
        pic = picard_counts(stats)
        kc = sort(krylov_counts(stats))
        nfloor = stats.floor_hits
        relres = stats.max_relres
        # Allocation of a warm step (matrix-free only: a dense step at large N costs minutes).
        al = -1
        if !dense
            restore!(st, st0)
            al = alloc_step(st, method, data, mf, stats, dt, dense)
        end
        up = strip(read(`uptime`, String))
        @printf("RESULT basis=%s N=%d variant=%s wpdt=%.1f tmin=%.4g tmed=%.4g reps=%d picard=%s krylov=%s nsolve=%d floor=%d relres=%.1e alloc=%d imp_MiB=%.4f data_MiB=%.4f mf_MiB=%.4f maxrss_state_MiB=%.1f maxrss_MiB=%.1f uptime=\"%s\"\n",
            kind, N, variant, ωpdt, minimum(times), median(times), reps, string(pic),
            isempty(kc) ? "-" : "$(kc[1])/$(kc[(length(kc) + 1) ÷ 2])/$(kc[end])",
            length(kc), nfloor, relres, al, mib(bytes_imp), mib(bytes_data), mib(bytes_mf),
            mib(rss_state), mib(Sys.maxrss()), up)
        flush(stdout)
    end
end

function bench_getrf(N::Int, reps::Int)
    rng = Random.Xoshiro(1)
    A0 = randn(rng, ComplexF64, N, N) + N * I
    A = similar(A0)
    ipiv = Vector{LinearAlgebra.BlasInt}(undef, N)
    times = Float64[]
    for _ in 1:reps
        copyto!(A, A0)
        push!(times, @elapsed LAPACK.getrf!(A, ipiv))
        @printf("    getrf rep %.3f s\n", times[end])
        flush(stdout)
    end
    up = strip(read(`uptime`, String))
    @printf("RESULT getrf N=%d tmin=%.4g tmed=%.4g reps=%d uptime=\"%s\"\n",
        N, minimum(times), median(times), reps, up)
end

# Krylov iterations of one matrix-free step against ωp dt, with and without the diag(eph)
# preconditioner, on `bench_state` at N (no timing).
function krylov_sweep(kind::String, N::Int)
    st0 = bench_state(kind, N)
    data = lean_workspace_data(st0)
    method = CoadjointMaxwellSplitting(2; diamagnetic = true, max_iterations = 40)
    for ωpdt in (0.5, 1.2, 3.5, 7.0, 15.0), prec in (true, false)

        mf = MFBuffers(Float64, N, size(st0.U, 2); precondition = prec, maxiter = 2000)
        stats = MFStats()
        st = copy_state(st0)
        msg = try
            variant_step!(st, method, data, mf, stats, ωpdt / ωp_of(st0); dense = false)
            kc = sort(krylov_counts(stats))
            @sprintf("Picard %s, Krylov %d/%d/%d over %d solves, floor rule %d, relres %.1e",
                string(picard_counts(stats)), kc[1], kc[(length(kc) + 1) ÷ 2], kc[end],
                length(kc), stats.floor_hits, stats.max_relres)
        catch e
            "FAIL: " * first(sprint(showerror, e), 200)
        end
        @printf("KRYLOV basis=%s N=%d wpdt=%.1f precondition=%s %s\n", kind, N, ωpdt, prec,
            msg)
        flush(stdout)
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    println(
        "Julia ", VERSION, ", BLAS threads ", BLAS.get_num_threads(), ", Julia threads ",
        Threads.nthreads(), ", FFTW threads ", FFTW.get_num_threads())
    if ARGS[1] == "krylov"
        for kind in ("fourier", "spline"), N in parse.(Int, split(ARGS[2], ","))

            krylov_sweep(kind, N)
        end
    elseif ARGS[1] == "getrf"
        bench_getrf(parse(Int, ARGS[2]), length(ARGS) >= 3 ? parse(Int, ARGS[3]) : 3)
    else
        bench(ARGS[1], parse(Int, ARGS[2]), ARGS[3],
            length(ARGS) >= 4 ? parse(Int, ARGS[4]) : 3,
            length(ARGS) >= 5 ? parse.(Float64, split(ARGS[5], ",")) : (1.2, 3.5))
    end
end
