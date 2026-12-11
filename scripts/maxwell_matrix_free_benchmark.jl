# Memory and runtime of the implicit plasma substep of `CoadjointMaxwellSplitting(2;
# diamagnetic = true)` (1D2V), whose Cayley system is solved matrix-free by preconditioned GMRES.
# Run from the repository root, in a fresh process so that the timings measure compiled code:
#
#     julia --startup-file=no --project=. scripts/maxwell_matrix_free_benchmark.jl [N,N,...] [out.md]
#
# The defaults are N ∈ {256, 1024} and `scripts/maxwell_matrix_free_results.md`. For each basis
# (Fourier, cubic spline), element type (Float64, Float32) and N, the state is `bench_state`, a
# non-uniform state on L = 4π with two p2 slices of rank 4 (R_tot = 8); `max_iterations = 40`,
# `tol = nothing` (64 eps(T)). Per ωp dt ∈ {1.2, 3.5}: one warm-up step, then `REPS` timed steps,
# each from the same initial state, and the allocation of one more warm step through a function
# barrier. The workspace bytes are `Base.summarysize` of the `CoadjointMaxwellWorkspace` and of its
# implicit buffers; the dense column gives the bytes of the two N × N complex matrices that a
# dense solve of the same system holds (32 N² in Float64), from the formula, not measured. The
# Krylov columns read the counters of the implicit buffers after the timed steps of one ωp dt.
# The results file names the commit, the Julia version, the thread counts and the load.

using LinearAlgebra
using VlasovMethods

const REPS = 3

# Per slice l ∈ 1:2 and mode j ∈ 0:3 the orbital is
# (1 + 0.2 cos k0x + 0.1 sin 2k0x) exp(0.3 cos((j+1) k0 x + l)) e^{i j k0 x}, orthonormalised in
# the metric of the basis (Euclidean on Fourier, M on splines), built in O(N r²).
function bench_state(::Type{T}, spline::Bool, N::Int) where {T}
    L = T(4π)
    hbar = coadjoint_hbar(L, T(4), 4)
    basis = spline ? CoadjointSplineBasis((zero(T), L), N, 3; hbar) :
            CoadjointFourierBasis((zero(T), L), N; hbar)
    k0 = 2π / L
    x = [L * (i - 1) / N for i in 1:N]
    hp2 = T(1.7)
    U = zeros(Complex{T}, N, 8)
    Λ = zeros(T, 8)
    for l in 1:2, j in 0:3

        c = 4 * (l - 1) + j + 1
        @. U[:, c] = (1 + 0.2 * cos(k0 * x) + 0.1 * sin(2 * k0 * x)) *
                     exp(0.3 * cos((j + 1) * k0 * x + l)) * cis(j * k0 * x)
        Λ[c] = T((0.5, 0.3, 0.15, 0.05)[j + 1]) * L * hp2
    end
    for rng in (1:4, 5:8)
        Ul = view(U, :, rng)
        G = spline ? Ul' * (basis.M * Ul) : Ul' * Ul
        Ul .= Ul / cholesky(Hermitian(G)).U
    end
    A2 = T[0.22 * sin(k0 * xi) + 0.08 * cos(2 * k0 * xi) for xi in x]
    E2 = T[-0.15 * cos(k0 * xi) + 0.07 * sin(2 * k0 * xi) for xi in x]
    return CoadjointMaxwellState(basis, U, Λ, T[-0.8, 0.9], [hp2, hp2], [1:4, 5:8], A2, E2;
        q = T(-1.3), A1_bar = T(0.18), E1_bar = T(-0.14))
end

function copy_state(st)
    CoadjointMaxwellState(
        st.basis, copy(st.U), copy(st.Λ), copy(st.p2_nodes), copy(st.p2_weights),
        copy(st.slice_ranges), copy(st.A2), copy(st.E2);
        q = st.q, A1_bar = st.A1_bar, E1_bar = st.E1_bar)
end

function restore!(st, st0)
    copyto!(st.U, st0.U)
    copyto!(st.A2, st0.A2)
    copyto!(st.E2, st0.E2)
    st.A1_bar = st0.A1_bar
    st.E1_bar = st0.E1_bar
    return st
end

function step_allocations(st, method::M, ws, dt) where {M}
    coadjoint_maxwell_step!(st, method, ws, dt)
    return @allocated coadjoint_maxwell_step!(st, method, ws, dt)
end

mib(b) = b / 2^20
fmt(x, digits) = string(round(Float64(x); digits))

function bench(::Type{T}, spline::Bool, N::Int) where {T}
    st0 = bench_state(T, spline, N)
    ws = CoadjointMaxwellWorkspace(st0)
    imp = ws.data.imp
    method = CoadjointMaxwellSplitting(2; diamagnetic = true, max_iterations = 40)
    ωp = sqrt(st0.q^2 * sum(st0.Λ) / st0.basis.L)
    st = copy_state(st0)
    rows = String[]
    for ωpdt in (1.2, 3.5)
        dt = T(ωpdt) / ωp
        restore!(st, st0)
        coadjoint_maxwell_step!(st, method, ws, dt)
        imp.krylov_max_products = 0
        imp.krylov_floor_solves = 0
        imp.krylov_max_relres = zero(T)
        times = Float64[]
        for _ in 1:REPS
            restore!(st, st0)
            push!(times, @elapsed coadjoint_maxwell_step!(st, method, ws, dt))
        end
        products = imp.krylov_max_products
        floor_solves = imp.krylov_floor_solves
        relres = imp.krylov_max_relres / eps(T)
        restore!(st, st0)
        alloc = step_allocations(st, method, ws, dt)
        cells = (spline ? "spline" : "Fourier", T, N, ωpdt,
            fmt(mib(Base.summarysize(ws)), 3), fmt(mib(Base.summarysize(imp)), 3),
            fmt(mib(2 * N^2 * sizeof(Complex{T})), 1), fmt(1e3 * minimum(times), 2),
            fmt(1e3 * sort(times)[(REPS + 1) ÷ 2], 2), alloc, products, floor_solves,
            fmt(relres, 1))
        push!(rows, "| " * join(string.(cells), " | ") * " |")
    end
    return rows
end

function main(args)
    Ns = isempty(args) ? [256, 1024] : parse.(Int, split(args[1], ","))
    out = length(args) >= 2 ? args[2] : joinpath(@__DIR__, "maxwell_matrix_free_results.md")
    t0 = time()
    commit = strip(read(`git -C $(@__DIR__) rev-parse --short HEAD`, String))
    dirty = !isempty(strip(read(`git -C $(@__DIR__) status --porcelain -- ../src`, String)))
    load_start = strip(read(`uptime`, String))
    # Compile on a small state of each kind, so that no timed step compiles.
    for T in (Float64, Float32), spline in (false, true)

        bench(T, spline, 32)
    end
    rows = String[]
    for T in (Float64, Float32), spline in (false, true), N in Ns
        append!(rows, bench(T, spline, N))
    end
    load_end = strip(read(`uptime`, String))
    header = """
    # Matrix-free implicit plasma substep: memory and time

    Written by `scripts/maxwell_matrix_free_benchmark.jl` in $(round(time() - t0; digits = 1)) s.

    - commit: `$commit`$(dirty ? " with uncommitted changes in `src/`" : "")
    - Julia $(VERSION), $(Sys.MACHINE), $(Sys.CPU_THREADS) CPU threads; BLAS threads
      $(BLAS.get_num_threads()), Julia threads $(Threads.nthreads())
    - load at the start: `$load_start`
    - load at the end: `$load_end`

    `CoadjointMaxwellSplitting(2; diamagnetic = true, max_iterations = 40)`, `bench_state`
    (R_tot = 8, two slices), $REPS timed steps per row. Workspace and implicit buffers:
    `Base.summarysize`. Dense S, W: the two N × N complex matrices of a dense solve, from the
    formula. Products: the largest number of operator products of one Krylov solve. Floor: the
    solves that the floor rule ended. Residual: the largest accepted true relative residual,
    in eps(T).

    | basis | T | N | ωp dt | workspace MiB | implicit MiB | dense S, W MiB | min ms | median ms | warm bytes | products | floor | residual / eps |
    |:--|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|
    """
    write(out, header * join(rows, "\n") * "\n")
    println(read(out, String))
    return nothing
end

main(ARGS)
