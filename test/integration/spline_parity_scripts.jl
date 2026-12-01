# Integration tests for `scripts/spline_parity_benchmark.jl` and `scripts/spline_parity_probes.jl`,
# plus the 400-step shifted `LowRankParitySplitting` energy-conservation check in `Float64` and
# `Float32`. Both scripts are included in fresh modules, which runs no benchmark or probe. No
# assertion here bounds a wall-clock time.

using LinearAlgebra: BLAS, norm
using PoissonSolvers: Potential
using SimpleSplines: BSplineBasis, Free, PeriodicBSplineBasis, UniformMesh, (..), nbasis,
                     ncells
using TOML
using Test
using VlasovMethods
using VlasovMethods: SplineLowRankFields1D1V, _spline_energy

const REPOSITORY = joinpath(@__DIR__, "..", "..")
const SCRIPTS = joinpath(REPOSITORY, "scripts")
const BENCHMARK_SCRIPT = joinpath(SCRIPTS, "spline_parity_benchmark.jl")
const PROBES_SCRIPT = joinpath(SCRIPTS, "spline_parity_probes.jl")

const RESULTS_DIR_REPO = joinpath(REPOSITORY, "results")
const RUNS_DIR_REPO = joinpath(REPOSITORY, "runs")

snapshot_dir(d) = isdir(d) ? sort!(readdir(d)) : nothing

results_before = snapshot_dir(RESULTS_DIR_REPO)
runs_before = snapshot_dir(RUNS_DIR_REPO)
loaded_before = Set(keys(Base.loaded_modules))

module SplineParityBenchmark
include(joinpath(@__DIR__, "..", "..", "scripts", "spline_parity_benchmark.jl"))
end

module SplineParityProbes
include(joinpath(@__DIR__, "..", "..", "scripts", "spline_parity_probes.jl"))
end

loaded_after = Set(keys(Base.loaded_modules))
const B = SplineParityBenchmark
const P = SplineParityProbes

@testset "library include, headers and option parsing" begin
    @test snapshot_dir(RESULTS_DIR_REPO) == results_before
    @test snapshot_dir(RUNS_DIR_REPO) == runs_before
    loaded_new = setdiff(loaded_after, loaded_before)
    @test !any(id -> id.name == "Printf" || occursin("Makie", id.name), loaded_new)

    bench_text = read(BENCHMARK_SCRIPT, String)
    probes_text = read(PROBES_SCRIPT, String)
    @test occursin(
        "julia --project=scripts scripts/spline_parity_benchmark.jl [--results-dir dir] [--runs-dir dir]",
        bench_text)
    @test occursin(
        "julia --project=scripts scripts/spline_parity_probes.jl [--results-dir dir] [--runs-dir dir]",
        probes_text)
    @test occursin("if abspath(PROGRAM_FILE) == @__FILE__", bench_text)
    @test occursin("if abspath(PROGRAM_FILE) == @__FILE__", probes_text)

    for M in (B, P)
        @test_throws r"^ArgumentError: unknown argument `--bogus`" M.driver_options([
            "--bogus", "1"])
        mktempdir() do dir
            rdir = joinpath(dir, "runs")
            resdir = joinpath(dir, "results")
            opts = M.driver_options(["--runs-dir", rdir, "--results-dir", resdir])
            @test opts.runs_dir == rdir
            @test opts.results_dir == resdir
            @test isdir(rdir) && isdir(resdir)
        end
    end
    @test snapshot_dir(RESULTS_DIR_REPO) == results_before
    @test snapshot_dir(RUNS_DIR_REPO) == runs_before
end

@testset "record overwrite" begin
    for (M, name) in ((B, "spline_parity_benchmark.toml"), (P, "spline_parity_probes.toml"))
        @test M.RECORD == name
        mktempdir() do dir
            @test M.write_record(dir, Dict{String, Any}("a" => 1)) == joinpath(dir, name)
            @test M.write_record(dir, Dict{String, Any}("a" => 2)) == joinpath(dir, name)
            @test TOML.parsefile(joinpath(dir, name)) == Dict{String, Any}("a" => 2)
        end
    end
end

@testset "benchmark constants, helpers and input guards" begin
    @test B.SIZES == [(64, 128), (128, 256)]
    @test B.VDOMAIN == (-10.0, 10.0)
    @test B.RANKS == [4, 8, 16, 32]
    @test B.PROBLEMS == ["linear_landau", "nonlinear_landau", "two_stream"]

    @test B.per_step([0.3, 0.2, 0.4], [160, 320, 160], 4) == (seconds = 0.05, bytes = 80.0)

    # basis-count convention and problem setups
    for (prob, L_exp) in (("linear_landau", 4π), ("nonlinear_landau", 4π),
        ("two_stream", 2π / 0.3))
        setup = B.problem_setup(prob, 16, 32)
        @test setup.L ≈ L_exp rtol = 8 * eps(Float64)
        @test nbasis(setup.dist.xbasis) == 16
        @test nbasis(setup.dist.vbasis) == 32
        @test ncells(setup.dist.vbasis) == 29
    end
    d_ll = B.problem_setup("linear_landau", 16, 32).dist.coefficients
    d_nl = B.problem_setup("nonlinear_landau", 16, 32).dist.coefficients
    d_ts = B.problem_setup("two_stream", 16, 32).dist.coefficients
    @test d_ll != d_nl && d_ll != d_ts && d_nl != d_ts
    @test_throws r"^ArgumentError: problem_setup has no problem `bogus`" B.problem_setup(
        "bogus", 16, 32)

    # input guards throw ArgumentError before building any solver
    @test_throws r"^ArgumentError: benchmark_record needs at least one size$" B.benchmark_record(
        Tuple{Int, Int}[], [4], ["linear_landau"])
    @test_throws r"^ArgumentError: benchmark_record needs at least one rank$" B.benchmark_record(
        [(16, 32)], Int[], ["linear_landau"])
    @test_throws r"^ArgumentError: benchmark_record needs at least one problem$" B.benchmark_record(
        [(16, 32)], [4], String[])
    @test_throws r"^ArgumentError: unknown problem `bogus`" B.benchmark_record(
        [(16, 32)], [4], ["bogus"])
    @test_throws r"^ArgumentError: benchmark_record needs nx ≥ 4 and nv ≥ 4" B.benchmark_record(
        [(3, 32)], [4], ["linear_landau"])
    @test_throws r"^ArgumentError: benchmark_record needs nx ≥ 4 and nv ≥ 4" B.benchmark_record(
        [(16, 3)], [4], ["linear_landau"])
    @test_throws r"^ArgumentError: benchmark_record needs ranks ≥ 2" B.benchmark_record(
        [(16, 32)], [1], ["linear_landau"])
    @test_throws r"^ArgumentError: benchmark_record needs warmup ≥ 0" B.benchmark_record(
        [(16, 32)], [4], ["linear_landau"]; warmup = -1)
    @test_throws r"^ArgumentError: benchmark_record needs samples ≥ 1" B.benchmark_record(
        [(16, 32)], [4], ["linear_landau"]; samples = 0)
    @test_throws r"^ArgumentError: benchmark_record needs steps ≥ 1" B.benchmark_record(
        [(16, 32)], [4], ["linear_landau"]; steps = 0)
end

@testset "smoke benchmark record, conservation and shifted gauge" begin
    mktempdir() do dir
        record = B.benchmark_record([(16, 32)], [4], ["linear_landau"];
            warmup = 1, samples = 2, steps = 2)
        path = B.write_record(dir, record)
        @test path == joinpath(dir, "spline_parity_benchmark.toml")
        R = TOML.parsefile(path)

        @test R["julia_version"] == string(VERSION)
        @test R["threads"] == Threads.nthreads()
        @test R["blas_threads"] == BLAS.get_num_threads()
        @test length(R["load_average"]) == 3 && all(isfinite, R["load_average"])
        @test sort(collect(keys(R["packages"]))) == sort(B.PACKAGES)
        @test R["packages"]["VlasovMethods"] == string(pkgversion(VlasovMethods))
        @test R["sizes"] == [[16, 32]]
        @test R["vdomain"] == [-10.0, 10.0]
        @test R["ranks"] == [4]
        @test R["problems"] == ["linear_landau"]

        entries = R["entries"]
        expected_methods = [
            "galerkin_midpoint",
            "parity_splitting",
            "lowrank_parity_unshifted",
            "lowrank_parity_shifted",
            "projector_splitting_rk4",
            "projector_splitting_midpoint"
        ]
        @test length(entries) == length(expected_methods)
        by_method = Dict(e["method"] => e for e in entries)
        @test sort(collect(keys(by_method))) == sort(expected_methods)

        for name in expected_methods
            e = by_method[name]
            @test e["problem"] == "linear_landau"
            @test (e["nx"], e["nv"]) == (16, 32)
            @test (e["warmup_steps"], e["samples"], e["steps_per_sample"]) == (1, 2, 2)
            @test isfinite(e["tstep"]) && e["tstep"] > 0
            @test isfinite(e["seconds_per_step"]) && e["seconds_per_step"] > 0
            @test isfinite(e["bytes_per_step"]) && e["bytes_per_step"] ≥ 0
            @test isfinite(e["energy_drift"]) && e["energy_drift"] ≥ 0
            @test isfinite(e["energy_drift_abs"]) && e["energy_drift_abs"] ≥ 0
            @test isapprox(
                e["energy_drift_abs"], e["energy_drift"] * abs(e["initial_energy"]);
                rtol = 8 * eps(Float64))
            @test isfinite(e["l2_drift"]) && e["l2_drift"] ≥ 0
            @test isfinite(e["state_change"]) && e["state_change"] > 0
        end

        for name in ("lowrank_parity_unshifted", "lowrank_parity_shifted",
            "projector_splitting_rk4", "projector_splitting_midpoint")
            @test by_method[name]["rank"] == 4
        end

        for name in ("galerkin_midpoint", "parity_splitting", "lowrank_parity_unshifted",
            "lowrank_parity_shifted", "projector_splitting_midpoint")
            @test by_method[name]["energy_drift"] ≤ 1e-10
        end
        for name in ("galerkin_midpoint", "projector_splitting_midpoint")
            @test by_method[name]["l2_drift"] ≤ 1e-10
        end

        # Shifted vs unshifted kinetic-energy gauge on LowRankParitySplitting
        e_u = by_method["lowrank_parity_unshifted"]
        e_s = by_method["lowrank_parity_shifted"]
        @test e_u["gauge"] == "unshifted"
        @test e_s["gauge"] == "shifted"
        @test e_u["initial_energy"] > 0
        @test e_s["initial_energy"] < 0
        @test e_s["tstep"] > e_u["tstep"]
        for name in ("galerkin_midpoint", "parity_splitting",
            "projector_splitting_rk4", "projector_splitting_midpoint")
            @test by_method[name]["gauge"] == "shifted"
            @test by_method[name]["initial_energy"] < 0
        end
    end
end

@testset "400-step shifted LowRankParitySplitting energy conservation, $T" for T in (
    Float64, Float32)
    xb = PeriodicBSplineBasis(UniformMesh(16, zero(T) .. T(4π)), 3)
    vb = BSplineBasis(UniformMesh(29, T(-7.5) .. T(7.5)), 3, Free())
    space = SplineFactorSpace(xb, vb)
    f0(x, v) = (one(T) + T(0.2) * cos(x / 2)) * exp(-v^2 / 2) / sqrt(T(2π)) *
               (one(T) + T(0.3) * v)
    dist = TensorSplineDistribution(xb, vb, f0)
    model = VlasovPoisson(dist, Potential(xb); energy_gauge = ShiftedKineticEnergy())
    w = SplineLowRankFields1D1V(space; energy_gauge = ShiftedKineticEnergy())
    Y = LowRankParityDistribution(dist, (6, 6))
    method = LowRankParitySplitting((6, 6))

    A0 = copy(TensorSplineDistribution(Y).coefficients)
    H0 = _spline_energy(model, A0)
    @test H0 isa T && H0 < zero(T)

    drift = zero(T)
    kept = true
    for _ in 1:400
        lowrank_step!(Y, method, w, zero(T), T(0.025))
        A = TensorSplineDistribution(Y).coefficients
        H = _spline_energy(model, A)
        drift = max(drift, abs(H - H0) / abs(H0))
        kept &= Y.plus.nfixed == 2 && Y.minus.nfixed == 1 &&
                Y.plus.V == Y.plus.V[end:-1:1, :] && Y.minus.V == -Y.minus.V[end:-1:1, :]
    end

    A1 = TensorSplineDistribution(Y).coefficients
    bound = T === Float64 ? 1e-12 : 8 * 3 * 400 * eps(Float32)
    @test kept
    @test drift ≤ bound
    @test eltype(Y.f0) === T
    @test eltype(Y.plus.X) === T && eltype(Y.plus.S) === T && eltype(Y.plus.V) === T
    @test eltype(Y.minus.X) === T && eltype(Y.minus.S) === T && eltype(Y.minus.V) === T
    @test norm(A1 .- A0) / norm(A0) > T(1e-2)
end

@testset "probe guards, drifting-beam Galilean shift and 1D de Rham" begin
    @test_throws r"^ArgumentError: drifting_beam_probe needs nx ≥ 4" P.drifting_beam_probe(;
        nx = 3)
    @test_throws r"^ArgumentError: drifting_beam_probe needs ncv ≥ 1" P.drifting_beam_probe(;
        ncv = 0)
    @test_throws r"^ArgumentError: drifting_beam_probe needs V > 0" P.drifting_beam_probe(;
        V = 0.0)
    @test_throws r"^ArgumentError: drifting_beam_probe needs steps ≥ 1" P.drifting_beam_probe(;
        steps = 0)
    @test_throws r"^ArgumentError: drifting_beam_probe needs τ > 0" P.drifting_beam_probe(;
        τ = 0.0)
    @test_throws r"^ArgumentError: nonuniform_derham_probe needs nx ≥ 4" P.nonuniform_derham_probe(;
        nx = 3)
    @test_throws r"^ArgumentError: nonuniform_derham_probe needs 0 ≤ warp < 0.5" P.nonuniform_derham_probe(;
        warp = -0.1)
    @test_throws r"^ArgumentError: nonuniform_derham_probe needs 0 ≤ warp < 0.5" P.nonuniform_derham_probe(;
        warp = 0.5)

    mktempdir() do dir
        record = P.probes_record(; nx = 16, ncv = 29, steps = 4)
        path = P.write_record(dir, record)
        @test path == joinpath(dir, "spline_parity_probes.toml")
        R = TOML.parsefile(path)

        @test R["julia_version"] == string(VERSION)
        @test R["threads"] == Threads.nthreads()
        @test R["blas_threads"] == BLAS.get_num_threads()
        @test length(R["load_average"]) == 3 && all(isfinite, R["load_average"])
        @test sort(collect(keys(R["packages"]))) == sort(P.PACKAGES)
        @test R["packages"]["VlasovMethods"] == string(pkgversion(VlasovMethods))

        # Drifting-beam Galilean shift into the centre-of-momentum frame
        db = R["drifting_beam"]
        @test db["nx"] == 16 && db["ncv"] == 29 && db["steps"] == 4
        ts = db["drifted_two_stream"]
        @test abs(ts["u0"] - 1.5) ≤ 1e-8
        @test abs(ts["u_com"]) ≤ 1e-8
        @test ts["odd_frac_lab"] ≥ 0.1
        @test ts["odd_frac_com"] ≤ 1e-8
        @test ts["lab"]["state_change"] > 0 && ts["com"]["state_change"] > 0
        @test ts["lab"]["energy_drift"] ≤ 1e-10 && ts["com"]["energy_drift"] ≤ 1e-10
        @test ts["com"]["odd_frac_final"] < ts["lab"]["odd_frac_final"]
        @test !isempty(ts["lab"]["singular_values_final"])
        @test !isempty(ts["com"]["singular_values_final"])
        @test ts["lab"]["rank_initial"] == 1 && 2 ≤ ts["lab"]["rank_final"] ≤ 4
        @test ts["com"]["rank_initial"] == 1 && 2 ≤ ts["com"]["rank_final"] ≤ 4

        bot = db["bump_on_tail"]
        @test abs(bot["u0"] - 0.45) ≤ 1e-8
        @test abs(bot["u_com"]) ≤ 1e-8
        @test bot["odd_frac_com"] > bot["odd_frac_lab"]
        @test bot["lab"]["state_change"] > 0 && bot["com"]["state_change"] > 0
        @test bot["lab"]["energy_drift"] ≤ 1e-10 && bot["com"]["energy_drift"] ≤ 1e-10
        @test bot["lab"]["rank_initial"] == 1 && 2 ≤ bot["lab"]["rank_final"] ≤ 4
        @test bot["com"]["rank_initial"] == 1 && 2 ≤ bot["com"]["rank_final"] ≤ 4

        # 1D de Rham self-force comparison on a warped nonuniform periodic x-mesh
        dr = R["nonuniform_derham"]
        @test dr["nx"] == 16 && dr["warp"] == 0.25
        @test 1e-8 ≤ abs(dr["force_C2"]) ≤ 1e-4
        @test dr["strong_res"] ≤ 1e-12
        @test abs(dr["force_deRham"]) ≤ 1e-13
    end

    # Control: uniform mesh (warp = 0) has zero C² self-force to round-off
    dr0 = P.nonuniform_derham_probe(; nx = 16, warp = 0.0)
    @test abs(dr0["force_C2"]) ≤ 1e-13
    @test dr0["strong_res"] ≤ 1e-12
    @test abs(dr0["force_deRham"]) ≤ 1e-13
end

@testset "script text rules" begin
    ranking_words = [
        "fast" * "er",
        "bet" * "ter",
        "slow" * "er",
        "cheap" * "er",
        "out" * "performs",
        "wi" * "ns"
    ]
    ranking_re = Regex("\\b(" * join(ranking_words, "|") * ")\\b", "i")
    forbidden_tokens = ["using " * "Printf", ".." * "/runs", "/" * "toks/"]

    for file in (BENCHMARK_SCRIPT, PROBES_SCRIPT)
        text = read(file, String)
        @test !occursin(ranking_re, text)
        for tok in forbidden_tokens
            @test !occursin(tok, text)
        end
    end
end
