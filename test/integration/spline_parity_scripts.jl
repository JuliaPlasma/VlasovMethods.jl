# Integration tests for `scripts/spline_parity_benchmark.jl`, `scripts/spline_parity_probes.jl` and
# `scripts/wall_projected_bracket.jl`. The scripts are included in fresh modules, which runs no
# benchmark, probe or case. No assertion here bounds a wall-clock time.

using LinearAlgebra: BLAS
using SimpleSplines: nbasis, ncells
using TOML
using Test
using VlasovMethods

const REPOSITORY = joinpath(@__DIR__, "..", "..")
const SCRIPTS = joinpath(REPOSITORY, "scripts")
const BENCHMARK_SCRIPT = joinpath(SCRIPTS, "spline_parity_benchmark.jl")
const PROBES_SCRIPT = joinpath(SCRIPTS, "spline_parity_probes.jl")
const BRACKET_SCRIPT = joinpath(SCRIPTS, "wall_projected_bracket.jl")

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

# The bracket script loads `Printf`, so it comes after `loaded_after`, and it sets the BLAS threads
# of the process to one.
blas_threads = BLAS.get_num_threads()
module WallProjectedBracketTable
include(joinpath(@__DIR__, "..", "..", "scripts", "wall_projected_bracket.jl"))
end
BLAS.set_num_threads(blas_threads)

const B = SplineParityBenchmark
const P = SplineParityProbes
const W = WallProjectedBracketTable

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

    # each change is the larger of the earlier one and that of the state at hand, in either sign
    start = (mass = 2.0, energy = 3.0, evolved_energy = -8.0)
    changes = (mass = 0.25, energy = 2.0, evolved_energy = 1.0)
    now = (mass = 1.0, energy = 4.0, evolved_energy = -4.0)
    @test B.largest_changes(changes, start, now) ==
          (mass = 1.0, energy = 2.0, evolved_energy = 4.0)
    @test Dict(B.conservation_entries(start, changes)) == Dict(
        "initial_energy" => 3.0, "energy_drift" => 2.0 / 3.0, "energy_drift_abs" => 2.0,
        "initial_evolved_energy" => -8.0, "evolved_energy_drift" => 0.125,
        "evolved_energy_drift_abs" => 1.0, "mass_drift" => 0.125)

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
            for energy in ("energy", "evolved_energy")
                drift, drift_abs = e["$(energy)_drift"], e["$(energy)_drift_abs"]
                @test isfinite(drift) && drift ≥ 0
                @test isfinite(drift_abs) && drift_abs ≥ 0
                @test isapprox(drift_abs, drift * abs(e["initial_$(energy)"]);
                    rtol = 8 * eps(Float64))
            end
            @test isfinite(e["mass_drift"]) && e["mass_drift"] ≥ 0
            # The physical energy is 2π in both gauges, and the evolved one is H - (V²/2) M with
            # V²/2 = 50 in the shifted gauge and M = 4π up to its projection error.
            @test e["initial_energy"]≈2π rtol=5e-2
            offset = e["gauge"] == "shifted" ? 50 * 4π : 0.0
            @test isapprox(e["initial_energy"] - e["initial_evolved_energy"], offset;
                rtol = 1e-3, atol = 1e-12)
            @test isfinite(e["l2_drift"]) && e["l2_drift"] ≥ 0
            @test isfinite(e["state_change"]) && e["state_change"] > 0
        end

        for name in ("lowrank_parity_unshifted", "lowrank_parity_shifted",
            "projector_splitting_rk4", "projector_splitting_midpoint")
            @test by_method[name]["rank"] == 4
        end

        for name in ("galerkin_midpoint", "parity_splitting", "lowrank_parity_unshifted",
            "lowrank_parity_shifted", "projector_splitting_midpoint")
            # about 500 eps, for solves to 64 eps
            @test by_method[name]["evolved_energy_drift"] ≤ 1e-13
        end
        # Control: the mass changes, and the physical energy with it by (V²/2) ΔM. The round-off of
        # the mass, up to 20 eps, is about 1 % of its relative change of 3e-13.
        e_g = by_method["galerkin_midpoint"]
        @test e_g["energy_drift"] > 1e-12
        @test e_g["energy_drift_abs"]≈50 * 4π * e_g["mass_drift"] rtol=5e-2
        for name in ("galerkin_midpoint", "projector_splitting_midpoint")
            @test by_method[name]["l2_drift"] ≤ 1e-10
        end

        # Shifted vs unshifted kinetic-energy gauge on LowRankParitySplitting
        e_u = by_method["lowrank_parity_unshifted"]
        e_s = by_method["lowrank_parity_shifted"]
        @test e_u["gauge"] == "unshifted"
        @test e_s["gauge"] == "shifted"
        @test e_s["tstep"] > e_u["tstep"]
        for name in ("galerkin_midpoint", "parity_splitting",
            "projector_splitting_rk4", "projector_splitting_midpoint")
            @test by_method[name]["gauge"] == "shifted"
        end
    end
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

    # each drift is the larger of the earlier one and that of the state at hand, in either sign
    @test P.largest_drifts((mass = 0.25, energy = 2.0, evolved_energy = 0.125),
        (mass = 2.0, energy = 4.0, evolved_energy = -8.0),
        (mass = 1.0, energy = 5.0, evolved_energy = -4.0)) ==
          (mass = 0.5, energy = 2.0, evolved_energy = 0.5)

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
        @test bot["lab"]["rank_initial"] == 1 && 2 ≤ bot["lab"]["rank_final"] ≤ 4
        @test bot["com"]["rank_initial"] == 1 && 2 ≤ bot["com"]["rank_final"] ≤ 4

        for beam in (ts, bot), frame in ("lab", "com")

            r = beam[frame]
            @test all(k -> isfinite(r[k]) && r[k] ≥ 0,
                ("energy_drift", "evolved_energy_drift", "mass_drift"))
            @test r["evolved_energy_drift"] ≤ 1e-10
        end
        # Control: the bump at v = 4.5 changes the mass, and the physical energy with it.
        @test all(f -> bot[f]["energy_drift"] > 1e-8 && bot[f]["mass_drift"] > 1e-10,
            ("lab", "com"))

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

# The rows that `f` prints, each split at its spaces.
function printed_rows(f)
    return mktemp() do path, io
        redirect_stdout(f, io)
        close(io)
        split.(readlines(path))
    end
end

@testset "bracket table" begin
    # `main` on a short run prints the header and the two rows of the case.
    header, rows... = printed_rows(() -> W.main(["nonlinear_landau", "0.05"]))
    @test join(header, " ") == "case bracket dM dH dHe dC2 dP wall ms least distance"
    @test length.(rows) == [length(header) - 1, length(header)]

    cyclic, projected = printed_rows(
        () -> W.run_case("nonlinear_landau", 2.0; nx = 16, nv = 32))
    @test cyclic[1:2] == ["nonlinear_landau", "CyclicBracket"]
    @test projected[1:2] == ["nonlinear_landau", "WallProjectedBracket"]
    value(row, name) = parse(Float64, row[findfirst(==(name), header)])

    # 1e-11 is ten times the solve tolerance 1e-12 of the script. The cyclic bracket in the shifted
    # gauge keeps the evolved energy and C₂, and neither the physical energy nor the mass.
    @test value(cyclic, "dHe") ≤ 1e-11
    @test value(cyclic, "dH") > 100 * value(cyclic, "dHe")
    @test value(cyclic, "dM") > 1e-10
    @test value(cyclic, "dC2") ≤ 1e-11
    # Control: the wall-projected bracket keeps all four.
    @test all(name -> value(projected, name) ≤ 1e-11, ("dM", "dH", "dHe", "dC2"))
    # Its model has the unshifted gauge, where the evolved energy is the physical one.
    @test value(projected, "dHe") == value(projected, "dH")
    # The case is even in v, so the momentum stays zero.
    @test all(row -> value(row, "dP") ≤ 1e-11, (cyclic, projected))
    @test 0 < value(projected, "distance") ≤ 1e-6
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
    for file in (BENCHMARK_SCRIPT, PROBES_SCRIPT, BRACKET_SCRIPT)
        @test !occursin(r"_spline_(energy|mass)", read(file, String))
    end
end
