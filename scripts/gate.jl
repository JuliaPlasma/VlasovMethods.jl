# The short run of the figure drivers of the collision manuscripts, each driver with `--quick`, and
# of the drivers whose figures the other plotting functions draw, each in a process of its own,
# into a temporary directory.
#
#   julia --startup-file=no --project=scripts scripts/gate.jl
#
# A driver passes when it exits 0 within `BUDGET` seconds and writes each of its figures and each
# of its HDF5 files, and each HDF5 file carries
#
# - the attribute `commit`, equal to `git rev-parse HEAD` of this checkout,
# - the attribute `command`, equal to the arguments the gate passed to the driver as
#   `Base.shell_escape` quotes them,
# - the values of `--quick` in its option attributes, so that a driver that ignores `--quick`
#   fails here even where its full run fits the budget,
# - for the PD-LB figure drivers, the attribute `knots` of the driver's default knots:
#   `uniform` for `pd_lb_fig1_2.jl` and `tails8` for the others.
#
# Every driver that runs to its end must print its wall-clock time. `pd_lb_fig11.jl` must also
# print the relative error of the fourth cumulant at each of the first three steps, each below
# `5e-3`, where the quick run measures `1.0e-3` to `2.6e-3`, and its first step must solve the
# implicit midpoint rule to a relative residual below `1e-10`, where it measures `6.1e-14`.
# `pd_lb_fig7_8.jl` with `--quick` must start from the velocities that `DoubleMaxwellian` draws
# with the seed 2, and both records of `pd_lb_fig3_6.jl` from those that `ShiftedNormalV` draws
# with the seed 1, which each driver passes to the constructor.
#
# The figures of `pd_lb_fig1_2.jl` are checked as the PD-LB manuscript shows them, within bounds,
# and not to the number: the numbers of a run move as the package develops. Each record of a sweep
# must hold exactly the points that the driver does not print as a stop, and `stopped_at` exactly
# where it prints one, equal to the first. The quick run, on the driver's default uniform knots,
# must fit the exponent of figure 1 within `FIG1_EXPONENT`; its figure 2, six `N` up to 1778, is
# too short for its exponent to mean anything. The driver also runs once with its defaults, the
# manuscript's parameters and uniform knots, in about 20 s alone: each sweep must compute at least
# a quarter of its points, the run must stop at least once while K94 holds, so that the gate sees
# a point left out, and the fitted exponents must lie in `FIG1_EXPONENT` around the manuscript's
# `M⁻⁴` and in `FIG2_EXPONENT`, a variance that decreases with `N`, around its `1 / N`. The bounds
# hold at every seed from 1 to 20, so that a change that only changes the sample does not fail
# them: over these seeds the default run fits `3.34` to `3.50` and `0.21` to `1.19`, stops at
# `M = 25` at every seed and computes 5 to 12 of the 13 `N`; at the seed 1 of `--seed`, `3.36`
# and `0.76`, and 11 of the 13. With `--knots tails8` the exponent of figure 1 at the seed 1 is
# `0.071` (K184), outside `FIG1_EXPONENT`, so the gate checks no exponent on those knots.
#
# Five more runs check the edges of the drivers:
#
# - `pd_lb_fig11.jl` in an empty working directory, with `--runs-dir` and `--results-dir` two
#   levels below a directory that does not have them, the first level named with a space, and
#   with `GIT_DIR` naming a path that does not exist: both directories are created and hold its
#   files, the working directory stays empty, `commit` is `"unknown"`, and `command` quotes the
#   paths with the space;
# - `pd_lb_fig1_2.jl` with `--knots tails8` and `M ∈ {24, 3, 41}`, where `M = 3` leaves no core
#   cell beside the 8 tail cells on each side and throws an `ArgumentError`, which is not the
#   model's: it exits non-zero with that error and writes no figure 1;
# - `pd_lb_fig11.jl` with `--tolerance 1e-4`, below the relative errors of the quick run, which
#   are above `1.0e-3`: it prints the three relative errors and exits non-zero;
# - `pd_lb_fig7_8.jl` with 60 particles, the step `0.03` and `--seed 4`, where the projection is
#   not positive at a particle in a step before the final time: it exits non-zero with the
#   `DomainError`, writes no figure, and writes `pd_lb_fig7_8.hdf5` with `commit`, `command`, the
#   steps reached in `t` and `z`, `stopped_at` the time of the step after the last of them, and
#   the velocities of the seed 4 in the first column;
# - `pd_lb_fig11.jl` with `--runs-dir` below a regular file, which cannot be created: it exits
#   non-zero with an error that names the path given.
#
# The quick record of `pd_lb_fig11.jl` must hold the tolerance `0.05`.
#
# `lenard_bernstein.jl` runs with `--quick` across its five cases (`normal`, `shifted-normal`,
# `double-maxwellian`, `uniform`, `skewed-bimodal`) and five particle methods (`MPLB_METHODS`),
# plus pure B-spline runs (`--discretisation spline`, `MPLB_SPLINE_RUNS`) including the
# `skewed-bimodal` Mehler-kernel L² error and `κ₃`, `κ₄` cumulant decay verification, each in a
# process of its own. Each run must exit 0, print its wall-clock time, write its figures and
# animation (`MPLB_FIGURES` or `MPLB_SPLINE_FIGURES`) and its record with the quick parameters, its
# case, discretisation and method, and no `stopped_at`. The two particle runs of the shifted normal
# with a metriplectic method also print the rate check, which relaxes from temperature `1` to
# `T₀ = 2` at density `n₀ = 1`: the gate checks that the printed closed form and control are `2ν`
# and `ν`, that `rate_temperature` starts at `1`, that the fitted rate lies within `5 %` of the
# closed form, and that it lies more than `5 %` from the control. The other runs print no rate check
# and write no `_rate.md`. Edge checks verify `--frames 1`, invalid `--case`/`--method`/
# `--discretisation` and incompatible flag combinations (each exiting non-zero with `ArgumentError`
# and creating neither `--runs-dir` nor `--results-dir`), early projection `DomainError` and
# `--maxiters 1` solver non-convergence (recording `stopped_at`, writing no figure, exiting
# non-zero), and tight/loose rate tolerances.
#
# The checks of the quick runs hold at the quick seeds but depend on the sample. At the seed 1,
# the quick runs of `pd_lb_fig11.jl` and `pd_lb_fig7_8.jl` stop, and so does the quick
# `shifted-normal` run of `lenard_bernstein.jl` with `--method dougherty`; at the seed 2, the quick
# `normal` run stops. The gate runs them at the seeds 2, 2, 2 and 3. K274 and K252 of
# `KNOWN_ISSUES.md` record these stops, and K106 and K107 give the seeds at which the quick run of
# `pd_lb_fig3_6.jl` and the quick rate check of the shifted normal fail.
#
# The gate also includes `lenard_bernstein.jl` and `pd_lb_common.jl` directly to unit-check
# `fit_rate`, `flag_value`, `frame_slices`, `lb_options`, `march`, `pd_lb_options`, `nsteps`, and
# `spline_distribution`, and the two caps that the quick runs end before: `mehler_check` of a
# skewed-bimodal spline run to `t = 0.6` checks at `MEHLER_CHECK_TIME = 0.4`, with the result of
# the run to `0.4`, and `relax_frozen` at `T = 2` and the step `0.25` ends at
# `RATE_FINAL_TIME = 1`. The quick skewed-bimodal spline runs print and record
# (`mehler_check_time`) the time of the Mehler check, `t = 0.2`.
#
# `landau.jl` runs with `--quick --no-anim` across `pairwise`, `particle-spline`, and `spline`
# (`LANDAU_RUNS`, covering `bimaxwellian`, `bkw`, and `ring`), plus `--gamma 0 --rate-check` (for
# both `pairwise` and `spline`, checking aligned `T₁₁ − T₂₂`, rotated `T₁₁ − T₂₂`, and off-diagonal
# shear `T₁₂` decay rates against `8` and control `4`, and that the check writes `<stem>_rate.md`
# and `<stem>_rate.hdf5` and no record or figure of a run) and `--compare` (accuracy-vs-wall-clock
# comparison across all three methods, checking `particle-spline` rank stops at `(144, 289)` and
# `(144, 324)` and pure B-spline rows). Edge checks verify early non-convergence (`stopped_at`,
# `stop_reason`, no figure, non-zero exit), rate-check tolerance failure, `--plot-only` on a missing
# HDF5 record, and invalid CLI flags/combinations (both in-process on `landau_options` and as
# subprocesses, creating neither `--runs-dir` nor `--results-dir`). No word of the output or tables
# of `landau.jl`, of the Landau section of `docs/src/scripts/collisions.md`, or of the CHANGELOG
# entries that name `landau.jl` ranks one method above another: the gate fails on `faster`,
# `better`, `slower`, `cheaper`, `outperforms`, and `wins` in any case.
#
# The drivers outside the collision manuscripts, `analytic_quadratic.jl`, the four
# `bump_on_tail_*.jl` drivers, `landau_damping_1d1v.jl` and `vlasov_poisson.jl`, run with the small
# options of `SHORT_RUNS`; `landau_damping_1d1v.jl` has no options and runs at its default, in
# about 70 s alone. The bump-on-tail drivers run in the order in which each reads what an earlier
# one writes: training, then projections, then testing and train_hnn at once, each in a directory
# of its own, which holds, for all but training, a copy of what the driver before it holds in
# `--runs-dir`. Each must exit 0 and write into `--runs-dir` and `--results-dir` exactly the
# files that `SHORT_RUNS` lists, none of them empty. No script in `scripts/` may call a Makie
# function that builds a figure, an axis, a legend, a colorbar or a plot, or sets the limits of
# an axis. Each driver, included in a
# module of its own, must run nothing, so that the checkout's `runs/` and
# `results/` stay as they were, and must take the options of `DRIVER_DEFAULTS` without a flag.
# The gate also runs `test/plotting.jl` and `test/integration/makie_extension.jl` in the
# environment `test/`, and `docs/make.jl` in `docs/`, which must render the document; each must
# exit 0, and both environments must be instantiated.
#
# Up to `MAX_CONCURRENT_JOBS` (4) Julia child processes run at once, gated by `JOB_SEMAPHORE`
# with `OPENBLAS_NUM_THREADS=1` propagated to every child so BLAS threads do not oversubscribe
# across workers. Each child's `BUDGET` (1500 s) starts when that child launches after acquiring
# a semaphore slot, rather than while waiting in the queue. Projections waits for training, and
# testing and train_hnn wait for projections. The gate prints the size of each file and its own
# wall-clock time, and exits 1 when a check fails. Any driver still running when the gate exits
# is killed.

include(joinpath(@__DIR__, "pd_lb_common.jl"))

module MPLB
include(joinpath(@__DIR__, "lenard_bernstein.jl"))
end

module LandauDriver
include(joinpath(@__DIR__, "landau.jl"))
end

const ROOT = dirname(@__DIR__)
const BUDGET = 1500.0
const MIDPOINT_RESIDUAL = 1e-10
const EXPECTED_COMMIT = readchomp(`git -C $(ROOT) rev-parse HEAD`)

const LANDAU_SCRIPT = "landau.jl"
const LANDAU_RUNS = (
    ("pairwise", "bimaxwellian", -3.0),
    ("particle-spline", "bimaxwellian", -3.0),
    ("spline", "bimaxwellian", -3.0),
    ("pairwise", "bkw", -3.0),
    ("spline", "bkw", 0.0),
    ("pairwise", "ring", -3.0),
    ("spline", "ring", -3.0))
const LANDAU_FIGURES = ("initial_final", "conservation", "entropy", "moments")
const LANDAU_RATE = 8.0
const LANDAU_CONTROL = 4.0
# The rate-check tolerance of `scripts/landau.jl`, an empirical literal: see the comment on
# `tolerance` in `landau_options`.
const LANDAU_RATE_TOLERANCE = 0.02
const LANDAU_RATE_ROW = r"^  rate check \(([^)]+)\): λ = (\S+) \(closed (\S+), rel diff \S+\), rotated λ_diag = (\S+) \(rel diff \S+\), shear λ_T12 = (\S+) \(rel diff \S+\)$"m
const LANDAU_CONTROL_ROW = r"^  control: closed form with constant 4, (\S+), rel diff \S+ \(shear \S+\)$"m
# The arguments that `landau_options` refuses, and the start of the message of each refusal.
const LANDAU_REFUSED = [
    "--quick --method pairwise --rate-check" => "`--rate-check` requires Maxwell molecules (`--gamma 0`), and `--gamma` is `-3`",
    "--quick --method pairwise --gamma 0 --case bkw --rate-check" => "`--rate-check` requires `--case bimaxwellian`, and `--case` is `bkw`",
    "--quick --method pairwise --gamma 0 --rate-check --rate-check" => "`--rate-check` is given twice",
    "--quick --compare --gamma -3" => "`--compare` requires Maxwell molecules (`--gamma 0`), and `--gamma` is `-3`",
    "--quick --compare --case ring" => "`--compare` requires `--case bimaxwellian`, and `--case` is `ring`",
    "--quick --compare --rate-check" => "`--compare` and `--rate-check` cannot be combined",
    "--quick --compare --plot-only" => "`--compare` and `--plot-only` cannot be combined",
    "--quick --rate-check --plot-only" => "`--rate-check` and `--plot-only` cannot be combined",
    "--quick --method splines" => "unknown --method `splines`",
    "--quick --method pairwise --case maxwellian" => "unknown --case `maxwellian`"]
const COMPARE_QUICK = (lattice = [12, 20], ncell = [8, 15, 16], repeats = 3)
const COMPARE_PARTICLE_ROW = r"^\| (pairwise|particle-spline) \| (\d+) \| (\d+) \| (\d+) \| (holds|fails) \| ([^|]+) \| (\S+|stops, rank \d+) \| (\S+) \| (\S+) \| (\S+) \|$"
const COMPARE_SPLINE_ROW = r"^\| spline \| — \| (\d+) \| — \| — \| — \| (\S+) \| (\S+) \| (\S+) \| (\S+) \|$"
const RANKING = r"\b(faster|better|slower|cheaper|outperforms|wins)\b"i
const LANDAU_DOCS_HEADING = "## Unified Landau driver"

# The Makie names that build a figure, an axis, a legend, a colorbar or a plot, or set the
# limits of an axis, of which no script in `scripts/` may call one: the plotting functions of
# `VlasovMethodsMakieExt` draw every figure.
const MAKIE_CALL = r"^(?:Figure|Axis\w*|Legend|LineElement|Colorbar|axislegend|(?:lines|scatter|heatmap|contour|band|hist|barplot|hlines|vlines|text|[xy]?lims|limits)!?)$"

# The names of the calls in `source` that `MAKIE_CALL` matches, plain or qualified, as in
# `CairoMakie.lines!`. The parsed source holds no comment and no string text, so neither matches.
function makie_calls(source)
    hits = String[]
    walk(x) = nothing
    function walk(ex::Expr)
        if ex.head === :call
            f = ex.args[1]
            name = f isa Expr && f.head === :. && last(f.args) isa QuoteNode ?
                   last(f.args).value : f
            name isa Symbol && occursin(MAKIE_CALL, String(name)) &&
                push!(hits, String(name))
        end
        foreach(walk, ex.args)
    end
    walk(Meta.parseall(source))
    return hits
end

const BUMP_SHORT = ["--particles", "1000", "--final-time", "10.0"]
const BUMP_ID = "bump_on_tail_np1000_nh16_p3_dt0.1_T10.0_seed1234"
# The short run of each driver, and the files that it writes: `runs` into `--runs-dir` and
# `results` into `--results-dir`. `bump_on_tail_common.jl` is no driver: the other four include
# it.
const SHORT_RUNS = Dict(
    "analytic_quadratic.jl" => (args = ["--final-time", "1.0", "--saves", "10",
            "--particles", "100"],
        runs = ["analytic_full.h5", "analytic_ode_k5.h5", "analytic_pode_k20.h5"],
        results = ["item11_analytic_cotangent_spectrum.png",
            "item11_analytic_pod_spectrum.png", "item24_analytic_v.png",
            "item24_analytic_x.png", "item27_analytic_energy_drift.png"]),
    "bump_on_tail_training.jl" => (args = BUMP_SHORT, runs = [BUMP_ID * ".h5"],
        results = String[]),
    "bump_on_tail_projections.jl" => (args = BUMP_SHORT,
        runs = [BUMP_ID * "_projections.h5", BUMP_ID * "_vectorfield.h5"],
        results = ["item11_field_spectrum.png", "item11_particle_spectrum.png"]),
    "bump_on_tail_testing.jl" => (args = [BUMP_SHORT; "--samples"; "3"], runs = String[],
        results = ["growth_rates.csv",
            "item24_v2_kappa.png", "item24_v2_kappa_full.png", "item24_v2_time.png",
            "item24_v2_time_full.png", "item24_vmax_kappa.png", "item24_vmax_kappa_full.png",
            "item24_vmax_time.png", "item24_vmax_time_full.png", "item24_x2_kappa.png",
            "item24_x2_kappa_full.png", "item24_x2_time.png", "item24_x2_time_full.png",
            "item24_xmax_kappa.png", "item24_xmax_kappa_full.png", "item24_xmax_time.png",
            "item24_xmax_time_full.png", "item25_potential_error.png",
            "item25_potential_error_full.png", "item26_field_energy.png",
            "item26_field_energy_best.png", "item26_field_energy_worst.png",
            "item27_energy.png", "item27_energy_drift.png", "item27_energy_drift_kappa.png",
            "item28_growth_rate.png", "item29_particles_T_hfm.png",
            "item29_particles_T_rom.png", "item29_particles_T_rom_full.png",
            "item29_particles_t0.png"]),
    "bump_on_tail_train_hnn.jl" => (args = [BUMP_SHORT; "--epochs"; "5"], runs = String[],
        results = ["hnn_loss.png"]),
    "landau_damping_1d1v.jl" => (args = String[],
        runs = ["landau_damping_1d1v_nv1025.txt", "landau_damping_1d1v_nv2049.txt"],
        results = ["landau_damping_1d1v.png"]),
    "vlasov_poisson.jl" => (args = ["--npart", "1000", "--final-time", "2.0"],
        runs = ["vlasov_poisson.hdf5"], results = ["vlasov_poisson.png"]))
# The options of each driver without a flag, which no short run may change.
const BUMP_DEFAULTS = (
    dt = 0.1, final_time = 25.0, particles = 10_000, cells = 16, degree = 3, seed = 1234)
const DRIVER_DEFAULTS = Dict(
    "analytic_quadratic.jl" => (final_time = 100.0, saves = 1000, particles = 1000),
    "bump_on_tail_training.jl" => BUMP_DEFAULTS,
    "bump_on_tail_projections.jl" => (; BUMP_DEFAULTS..., particle_tolerance = 1e-9,
        field_tolerance = 1e-5),
    "bump_on_tail_testing.jl" => (; BUMP_DEFAULTS..., samples = 10),
    "bump_on_tail_train_hnn.jl" => (; BUMP_DEFAULTS..., m = 10, epochs = 1000,
        batchsize = 100, eta = 1e-4),
    "landau_damping_1d1v.jl" => NamedTuple(),
    "vlasov_poisson.jl" => (npart = 10000, ncells = 16, order = 3, tstep = 0.1,
        final_time = 20.0, seed = 1234))

const QUICK = Dict(
    "pd_lb_fig1_2.jl" => (figures = ["pd_lb_fig1.pdf", "pd_lb_fig2.pdf"],
        records = [
            "pd_lb_fig1.hdf5" =>
                (npart = 2000, nbasis = [24, 41, 78], seed = 1, knots = "uniform"),
            "pd_lb_fig2.hdf5" =>
                (sweep_npart = [100, 178, 316, 562, 1000, 1778], seed = 1,
                    knots = "uniform")]),
    "pd_lb_fig3_6.jl" => (
        figures = ["pd_lb_fig3.pdf", "pd_lb_fig4.pdf", "pd_lb_fig5.pdf", "pd_lb_fig6.pdf"],
        records = [
            "pd_lb_fig3_5.hdf5" =>
                (npart = 200, final_time = 0.05, seed = 1, knots = "tails8"),
            "pd_lb_fig6.hdf5" =>
                (npart = 200, final_time = 0.05, seed = 1, knots = "tails8")]),
    "pd_lb_fig7_8.jl" => (figures = ["pd_lb_fig7.pdf", "pd_lb_fig8.pdf"],
        records = ["pd_lb_fig7_8.hdf5" =>
            (npart = 200, final_time = 0.2, seed = 2, knots = "tails8")]),
    "pd_lb_fig9_10.jl" => (figures = ["pd_lb_fig9.pdf", "pd_lb_fig10.pdf"],
        records = ["pd_lb_fig9_10.hdf5" =>
            (tstep = 1e-3, final_time = 0.05, knots = "tails8")]),
    "pd_lb_fig11.jl" => (figures = ["pd_lb_fig11.pdf"],
        records = ["pd_lb_fig11.hdf5" =>
            (npart = 200, tstep = 1e-2, final_time = 0.1, seed = 2,
                tolerance = 0.05, knots = "tails8")]))

# The sweeps of `pd_lb_fig1_2.jl`: the dataset of the points and that of the values of each
# record, and the defaults of the driver, the manuscript's parameters.
const FIG12_SWEEPS = ("pd_lb_fig1.hdf5" => ("nbasis", "norm"),
    "pd_lb_fig2.hdf5" => ("npart", "variance"))
const FIG12_DEFAULTS = (npart = 100_000, nbasis = collect(24:78), sweep_nbasis = 41,
    sweep_npart = round.(Int, 10 .^ (2:0.25:5)), seed = 1)
# The bounds of the fitted exponents: figure 1 against the cell width, the manuscript's `M⁻⁴`,
# and figure 2 against `1 / N`, the manuscript's `1 / N`.
const FIG1_EXPONENT = (3.0, 5.0)
const FIG2_EXPONENT = (0.1, 2.0)

const CUMULANT_ROW = r"^  κ₄ at t = (\S+): run \S+, closed form \S+, relative error (\S+)$"

const MPLB_SCRIPT = "lenard_bernstein.jl"
const MPLB_QUICK = Dict(
    "normal" => (npart = 1000, nbasis = 41, final_time = 0.1, seed = 3),
    "shifted-normal" => (npart = 200, final_time = 0.05, seed = 2),
    "double-maxwellian" => (npart = 1000, final_time = 0.05, seed = 1),
    "uniform" => (npart = 200, tstep = 1e-3, final_time = 0.05, seed = 1),
    "skewed-bimodal" => (npart = 200, tstep = 1e-3, final_time = 0.05, seed = 1))
const MPLB_METHODS = ("lb", "clb", "rclb", "dougherty", "jeyakumar")
# The example of each case at its quick default seed, from which the records start, and that seed.
const MPLB_EXAMPLES = Dict(
    "normal" => (NormalDistribution(; seed = 3), 3),
    "shifted-normal" => (ShiftedNormalV((-5.0, 5.0), 2.0; seed = 2), 2),
    "double-maxwellian" =>
        (DoubleMaxwellian(; domain = (-5.0, 5.0), shift = 2.0, seed = 1), 1),
    "uniform" => (UniformDistribution((0.0, 1.0), (-2.0, 2.0); seed = 1), 1),
    "skewed-bimodal" => (SkewedBimodal(; seed = 1), 1))
# The files of `save_particle_diagnostics` and `save_spline_diagnostics`, after the stem and `_`.
const MPLB_FIGURES = ("initial_final_distribution.pdf", "projections_initial_final.pdf",
    "projections_initial.pdf", "projections_final.pdf", "projections.gif", "conservation.pdf",
    "entropy.pdf", "entropy_log.pdf", "moments.pdf")
const MPLB_SPLINE_RUNS = (
    ("skewed-bimodal", "dougherty"),
    ("skewed-bimodal", "jeyakumar"),
    ("normal", "dougherty"))
const MPLB_SPLINE_FIGURES = (
    "initial_final_distribution.pdf", "projections_initial_final.pdf",
    "projections_initial.pdf", "projections_final.pdf", "projections.gif", "conservation.pdf",
    "entropy.pdf", "moments.pdf", "evolution.gif")
const MPLB_RATE_TOLERANCE = 0.05
# The bounds of the driver's Mehler check (`MEHLER_*_TOLERANCE` in `scripts/lenard_bernstein.jl`),
# derived from the time, cell-width and domain-truncation errors in
# `scripts/collision_tolerances.jl`.
const MPLB_MEHLER_RATE_TOLERANCE = 1.5e-2
const MPLB_MEHLER_L2_TOLERANCE = 2.2e-4
const RATE_ROW = r"^  rate check: fitted λ = (\S+), closed form (\S+), relative difference \S+$"m
const CONTROL_ROW = r"^  control: the other form's rate (\S+), relative difference \S+$"m
const MEHLER_ROW = r"^  mehler check at t = (\S+): L2 error (\S+), κ₃ rate (\S+) \(closed (\S+), rel diff (\S+)\), κ₄ rate (\S+) \(closed (\S+), rel diff (\S+)\)$"m
const MEHLER_CONTROL_ROW = r"^  control: the other bracket's Mehler density, L2 error (\S+)$"m
const MPLB_REFUSED = [
    "--quick --case maxwellian" => "unknown --case `maxwellian`",
    "--quick --method landau" => "unknown --method `landau`",
    "--quick --discretisation spectral" => "unknown --discretisation `spectral`",
    "--quick --discretisation spline --method clb" => "`--discretisation spline` supports only `--method dougherty` or `jeyakumar`",
    "--quick --discretisation spline --case uniform" => "`--discretisation spline` does not support `--case uniform`"]

const FAILURES = String[]

function check(condition::Bool, message)
    condition || push!(FAILURES, message)
    @printf("  [%s] %s\n", condition ? "pass" : "FAIL", message)
    return condition
end

const MAX_CONCURRENT_JOBS = 4
const JOB_SEMAPHORE = Base.Semaphore(MAX_CONCURRENT_JOBS)
const SHUTTING_DOWN = Ref(false)

mutable struct GateJob
    script::String
    args::Vector{String}
    log::String
    runs::String
    results::String
    process::Union{Nothing, Base.Process}
    started_at::Float64
    status::Symbol
    task::Task
end

const ALL_JOBS = GateJob[]

# Queue a child process behind `semaphore` so at most `semaphore.sem_size` children run at once,
# propagate `OPENBLAS_NUM_THREADS=1`, and measure `budget` seconds from the moment the child
# actually launches after acquiring a slot.
function launch_job(script::AbstractString, args::AbstractVector{<:AbstractString},
        command::Cmd; dir::AbstractString = ROOT, runs::AbstractString = "",
        results::AbstractString = "", semaphore::Base.Semaphore = JOB_SEMAPHORE,
        budget::Real = BUDGET)
    log = tempname() * ".log"
    cmd = addenv(command, "OPENBLAS_NUM_THREADS" => "1")
    job = GateJob(String(script), String.(args), log, String(runs), String(results),
        nothing, NaN, :pending, current_task())
    push!(ALL_JOBS, job)
    job.task = @async begin
        Base.acquire(semaphore)
        stream = nothing
        try
            if SHUTTING_DOWN[]
                job.status = :cancelled
                return nothing
            end
            stream = open(log, "w")
            job.started_at = time()
            job.status = :running
            proc = run(pipeline(Cmd(cmd; dir); stdout = stream, stderr = stream);
                wait = false)
            job.process = proc
            status = timedwait(() -> process_exited(proc), Float64(budget); pollint = 0.2)
            if status === :timed_out
                kill(proc, Base.SIGKILL)
                wait(proc)
                job.status = :timed_out
            else
                wait(proc)
                job.status = :ok
            end
        finally
            proc = job.process
            proc !== nothing && process_running(proc) && kill(proc, Base.SIGKILL)
            stream !== nothing && isopen(stream) && close(stream)
            Base.release(semaphore)
        end
        return nothing
    end
    return job
end

# A driver started in its own process, its output going to `log`. `out` holds `runs` and `results`.
function start(script, args; out = mktempdir(), dir = ROOT, env = nothing,
        semaphore = JOB_SEMAPHORE, budget = BUDGET)
    full_args = [String.(args); "--runs-dir"; joinpath(out, "runs"); "--results-dir";
                 joinpath(out, "results")]
    command = `$(Base.julia_cmd()) --startup-file=no --project=$(joinpath(ROOT, "scripts"))
        $(joinpath(ROOT, "scripts", script)) $full_args`
    env === nothing || (command = addenv(command, env))
    return launch_job(script, full_args, command; dir, runs = joinpath(out, "runs"),
        results = joinpath(out, "results"), semaphore, budget)
end

# A driver that reads the files of the driver `previous` writes, started as `start` does in a
# directory of its own that holds a copy of them. Returns the job and the names of the copies, so
# that the files it writes are those its `runs` holds beyond them.
function start_after(script, args, previous)
    out = mktempdir()
    mkpath(joinpath(out, "runs"))
    copies = readdir(previous.runs)
    foreach(name -> cp(joinpath(previous.runs, name), joinpath(out, "runs", name)), copies)
    return start(script, args; out), copies
end

# A Julia process of the environment `project` of this checkout, in its root, with the arguments
# `args`; `name` names it in the checks of `finish`.
function start_julia(name, project, args; semaphore = JOB_SEMAPHORE, budget = BUDGET)
    command = `$(Base.julia_cmd()) --startup-file=no --project=$(joinpath(ROOT, project)) $args`
    return launch_job(name, String.(args), command; dir = ROOT, semaphore, budget)
end

# Waits for a driver to finish within its per-child `BUDGET` (measured from launch after acquiring
# a semaphore slot), and checks its exit status, 0 or not 0 where `fails`, and, where `timed`,
# that it printed its wall-clock time. Returns its output.
function finish(job::GateJob; fails = false, timed = true)
    wait(job.task)
    output = isfile(job.log) ? read(job.log, String) : ""
    proc = job.process
    finished = check(job.status === :ok, "$(job.script) finishes within $(BUDGET) s")
    exited = check(finished && proc !== nothing && success(proc) != fails,
        "$(job.script) exits $(fails ? "non-zero" : "0")")
    timed &&
        check(occursin(r"wall-clock time \d", output), "$(job.script) prints its wall-clock time")
    exited || print(output)
    return output
end

function check_record(path, args, parameters; report = check)
    report(isfile(path), "$(basename(path)) is written") || return false
    @printf("    %s: %d bytes\n", basename(path), filesize(path))
    try
        h5open(path, "r") do file
            attributes = HDF5.attrs(file)
            report(haskey(attributes, "commit") && attributes["commit"] == EXPECTED_COMMIT,
                "$(basename(path)) carries commit = $(EXPECTED_COMMIT)")
            command = Base.shell_escape(args...)
            report(haskey(attributes, "command") && attributes["command"] == command,
                "$(basename(path)) carries command = $(command)")
            for (key, value) in pairs(parameters)
                name = String(key)
                report(haskey(attributes, name) && attributes[name] == value,
                    "$(basename(path)) records $(name) = $(value)")
            end
        end
        return true
    catch err
        err isa InterruptException && rethrow()
        report(false,
            "$(basename(path)) at $(path) is readable HDF5: $(sprint(showerror, err))")
        return false
    end
end

function check_figure(path)
    check(isfile(path) && filesize(path) > 0, "$(basename(path)) is written") &&
        @printf("    %s: %d bytes\n", basename(path), filesize(path))
    return nothing
end

# The cell width of a cubic basis of `M` functions on the velocity domain, the `h` of figure 1.
cell_width(M) = (last(VELOCITY_DOMAIN) - first(VELOCITY_DOMAIN)) / (M - ORDER + 1)

# The slope `p` of the least-squares line through `(ln h, ln err)`, as `plot_convergence` fits it.
function fitted_exponent(h, err)
    lnh, lnerr = log.(h), log.(err)
    dh = lnh .- sum(lnh) / length(lnh)
    return sum(dh .* lnerr) / sum(abs2, dh)
end

# The record `name` of a sweep of `pd_lb_fig1_2.jl` in `runs`, against the points `points` that
# the driver was given and the stops that it printed in `output`: the record must hold the points
# that do not stop and no other, and `stopped_at` exactly where a point stops, equal to the first.
# Returns the points and the values that the record holds, empty where it is not written.
function check_sweep(runs, name, points, output)
    dataset, value = Dict(FIG12_SWEEPS)[name]
    path = joinpath(runs, name)
    isfile(path) || return Int[], Float64[]
    stop_row = Regex("^  $(dataset) = +(\\d+): the operator stops: ", "m")
    stops = [parse(Int, m[1]) for m in eachmatch(stop_row, output)]
    reached, values, stopped = try
        h5open(path, "r") do file
            attributes = HDF5.attrs(file)
            read(file[dataset]), read(file[value]), get(attributes, "stopped_at", nothing)
        end
    catch err
        err isa InterruptException && rethrow()
        check(false, "$(name) at $(path) is readable HDF5: $(sprint(showerror, err))")
        return Int[], Float64[]
    end
    check(reached == setdiff(points, stops),
        "$(name) holds the $(length(reached)) of the $(length(points)) values of $(dataset) " *
        "that do not stop, and leaves out $(stops)")
    check(stopped == (isempty(stops) ? nothing : first(stops)),
        "$(name) records stopped_at = $(stopped) where the first stop is $(first(stops, 1))")
    return reached, values
end

# The record of a run that stopped: the times `t` of the steps reached, `k * tstep` from `k = 0`,
# and `stopped_at`, the time of the step after the last of them, at or before the final time.
# Returns the number of times, 0 where the record is not written.
function check_stopped_steps(path, tstep, final_time)
    isfile(path) || return 0
    t, stopped = try
        h5open(path, "r") do file
            read(file["t"]), get(HDF5.attrs(file), "stopped_at", nothing)
        end
    catch err
        err isa InterruptException && rethrow()
        check(false,
            "$(basename(path)) at $(path) is readable HDF5: $(sprint(showerror, err))")
        return 0
    end
    n = length(t)
    check(
        n ≥ 1 && t ≈ collect(0:(n - 1)) .* tstep && stopped !== nothing &&
            isapprox(stopped, n * tstep; rtol = 1e-12) &&
            n ≤ nsteps(final_time, tstep),
        "$(basename(path)) records the $(n - 1) steps reached and stopped_at = $(stopped), " *
        "the step after them, before the final time $(final_time)")
    return n
end

# The times and the relative errors of the rows of the cumulant comparison in `output`.
function cumulant_rows(output)
    rows = filter(!isnothing, map(line -> match(CUMULANT_ROW, line), split(output, '\n')))
    times = [parse(Float64, row[1]) for row in rows]
    errors = [parse(Float64, row[2]) for row in rows]
    return times, errors
end

# The residual of the implicit midpoint rule `z₁ = z₀ + h v̇((z₀ + z₁) / 2)` over the first step
# of the record of `pd_lb_fig11.jl` at `path`, with `v̇` the right-hand side of `LenardBernstein`
# for the particles of the record on 41 basis functions, on the knots of its attribute `knots`
# built from its initial velocities `z₀`, relative to the largest change `|z₁ − z₀|`.
function midpoint_residual(path, tstep)
    z = h5read(path, "z")
    knots = h5open(file -> HDF5.attrs(file)["knots"], path, "r")
    dist = initialize!(ParticleDistribution(1, 1, size(z, 1)),
        DoubleMaxwellian(; domain = (-5.0, 5.0), shift = 2.0))
    model = LenardBernstein(dist,
        CollisionEntropy(velocity_distribution(knots, z[:, 1], 41)))
    problem = GeometricIntegrator(model, (0.0, tstep), tstep).equation
    v̇ = similar(z[:, 1])
    problem.equation.v(v̇, 0.0, (z[:, 1] .+ z[:, 2]) ./ 2, problem.parameters)
    return maximum(abs, z[:, 2] .- z[:, 1] .- tstep .* v̇) / maximum(abs, z[:, 2] .- z[:, 1])
end

# The Landau section of `docs/src/scripts/collisions.md`: from `LANDAU_DOCS_HEADING` to the next
# heading of its level, or to the end of the page; empty where the page has no such heading.
function landau_docs_section()
    lines = readlines(joinpath(ROOT, "docs", "src", "scripts", "collisions.md"))
    from = findfirst(==(LANDAU_DOCS_HEADING), lines)
    from === nothing && return ""
    to = findnext(line -> startswith(line, "## "), lines, from + 1)
    return join(lines[from:(to === nothing ? end : to - 1)], "\n")
end

# The entries of `CHANGELOG.md` that name `landau.jl`: each entry is a bullet at the start of a
# line, with the lines that continue it.
function landau_changelog_entries()
    entries = String[]
    for line in readlines(joinpath(ROOT, "CHANGELOG.md"))
        if startswith(line, "- ")
            push!(entries, line)
        elseif startswith(line, "  ") && !isempty(entries)
            entries[end] *= "\n" * line
        end
    end
    return filter(e -> occursin(r"landau\.jl", e), entries)
end

# The files of the checkout's own `runs` and `results`, where a driver writes without
# `--runs-dir` and `--results-dir`, each with its modification time.
function checkout_output()
    dirs = filter(isdir, [joinpath(ROOT, "runs"), joinpath(ROOT, "results")])
    return [(name, mtime(joinpath(dir, name))) for dir in dirs for name in readdir(dir)]
end

function load_driver_module(script::AbstractString)
    mod = Core.eval(@__MODULE__, :(module $(gensym(:Driver)) end))
    Base.include(mod, joinpath(@__DIR__, script))
    return mod
end

function run_unit_checks()
    println("the helpers of pd_lb_common.jl")
    let dirs = ["--runs-dir", mktempdir(), "--results-dir", mktempdir()],
        paper = (npart = 1000, tstep = 8e-4), quick = (npart = 200,)

        check(
            try
                pd_lb_options(["--quick", "--quick"]; paper, quick)
                false
            catch e
                e isa ArgumentError
            end,
            "`--quick` given twice throws an ArgumentError")
        isquick, options = pd_lb_options(dirs; paper, quick)
        check(!isquick && options.npart == 1000 && options.tstep == 8e-4,
            "without `--quick` the options are the manuscript's")
        isquick, options = pd_lb_options(["--quick"; dirs]; paper, quick)
        check(isquick && options.npart == 200 && options.tstep == 8e-4,
            "`--quick` replaces the options it names and keeps the others")
    end
    # `0.07 / 5e-3` is `14.000000000000002` in floating point, which the rounding takes to 14 steps
    check(
        nsteps(1.0, 8e-4) == 1250 && nsteps(5.0, 8e-4) == 6250 &&
            nsteps(1.0, 1e-4) == 10_000 &&
            nsteps(1.0, 5e-3) == 200 && nsteps(0.05, 8e-4) == 63 &&
            nsteps(0.1, 1e-2) == 10 &&
            nsteps(0.07, 5e-3) == 14,
        "nsteps gives 1250, 6250, 10000, 200, 63, 10 and 14 steps")
    check(
        nbasis(spline_distribution(41).basis) == 41 &&
            ncells(spline_distribution(41).basis) == 38,
        "41 cubic basis functions lie on 38 cells")
    let prev_dir = RUNS_DIR[], tmp = mktempdir()
        RUNS_DIR[] = tmp
        try
            p = write_record("bool_check.hdf5", (flag_t = true, flag_f = false); x = [1.0])
            h5open(p, "r") do f
                a = HDF5.attrs(f)
                check(
                    a["flag_t"] isa Integer && !(a["flag_t"] isa Bool) &&
                        a["flag_t"] == 1 &&
                        a["flag_f"] isa Integer && !(a["flag_f"] isa Bool) &&
                        a["flag_f"] == 0,
                    "write_record encodes Bool attributes as Int")
            end
        finally
            RUNS_DIR[] = prev_dir
            rm(tmp; recursive = true, force = true)
        end
    end

    println("the helpers of gate.jl")
    let tmp = mktempdir(), corrupt = joinpath(tmp, "truncated.hdf5")
        write(corrupt, zeros(UInt8, 4184))
        reports = Tuple{Bool, String}[]
        ok = check_record(corrupt, String[], NamedTuple();
            report = (cond, msg) -> (push!(reports, (cond, String(msg))); cond))
        rm(tmp; recursive = true, force = true)
        check(!ok && any(r -> !r[1] && occursin(corrupt, r[2]), reports),
            "check_record records a clean FAIL naming the path on a corrupt HDF5 file")
    end
    check(MAX_CONCURRENT_JOBS == 4 && JOB_SEMAPHORE.sem_size == 4,
        "gate.jl caps concurrent Julia subprocesses at 4 via JOB_SEMAPHORE")
    let sem = Base.Semaphore(2), peak = Threads.Atomic{Int}(0)
        t0 = time()
        batch = withenv("OPENBLAS_NUM_THREADS" => "8") do
            jobs_batch = [launch_job("cap_probe_$(i)", String[],
                              `/bin/sh -c 'sleep 0.5; printf "%s" "$OPENBLAS_NUM_THREADS"'`;
                              semaphore = sem, budget = 0.9) for i in 1:4]
            # Monitor semaphore concurrency while the batch runs.
            monitor = @async begin
                while any(j -> !istaskdone(j.task), jobs_batch)
                    cur = sem.curr_cnt
                    cur > peak[] && (peak[] = cur)
                    sleep(0.05)
                end
            end
            foreach(j -> wait(j.task), jobs_batch)
            wait(monitor)
            return jobs_batch
        end
        elapsed = time() - t0
        outs = [read(j.log, String) for j in batch]
        starts = sort([j.started_at for j in batch])
        check(
            all(j -> j.status === :ok && j.process !== nothing && success(j.process), batch) &&
                elapsed ≥ 0.9 && (starts[3] - starts[1]) ≥ 0.4,
            "launch_job throttles to semaphore size and starts each child timer after acquire")
        check(peak[] ≤ 2, "semaphore active count stayed within cap 2: peak=$(peak[])")
        check(all(==("1"), outs),
            "launch_job propagates OPENBLAS_NUM_THREADS=1 over parent env: $(outs)")
        hang = launch_job("timeout_probe", String[], `/bin/sh -c 'sleep 10'`;
            semaphore = sem, budget = 0.3)
        wait(hang.task)
        check(
            hang.status === :timed_out && hang.process !== nothing &&
                !process_running(hang.process),
            "launch_job kills a child that exceeds its per-child budget")
    end

    println("the rate fit of lenard_bernstein.jl")
    for (temperatures, where) in (([1.0, 2.0, 1.5], "reaches"), (
        [1.0, 2.5, 3.0], "crosses"))
        check(
            try
                MPLB.fit_rate([0.0, 1.0, 2.0], temperatures, 2.0)
                false
            catch e
                e isa ArgumentError
            end,
            "fit_rate throws an ArgumentError where the temperature $(where) T₀: $(temperatures)")
    end
    let t = collect(0:0.1:1), fitted = MPLB.fit_rate(t, 2.0 .- exp.(-3 .* t), 2.0)
        check(isapprox(fitted, 3.0; rtol = 1e-12),
            "fit_rate gives the rate 3 of T₀ − exp(−3 t): $(fitted)")
    end
    check(
        MPLB.flag_value(["--npart", "5", "--case"], "--case", "uniform") == "uniform" &&
            MPLB.flag_value(["--case", "uniform"], "--case", "shifted-normal") == "uniform",
        "flag_value takes the default where the flag is the last argument, and the value otherwise")
    let slices(n, nframes) =
            try
                MPLB.frame_slices(n, nframes)
            catch e
                e
            end
        check(
            slices(6, 101) == 1:6 && slices(6, 2) == [1, 6] && slices(6, 3) == [1, 4, 6] &&
                slices(6, 1) == [1] && slices(1, 1) == [1] &&
                slices(6, 0) isa ArgumentError,
            "frame_slices gives every slice, evenly spaced ones with the first and the last, or the " *
            "first alone for one frame, and throws an ArgumentError for none")
    end
    let options = (npart = 200, nbasis = 41, tstep = 8e-4, final_time = 3 * 8e-4, nu = 1.0),
        relaxed = MPLB.march(MPLB.CASES["shifted-normal"], DoughertyBracket(), options;
            record = "unused.hdf5")

        check(
            size(relaxed.z) == (200, 4) &&
                relaxed.final.particles.v[1, :] == relaxed.z[:, end] &&
                relaxed.initial.particles.v[1, :] == relaxed.z[:, 1] &&
                relaxed.z[:, end] != relaxed.z[:, 1],
            "march returns the initial particles at the first column of z and the final ones at " *
            "the last")
    end
    # The two caps of the transient window: the quick runs end before both, so only these reach
    # them. The skewed-bimodal spline run at its paper step to `t = 0.6` must check the Mehler
    # density at `MEHLER_CHECK_TIME = 0.4`, with the same result as the run to `t = 0.4`.
    let case = MPLB.CASES["skewed-bimodal"],
        options = (nbasis = 39, tstep = 2e-2, nu = 1.0),
        check_at(T) = MPLB.mehler_check(case.example,
            MPLB.march_spline(case, DoughertyBracket(), (; options..., final_time = T);
                record = "unused.hdf5"),
            "dougherty", "spline", options)

        long, short = check_at(0.6), check_at(MPLB.MEHLER_CHECK_TIME)
        check(
            long.t_check == short.t_check == MPLB.MEHLER_CHECK_TIME &&
                (long.L2, long.kappa3_rate, long.kappa4_rate) ==
                (short.L2, short.kappa3_rate, short.kappa4_rate),
            "mehler_check of a spline run to t = 0.6 checks at t = $(long.t_check) with the " *
            "result of the run to t = $(MPLB.MEHLER_CHECK_TIME)")
    end
    # The rate check at `T = 2` and the step `0.25` must stop at `RATE_FINAL_TIME = 1`, 4 steps.
    let initial = initial_distribution(MPLB_EXAMPLES["shifted-normal"][1], 200),
        run = MPLB.relax_frozen(initial, DoughertyBracket(),
            (nbasis = 41, nu = 1.0, final_time = 2.0, tstep = 0.25))

        check(
            length(run.t) == nsteps(MPLB.RATE_FINAL_TIME, 0.25) + 1 &&
                last(run.t) == MPLB.RATE_FINAL_TIME,
            "relax_frozen at T = 2 and h = 0.25 ends at t = $(last(run.t)) after " *
            "$(length(run.t) - 1) steps")
    end

    println("the options of lenard_bernstein.jl")
    for (args, refused) in MPLB_REFUSED
        edge_dir = mktempdir()
        runs, results = joinpath(edge_dir, "runs"), joinpath(edge_dir, "results")
        check(
            try
                MPLB.lb_options([split(args); "--runs-dir"; runs; "--results-dir"; results])
                false
            catch e
                e isa ArgumentError && occursin(refused, e.msg)
            end,
            "lb_options refuses $(args) with ArgumentError naming $(refused)")
        check(!ispath(runs) && !ispath(results), "it creates neither --runs-dir nor --results-dir")
    end

    println("the options and the rate check of landau.jl")
    for (args, refused) in LANDAU_REFUSED
        edge_dir = mktempdir()
        runs, results = joinpath(edge_dir, "runs"), joinpath(edge_dir, "results")
        check(
            try
                LandauDriver.landau_options([split(args); "--runs-dir"; runs;
                                             "--results-dir";
                                             results])
                false
            catch e
                e isa ArgumentError && startswith(e.msg, refused)
            end,
            "landau_options refuses $(args) with the ArgumentError $(refused)")
        check(!ispath(runs) && !ispath(results), "it creates neither --runs-dir nor --results-dir")
    end
    let rate = LandauDriver.rate_check("pairwise", 1.5)
        check(rate.difference ≤ 1.5 && !rate.passes,
            "the rate check fails at the tolerance 1.5, above the relative difference to its " *
            "control: $(rate.control_difference)")
    end
    let rate = LandauDriver.rate_check("spline", LANDAU_RATE_TOLERANCE)
        check(rate.passes && rate.shear_difference ≤ LANDAU_RATE_TOLERANCE,
            "the spline Maxwell-molecule rate check passes aligned and rotated shear T₁₂: " *
            "λ=$(rate.λ), λ_shear=$(rate.λ_shear)")
    end
    return nothing
end

function run_gate()
    # A driver still running when the gate exits, after an error of the gate itself, is killed.
    atexit() do
        SHUTTING_DOWN[] = true
        for job in ALL_JOBS
            proc = job.process
            proc !== nothing && process_running(proc) && kill(proc, Base.SIGKILL)
        end
    end

    # Each plotting driver included in a module of its own, which runs no `main`, so that the gate
    # reads its options without a flag; an include that ran one would write into the checkout.
    output_before_includes = checkout_output()
    driver_modules = [
        "analytic_quadratic.jl" => load_driver_module("analytic_quadratic.jl"),
        "bump_on_tail_training.jl" => load_driver_module("bump_on_tail_training.jl"),
        "bump_on_tail_projections.jl" => load_driver_module("bump_on_tail_projections.jl"),
        "bump_on_tail_testing.jl" => load_driver_module("bump_on_tail_testing.jl"),
        "bump_on_tail_train_hnn.jl" => load_driver_module("bump_on_tail_train_hnn.jl"),
        "landau_damping_1d1v.jl" => load_driver_module("landau_damping_1d1v.jl"),
        "vlasov_poisson.jl" => load_driver_module("vlasov_poisson.jl")]
    output_after_includes = checkout_output()
    driver_map = Dict(driver_modules)
    analytic_quadratic = driver_map["analytic_quadratic.jl"]
    landau_damping = driver_map["landau_damping_1d1v.jl"]

    jobs = [start(script, ["--quick"]) for script in sort!(collect(keys(QUICK)))]

    work = mktempdir()
    nested = joinpath(mktempdir(), "new dir", "deeper")
    stray = start("pd_lb_fig11.jl", ["--quick"]; out = nested, dir = work,
        env = "GIT_DIR" => joinpath(work, "no-such-git-dir"))
    sweeps = start("pd_lb_fig1_2.jl", String[])
    other = start("pd_lb_fig1_2.jl", [
        "--quick", "--knots", "tails8", "--nbasis", "24,3,41"])
    miss = start("pd_lb_fig11.jl", ["--quick", "--tolerance", "1e-4"])
    halt = start("pd_lb_fig7_8.jl",
        ["--quick", "--npart", "60", "--tstep", "0.03", "--seed", "4"])
    not_a_directory = joinpath(mktempdir(), "file")
    touch(not_a_directory)
    unmade = start("pd_lb_fig11.jl", ["--quick"]; out = joinpath(not_a_directory, "sub"))
    mplb = [start(MPLB_SCRIPT, ["--quick", "--case", case, "--method", method])
            for case in sort!(collect(keys(MPLB_QUICK)))
            for method in MPLB_METHODS]
    mplb_spline = [start(MPLB_SCRIPT,
                       ["--quick", "--discretisation", "spline",
                           "--case", case, "--method", method])
                   for (case, method) in MPLB_SPLINE_RUNS]
    single_frame = start(MPLB_SCRIPT,
        ["--quick", "--case", "uniform", "--method", "dougherty", "--frames", "1"])
    unknown_case = start(MPLB_SCRIPT, ["--quick", "--case", "maxwellian"])
    unknown_method = start(MPLB_SCRIPT, ["--quick", "--method", "landau"])
    unknown_disc = start(MPLB_SCRIPT, ["--quick", "--discretisation", "spectral"])
    bad_spline_method = start(MPLB_SCRIPT,
        ["--quick", "--discretisation", "spline", "--method", "clb"])
    bad_spline_case = start(MPLB_SCRIPT,
        ["--quick", "--discretisation", "spline", "--case", "uniform"])
    untolerant = [start(MPLB_SCRIPT, ["--quick", "--case", case, "--method", method,
                      "--tolerance", "0.05"])
                  for (case, method) in (("uniform", "dougherty"), (
        "shifted-normal", "clb"))]
    unsolved = start(MPLB_SCRIPT,
        ["--quick", "--case", "shifted-normal",
            "--method", "jeyakumar", "--npart", "1000",
            "--maxiters", "1"])
    tight = start(MPLB_SCRIPT,
        ["--quick", "--case", "shifted-normal",
            "--method", "dougherty", "--tolerance", "1e-3"])
    loose = start(MPLB_SCRIPT,
        ["--quick", "--case", "shifted-normal",
            "--method", "dougherty", "--tolerance", "1.5"])
    unbounded = start(MPLB_SCRIPT, ["--quick", "--method", "lb", "--maxiters", "5"])
    projected = start(MPLB_SCRIPT,
        ["--quick", "--case", "shifted-normal", "--method", "clb", "--npart", "1000",
            "--seed", "2"])
    landau = [start(LANDAU_SCRIPT,
                  ["--quick", "--method", method, "--case", case, "--gamma",
                      isinteger(gamma) ? string(Int(gamma)) : string(gamma), "--no-anim"])
              for (method, case, gamma) in LANDAU_RUNS]
    landau_rate_pairwise = start(LANDAU_SCRIPT,
        ["--quick", "--method", "pairwise", "--gamma", "0", "--rate-check", "--no-anim"])
    landau_rate_spline = start(LANDAU_SCRIPT,
        ["--quick", "--method", "spline", "--gamma", "0", "--rate-check", "--no-anim"])
    landau_stop = start(LANDAU_SCRIPT,
        split("--quick --method pairwise --case bimaxwellian --tstep 1e-2 --maxiters 1 --no-anim"))
    landau_tight = start(LANDAU_SCRIPT,
        split("--quick --method pairwise --gamma 0 --rate-check --tolerance 1e-4 --no-anim"))
    landau_missing_plot = start(LANDAU_SCRIPT,
        split("--quick --method pairwise --case bimaxwellian --plot-only --no-anim"))
    landau_bad_method = start(LANDAU_SCRIPT, ["--quick", "--method", "splines"])
    landau_bad_case = start(LANDAU_SCRIPT, ["--quick", "--case", "maxwellian"])
    landau_bad_compare_case = start(LANDAU_SCRIPT, [
        "--quick", "--compare", "--case", "ring"])
    compare = start(LANDAU_SCRIPT, ["--quick", "--compare"])

    # The drivers outside the collision manuscripts: three alone, and the four bump-on-tail drivers,
    # training first, then projections once training has exited 0, then testing and train_hnn once
    # projections has exited 0. `plotting_copies` holds the names of the files a driver of the chain
    # was given.
    plotting_jobs = Dict{String, GateJob}(script => start(script, SHORT_RUNS[script].args)
    for script in ("analytic_quadratic.jl", "landau_damping_1d1v.jl", "vlasov_poisson.jl"))
    plotting_copies = Dict{String, Vector{String}}()
    bump_chain = @async begin
        training = start("bump_on_tail_training.jl", SHORT_RUNS["bump_on_tail_training.jl"].args)
        plotting_jobs["bump_on_tail_training.jl"] = training
        wait(training.task)
        training.status === :ok && training.process !== nothing &&
        success(training.process) || return nothing
        projections, plotting_copies["bump_on_tail_projections.jl"] = start_after(
            "bump_on_tail_projections.jl", SHORT_RUNS["bump_on_tail_projections.jl"].args,
            training)
        plotting_jobs["bump_on_tail_projections.jl"] = projections
        wait(projections.task)
        projections.status === :ok && projections.process !== nothing &&
        success(projections.process) || return nothing
        for script in ("bump_on_tail_testing.jl", "bump_on_tail_train_hnn.jl")
            plotting_jobs[script], plotting_copies[script] = start_after(
                script, SHORT_RUNS[script].args, projections)
        end
        return nothing
    end
    # The tests of the plotting functions, with and without CairoMakie, and the docs build.
    test_program = "include(\"test/plotting.jl\"); include(\"test/integration/makie_extension.jl\")"
    plotting_tests = start_julia("the plotting test run", "test", ["-e", test_program])
    docs_build = start_julia("the docs build", "docs", ["docs/make.jl"])

    run_unit_checks()

    for job in jobs
        println(job.script)
        output = finish(job)
        expected = QUICK[job.script]
        foreach(name -> check_figure(joinpath(job.results, name)), expected.figures)
        records_ok = Dict(name =>
                              check_record(joinpath(job.runs, name), job.args, parameters)
        for (name, parameters) in expected.records)
        if job.script == "pd_lb_fig11.jl"
            times, errors = cumulant_rows(output)
            check(times == [0.01, 0.02, 0.03],
                "pd_lb_fig11.jl prints the relative error of κ₄ at t = 0.01, 0.02, 0.03: $(times)")
            check(!isempty(errors) && all(<(5e-3), errors),
                "pd_lb_fig11.jl's relative errors lie below 5e-3: $(errors)")
            record = joinpath(job.runs, "pd_lb_fig11.hdf5")
            if get(records_ok, "pd_lb_fig11.hdf5", false)
                residual = midpoint_residual(record, 1e-2)
                check(residual < MIDPOINT_RESIDUAL,
                    "the first step of pd_lb_fig11.jl solves the implicit midpoint rule: $(residual)")
            end
        elseif job.script == "pd_lb_fig7_8.jl" &&
               get(records_ok, "pd_lb_fig7_8.hdf5", false)
            drawn = initialize!(ParticleDistribution(1, 1, 200),
                DoubleMaxwellian(; domain = (-5.0, 5.0), shift = 2.0, seed = 2))
            z = h5read(joinpath(job.runs, "pd_lb_fig7_8.hdf5"), "z")
            check(z[:, 1] == drawn.particles.v[1, :],
                "pd_lb_fig7_8.jl starts from the velocities of the seed 2")
        elseif job.script == "pd_lb_fig3_6.jl"
            for record in ("pd_lb_fig3_5.hdf5", "pd_lb_fig6.hdf5")
                get(records_ok, record, false) || continue
                example = ShiftedNormalV((-5.0, 5.0), 2.0; seed = 1)
                drawn = initialize!(ParticleDistribution(1, 1, 200), example)
                z = h5read(joinpath(job.runs, record), "z")
                check(z[:, 1] == drawn.particles.v[1, :],
                    "$(record) starts from the velocities of the seed 1")
            end
        elseif job.script == "pd_lb_fig1_2.jl"
            quick = Dict(expected.records)
            M, norms = check_sweep(
                job.runs, "pd_lb_fig1.hdf5", quick["pd_lb_fig1.hdf5"].nbasis,
                output)
            check_sweep(job.runs, "pd_lb_fig2.hdf5", quick["pd_lb_fig2.hdf5"].sweep_npart, output)
            if length(M) ≥ 2
                p = fitted_exponent(cell_width.(M), norms)
                check(FIG1_EXPONENT[1] ≤ p ≤ FIG1_EXPONENT[2],
                    "the exponent of figure 1 lies in $(FIG1_EXPONENT): $(p)")
            end
        end
    end

    println("pd_lb_fig11.jl in an empty working directory, outside a git checkout")
    finish(stray)
    check(isempty(readdir(work)), "the working directory stays empty: $(readdir(work))")
    check(isfile(joinpath(stray.results, "pd_lb_fig11.pdf")),
        "--results-dir is created and holds the figure")
    if check(isfile(joinpath(stray.runs, "pd_lb_fig11.hdf5")),
        "--runs-dir is created and holds the record")
        stray_path = joinpath(stray.runs, "pd_lb_fig11.hdf5")
        try
            commit, command = h5open(stray_path, "r") do file
                a = HDF5.attrs(file)
                get(a, "commit", nothing), get(a, "command", nothing)
            end
            check(commit == "unknown", "commit is \"unknown\" outside a git checkout, got $(commit)")
            check(command == Base.shell_escape(stray.args...) && occursin("'", command),
                "command quotes the paths with a space: $(command)")
        catch err
            err isa InterruptException && rethrow()
            check(false,
                "pd_lb_fig11.hdf5 at $(stray_path) is readable HDF5: $(sprint(showerror, err))")
        end
    end

    println("pd_lb_fig1_2.jl with the manuscript's parameters")
    output = finish(sweeps)
    check(occursin("the operator stops: ", output), "a point stops and is left out of its figure")
    for (name, figure, h, bounds, parameters) in (
        ("pd_lb_fig1.hdf5", "pd_lb_fig1.pdf", cell_width, FIG1_EXPONENT,
        (; FIG12_DEFAULTS.npart, FIG12_DEFAULTS.nbasis)),
        ("pd_lb_fig2.hdf5", "pd_lb_fig2.pdf", N -> 1 / N, FIG2_EXPONENT,
        (; FIG12_DEFAULTS.sweep_nbasis, FIG12_DEFAULTS.sweep_npart)))
        # the last parameter holds the points of the sweep
        points = last(parameters)
        check_figure(joinpath(sweeps.results, figure))
        check_record(joinpath(sweeps.runs, name), sweeps.args,
            (; parameters..., seed = FIG12_DEFAULTS.seed, knots = "uniform"))
        reached, values = check_sweep(sweeps.runs, name, points, output)
        check(4 * length(reached) ≥ length(points),
            "$(name) computes at least a quarter of its $(length(points)) points: $(length(reached))")
        length(reached) ≥ 2 || continue
        p = fitted_exponent(h.(reached), values)
        check(bounds[1] ≤ p ≤ bounds[2], "the exponent of $(figure) lies in $(bounds): $(p)")
    end

    println("pd_lb_fig1_2.jl with a basis too small for the spline")
    output = finish(other; fails = true, timed = false)
    check(
        occursin(
            "ArgumentError: 3 basis functions leave no core cell beside 8 tail cells on each side",
            output),
        "it stops with the ArgumentError of the tails8 knots")
    check(!isfile(joinpath(other.results, "pd_lb_fig1.pdf")), "pd_lb_fig1.pdf is not written")

    println("pd_lb_fig11.jl with a tolerance below its relative errors")
    output = finish(miss; fails = true)
    times, _ = cumulant_rows(output)
    check(times == [0.01, 0.02, 0.03], "it prints the three relative errors: $(times)")

    println("pd_lb_fig7_8.jl with a run that the projection stops")
    output = finish(halt; fails = true, timed = false)
    check(occursin("DomainError", output), "it stops with the DomainError of the projection")
    foreach(name -> check(!isfile(joinpath(halt.results, name)), "$(name) is not written"),
        ["pd_lb_fig7.pdf", "pd_lb_fig8.pdf"])
    check_record(joinpath(halt.runs, "pd_lb_fig7_8.hdf5"), halt.args,
        (npart = 60, tstep = 0.03, seed = 4))
    let record = joinpath(halt.runs, "pd_lb_fig7_8.hdf5"),
        n = check_stopped_steps(record, 0.03, QUICK["pd_lb_fig7_8.jl"].records[1][2].final_time)

        if n ≥ 1
            drawn = initialize!(ParticleDistribution(1, 1, 60),
                DoubleMaxwellian(; domain = (-5.0, 5.0), shift = 2.0, seed = 4))
            z = h5read(record, "z")
            check(size(z) == (60, n), "it records the velocities of each step: z of size $(size(z))")
            check(z[:, 1] == drawn.particles.v[1, :], "it records the velocities of the seed 4 first")
        end
    end

    println("pd_lb_fig11.jl with a --runs-dir that cannot be created")
    output = finish(unmade; fails = true, timed = false)
    check(occursin("--runs-dir `$(unmade.runs)` cannot be created", output),
        "it names the path given: $(unmade.runs)")

    for job in mplb
        case, method = job.args[3], job.args[5]
        println("$(job.script) --case $(case) --method $(method)")
        run_output = finish(job)
        run_stem = "lenard_bernstein_$(case)_$(method)"
        foreach(name -> check_figure(joinpath(job.results, "$(run_stem)_$(name)")),
            MPLB_FIGURES)
        run_record = joinpath(job.runs, run_stem * ".hdf5")
        check_record(run_record, job.args, (; MPLB_QUICK[case]..., case, method)) ||
            continue
        check(!h5open(file -> haskey(HDF5.attrs(file), "stopped_at"), run_record, "r"),
            "$(run_stem).hdf5 records no stopped_at")
        if method == "dougherty"
            local example, seed = MPLB_EXAMPLES[case]
            local z = h5read(run_record, "z")
            local drawn = initialize!(ParticleDistribution(1, 1, size(z, 1)), example)
            check(z[:, 1] == drawn.particles.v[1, :],
                "$(run_stem).hdf5 starts from the velocities of the seed $(seed)")
        end
        if !(case == "shifted-normal" && method in ("dougherty", "jeyakumar"))
            check(
                match(RATE_ROW, run_output) === nothing &&
                    !isfile(joinpath(job.results, run_stem * "_rate.md")),
                "it runs no rate check")
            continue
        end
        check_figure(joinpath(job.results, run_stem * "_rate.md"))
        rate = match(RATE_ROW, run_output)
        control = match(CONTROL_ROW, run_output)
        check(rate !== nothing && control !== nothing, "it prints the rate check and its control") ||
            continue
        fitted, closed = parse.(Float64, rate.captures)
        alternative_closed = parse(Float64, control[1])
        expected, alternative = method == "dougherty" ? (2.0, 1.0) : (1.0, 2.0)
        rate_temperature = h5read(run_record, "rate_temperature")
        check(isapprox(first(rate_temperature), 1.0; rtol = 1e-12),
            "the rate check starts at the temperature 1: $(first(rate_temperature))")
        check(
            isapprox(closed, expected; rtol = 1e-5) &&
                isapprox(alternative_closed, alternative; rtol = 1e-5),
            "the closed form is $(expected) and the control $(alternative): " *
            "it prints $(closed) and $(alternative_closed)")
        difference = abs(fitted - expected) / expected
        check(difference ≤ MPLB_RATE_TOLERANCE,
            "the fitted rate $(fitted) lies within 5 % of the closed form: $(difference)")
        control_difference = abs(fitted - alternative) / alternative
        check(control_difference > MPLB_RATE_TOLERANCE,
            "the fitted rate lies more than 5 % from the control: $(control_difference)")
    end

    for (job, (case, method)) in zip(mplb_spline, MPLB_SPLINE_RUNS)
        println("$(job.script) --discretisation spline --case $(case) --method $(method)")
        run_output = finish(job)
        run_stem = "lenard_bernstein_$(case)_$(method)_spline"
        foreach(name -> check_figure(joinpath(job.results, "$(run_stem)_$(name)")),
            MPLB_SPLINE_FIGURES)
        run_record = joinpath(job.runs, run_stem * ".hdf5")
        check_record(run_record, job.args,
            (discretisation = "spline", case = case, method = method)) || continue
        check(!h5open(file -> haskey(HDF5.attrs(file), "stopped_at"), run_record, "r"),
            "$(run_stem).hdf5 records no stopped_at")
        if case == "skewed-bimodal"
            m = match(MEHLER_ROW, run_output)
            if check(m !== nothing, "it prints the Mehler L² and κ₃/κ₄ cumulant check")
                t_check, l2, r3, c3, d3, r4, c4, d4 = parse.(Float64, m.captures)
                # The quick spline run ends at `t = 0.2`, inside the window of the check.
                check(
                    t_check == 0.2 &&
                        h5open(f -> HDF5.attrs(f)["mehler_check_time"], run_record, "r") ==
                        t_check,
                    "it prints and records the time of the Mehler check, t = 0.2: $(t_check)")
                check(l2 < MPLB_MEHLER_L2_TOLERANCE,
                    "Mehler L² error $(l2) lies below $(MPLB_MEHLER_L2_TOLERANCE)")
                check(d3 ≤ MPLB_MEHLER_RATE_TOLERANCE && d4 ≤ MPLB_MEHLER_RATE_TOLERANCE,
                    "κ₃ rate $(r3) (closed $(c3), diff $(d3)) and κ₄ rate $(r4) (closed $(c4), " *
                    "diff $(d4)) lie within $(MPLB_MEHLER_RATE_TOLERANCE)")
            end
            c = match(MEHLER_CONTROL_ROW, run_output)
            if check(c !== nothing, "it prints the Mehler L² control")
                control_l2 = parse(Float64, c[1])
                check(control_l2 ≥ MPLB_MEHLER_L2_TOLERANCE,
                    "the control's Mehler L² error $(control_l2) is not below " *
                    "$(MPLB_MEHLER_L2_TOLERANCE)")
            end
        end
    end

    println("$(MPLB_SCRIPT) --case uniform --method dougherty with --frames 1")
    finish(single_frame)
    foreach(MPLB_FIGURES) do name
        stem = "lenard_bernstein_uniform_dougherty"
        check_figure(joinpath(single_frame.results, "$(stem)_$(name)"))
    end

    for (job, expected_msg) in (
        (unknown_case, "ArgumentError: unknown --case `maxwellian`"),
        (unknown_method, "ArgumentError: unknown --method `landau`"),
        (unknown_disc, "ArgumentError: unknown --discretisation `spectral`"),
        (bad_spline_method,
        "ArgumentError: `--discretisation spline` supports only `--method dougherty` or `jeyakumar`"),
        (bad_spline_case, "ArgumentError: `--discretisation spline` does not support"))
        println("$(job.script) $(join(job.args[1:end-4], " "))")
        edge_output = finish(job; fails = true, timed = false)
        check(occursin(expected_msg, edge_output),
            "it stops with $(expected_msg)")
        check(!ispath(job.runs) && !ispath(job.results),
            "it creates neither --runs-dir nor --results-dir")
    end

    for job in untolerant
        println("$(MPLB_SCRIPT) $(join(job.args[2:5], " ")) with --tolerance, which only the " *
                "rate check takes")
        edge_output = finish(job; fails = true, timed = false)
        check(occursin("ArgumentError: unknown argument `--tolerance`", edge_output),
            "it stops with the ArgumentError that names --tolerance")
        check(!ispath(job.runs) && !ispath(job.results),
            "it creates neither --runs-dir nor --results-dir")
    end

    println("$(MPLB_SCRIPT) with a collision midpoint solve that does not converge")
    let unsolved_output = finish(unsolved; fails = true, timed = false),
        stem = "lenard_bernstein_shifted-normal_jeyakumar",
        record = joinpath(unsolved.runs, stem * ".hdf5")

        check(
            occursin("the collision midpoint iteration did not converge", unsolved_output),
            "it stops with the error of the collision midpoint solve")
        foreach(
            name -> check(!isfile(joinpath(unsolved.results, "$(stem)_$(name)")),
                "$(stem)_$(name) is not written"),
            MPLB_FIGURES)
        check_record(record, unsolved.args, (npart = 1000,))
        n = check_stopped_steps(record, 8e-4, MPLB_QUICK["shifted-normal"].final_time)
        if n ≥ 1
            z = h5read(record, "z")
            check(size(z) == (1000, n), "it records the velocities of each step: z of size $(size(z))")
            check(
                h5open(
                    file -> haskey(file, "rate_t") &&
                            length(read(file, "rate_t")) == 64 &&
                            length(read(file, "rate_temperature")) == 64,
                    record,
                    "r"),
                "it records the 64 samples of its rate check")
        end
    end

    for (job, condition) in ((tight, "closed form"), (loose, "control"))
        println("$(MPLB_SCRIPT) with $(join(job.args[1:7], " ")), where the $(condition) fails")
        edge_output = finish(job; fails = true)
        check(occursin("the rate check fails at the tolerance", edge_output),
            "it says that the rate check fails")
        stem = "lenard_bernstein_shifted-normal_dougherty"
        foreach(name -> check_figure(joinpath(job.results, "$(stem)_$(name)")), MPLB_FIGURES)
        check(isfile(joinpath(job.runs, stem * ".hdf5")), "$(stem).hdf5 is written")
    end

    println("$(MPLB_SCRIPT) --method lb with --maxiters, which only the metriplectic methods take")
    let edge_output = finish(unbounded; fails = true, timed = false)
        check(occursin("ArgumentError: unknown argument `--maxiters`", edge_output),
            "it stops with the ArgumentError that names --maxiters")
        check(!ispath(unbounded.runs) && !ispath(unbounded.results),
            "it creates neither --runs-dir nor --results-dir")
    end

    println("$(MPLB_SCRIPT) --case shifted-normal --method clb with a run that the projection stops")
    let projected_output = finish(projected; fails = true, timed = false),
        stem = "lenard_bernstein_shifted-normal_clb",
        record = joinpath(projected.runs, stem * ".hdf5")

        check(occursin("DomainError", projected_output),
            "it stops with the DomainError of the projection")
        foreach(
            name -> check(!isfile(joinpath(projected.results, "$(stem)_$(name)")),
                "$(stem)_$(name) is not written"),
            MPLB_FIGURES)
        check_record(record, projected.args, (npart = 1000, seed = 2))
        check_stopped_steps(record, 8e-4, MPLB_QUICK["shifted-normal"].final_time)
    end

    # The text that `RANKING` must not match: each driver's output and table, the docs section and
    # the CHANGELOG entries.
    ranked_texts = Pair{String, String}[]

    for (job, (method, case, gamma)) in zip(landau, LANDAU_RUNS)
        gtag = isinteger(gamma) ? string(Int(gamma)) : string(gamma)
        println("$(LANDAU_SCRIPT) --method $(method) --case $(case) --gamma $(gtag)")
        run_output = finish(job)
        push!(ranked_texts, "the output of $(LANDAU_SCRIPT) --method $(method) --case $(case)" =>
            run_output)
        stem = "landau_$(case)_$(method)_gamma$(gtag)"
        record = joinpath(job.runs, stem * ".hdf5")
        record_ok = check_record(record, job.args,
            (method = method, case = case, gamma = gamma, rate_check = 0,
                is_pure_spline = Int(method == "spline")))
        check(!occursin("rate check", run_output), "it prints no rate check without --rate-check")
        foreach(name -> check_figure(joinpath(job.results, "$(stem)_$(name).pdf")),
            LANDAU_FIGURES)
        summary_md = joinpath(job.results, "landau_summary.md")
        check_figure(summary_md)
        isfile(summary_md) &&
            push!(ranked_texts, "landau_summary.md ($(method)/$(case))" =>
                read(summary_md, String))
        record_ok &&
            check(!h5open(file -> haskey(HDF5.attrs(file), "stopped_at"), record, "r"),
                "$(stem).hdf5 records no stopped_at")
    end

    for (job, method) in ((landau_rate_pairwise, "pairwise"), (
        landau_rate_spline, "spline"))
        println("$(LANDAU_SCRIPT) --method $(method) --gamma 0 --rate-check")
        rate_output = finish(job)
        stem = "landau_bimaxwellian_$(method)_gamma0"
        record = joinpath(job.runs, stem * "_rate.hdf5")
        table = joinpath(job.results, stem * "_rate.md")

        push!(ranked_texts, "the output of the rate check ($(method))" => rate_output)
        foreach(
            name -> check(!isfile(joinpath(job.results, "$(stem)_$(name).pdf")),
                "the rate check runs no time integration: $(stem)_$(name).pdf is not written"),
            LANDAU_FIGURES)
        check(!isfile(joinpath(job.runs, stem * ".hdf5")),
            "the rate check runs no time integration: $(stem).hdf5 is not written")
        check_figure(table)
        isfile(table) &&
            push!(ranked_texts, "the rate table ($(method))" => read(table, String))
        record_ok = check_record(record, job.args, (
            method = method, gamma = 0.0, rate_check = 1))
        rate = match(LANDAU_RATE_ROW, rate_output)
        control = match(LANDAU_CONTROL_ROW, rate_output)
        if check(rate !== nothing && control !== nothing, "it prints the rate check and its control")
            λ, closed, λ_rot, λ_shear = parse.(Float64, rate.captures[2:5])
            alternative = parse(Float64, control[1])
            check(
                isapprox(closed, LANDAU_RATE; rtol = 1e-8) &&
                    isapprox(alternative, LANDAU_CONTROL; rtol = 1e-8),
                "the closed form is 8 and the control 4: it prints $(closed) and $(alternative)")
            difference = abs(λ - LANDAU_RATE) / LANDAU_RATE
            rot_diff = abs(λ_rot - LANDAU_RATE) / LANDAU_RATE
            shear_diff = abs(λ_shear - LANDAU_RATE) / LANDAU_RATE
            check(
                difference ≤ LANDAU_RATE_TOLERANCE &&
                    rot_diff ≤ LANDAU_RATE_TOLERANCE &&
                    shear_diff ≤ LANDAU_RATE_TOLERANCE,
                "aligned ($(λ)), rotated ($(λ_rot)), and shear T₁₂ ($(λ_shear)) rates lie within 2 % of 8")
            control_difference = abs(λ - LANDAU_CONTROL) / LANDAU_CONTROL
            shear_control_diff = abs(λ_shear - LANDAU_CONTROL) / LANDAU_CONTROL
            check(
                control_difference > LANDAU_RATE_TOLERANCE &&
                    shear_control_diff > LANDAU_RATE_TOLERANCE,
                "aligned and shear rates lie more than 2 % from control 4")
            record_ok && check(
                h5open(record, "r") do file
                    a = HDF5.attrs(file)
                    isapprox(a["rate_measured"], λ; rtol = 1e-6) &&
                        isapprox(a["rate_shear_measured"], λ_shear; rtol = 1e-6)
                end,
                "$(stem)_rate.hdf5 records the measured aligned and shear rates")
        end
    end

    println("$(LANDAU_SCRIPT) with a step that does not converge")
    let stop_output = finish(landau_stop; fails = true),
        stem = "landau_bimaxwellian_pairwise_gamma-3",
        record = joinpath(landau_stop.runs, stem * ".hdf5")

        check(
            occursin("STOPPED at step", stop_output) &&
                occursin("stopped early", stop_output),
            "it reports the early stop and exits non-zero")
        foreach(
            name -> check(!isfile(joinpath(landau_stop.results, "$(stem)_$(name).pdf")),
                "$(stem)_$(name).pdf is not written"),
            LANDAU_FIGURES)
        check_record(record, landau_stop.args, (
            method = "pairwise", ncell = 8, tstep = 1e-2))
        n = check_stopped_steps(record, 1e-2, 10 * 1e-2)
        if n ≥ 1
            reason = h5open(file -> get(HDF5.attrs(file), "stop_reason", ""), record, "r")
            check(!isempty(reason), "$(stem).hdf5 records a non-empty stop_reason: $(reason)")
            v = h5read(record, "v")
            check(size(v) == (2, 16^2, n),
                "it records the velocities of each step: v of size $(size(v))")
        end
    end

    println("$(LANDAU_SCRIPT) with a rate check below its relative difference")
    let tight_output = finish(landau_tight; fails = true),
        stem = "landau_bimaxwellian_pairwise_gamma0"

        check(occursin("the rate check fails at the tolerance", tight_output),
            "it says that the rate check fails")
        check_figure(joinpath(landau_tight.results, stem * "_rate.md"))
        check(isfile(joinpath(landau_tight.runs, stem * "_rate.hdf5")),
            "$(stem)_rate.hdf5 is written")
        check(!isfile(joinpath(landau_tight.runs, stem * ".hdf5")),
            "the rate check runs no time integration: $(stem).hdf5 is not written")
    end

    println("$(LANDAU_SCRIPT) --plot-only with a missing HDF5 record")
    let po_output = finish(landau_missing_plot; fails = true, timed = false)
        check(occursin("HDF5 record not found for --plot-only", po_output),
            "it reports the missing HDF5 record cleanly")
    end

    for (job, expected_msg) in (
        (landau_bad_method, "ArgumentError: unknown --method `splines`"),
        (landau_bad_case, "ArgumentError: unknown --case `maxwellian`"),
        (landau_bad_compare_case,
        "ArgumentError: `--compare` requires `--case bimaxwellian`, and `--case` is `ring`"))
        println("$(LANDAU_SCRIPT) invalid CLI $(join(job.args[1:end-4], " "))")
        edge_output = finish(job; fails = true, timed = false)
        check(occursin(expected_msg, edge_output), "it stops with $(expected_msg)")
        check(!ispath(job.runs) && !ispath(job.results),
            "it creates neither --runs-dir nor --results-dir")
    end

    println("$(LANDAU_SCRIPT) --compare")
    let compare_output = finish(compare),
        table = joinpath(compare.results, "landau_compare.md")

        push!(ranked_texts, "the output of $(LANDAU_SCRIPT) --compare" => compare_output)
        foreach(name -> check_figure(joinpath(compare.results, name)),
            ["landau_compare_pairwise.pdf", "landau_compare_particle-spline.pdf",
                "landau_compare_spline.pdf"])
        check_record(joinpath(compare.runs, "landau_compare.hdf5"), compare.args, COMPARE_QUICK)
        check_figure(table)
        if isfile(table)
            text = read(table, String)
            push!(ranked_texts, "the comparison's table" => text)
            lines = split(text, '\n')
            prows = filter(!isnothing, map(line -> match(COMPARE_PARTICLE_ROW, line), lines))
            srows = filter(!isnothing, map(line -> match(COMPARE_SPLINE_ROW, line), lines))
            psizes = Set((row[1], parse(Int, row[2]), parse(Int, row[3])) for row in prows)
            expected_p = Set((method, n^2, (ncell + 2)^2)
            for method in ("pairwise", "particle-spline")
            for n in COMPARE_QUICK.lattice for ncell in COMPARE_QUICK.ncell)
            ssizes = Set(parse(Int, row[1]) for row in srows)
            expected_s = Set((ncell + 2)^2 for ncell in COMPARE_QUICK.ncell)
            check(length(prows) == length(expected_p) && psizes == expected_p,
                "the table holds one particle row per method, lattice and cell count: $(length(prows)) rows")
            check(length(srows) == length(expected_s) && ssizes == expected_s,
                "the table holds one pure spline row per cell count: $(length(srows)) rows")
            wrong = String[]
            stopped = Set{Tuple{Int, Int}}()
            for row in prows
                N, M, dN = parse.(Int, row.captures[2:4])
                closed = parse(Float64, row[8])
                verdict = 2N ≥ M - 1 ? "holds" : "fails"
                dN == 2N && row[5] == verdict || push!(wrong, "$(row.match): rank")
                isapprox(closed, -LANDAU_RATE; atol = 1e-4) ||
                    push!(wrong, "$(row.match): closed")
                row[6] == "yes" || push!(wrong, "$(row.match): support")
                stop = match(r"^stops, rank (\d+)$", row[7])
                if stop !== nothing
                    push!(stopped, (N, M))
                    row[1] == "particle-spline" && parse(Int, stop[1]) < M - 1 &&
                    row[9] == row[10] == "—" ||
                        push!(wrong, "$(row.match): stop")
                    continue
                end
                measured, err = parse.(Float64, (row[7], row[9]))
                isapprox(err, abs(measured + LANDAU_RATE) / LANDAU_RATE; rtol = 5e-3, atol = 2e-5) ||
                    push!(wrong, "$(row.match): error")
                occursin(r"^[+-]", row[7]) || push!(wrong, "$(row.match): sign")
            end
            for row in srows
                measured, closed, err = parse.(Float64, (row[2], row[3], row[4]))
                isapprox(closed, -LANDAU_RATE; atol = 1e-4) ||
                    push!(wrong, "$(row.match): spline closed")
                isapprox(err, abs(measured - closed) / abs(closed); rtol = 5e-3, atol = 2e-5) ||
                    push!(wrong, "$(row.match): spline error")
                measured < 0 || push!(wrong, "$(row.match): spline sign")
            end
            check(isempty(wrong),
                "every comparison row carries consistent rank, support, closed form −8, sign, and error: $(wrong)")
            check(stopped == Set([(144, 289), (144, 324)]),
                "particle-spline stops at N = 144 on M = 289 and M = 324, and nowhere else: $(stopped)")
            verdicts = Dict((parse(Int, row[2]), parse(Int, row[3])) => row[5]
            for row in prows)
            check(
                get(verdicts, (144, 289), "") == "holds" &&
                    get(verdicts, (144, 324), "") == "fails",
                "N = 144 holds at M = 289, where dN = M − 1, and fails at M = 324")
            signs = Dict(row[1] => parse(Float64, row[7])
            for row in prows if (row[2], row[3]) == ("400", "324"))
            check(
                get(signs, "pairwise", 0.0) < 0 && get(signs, "particle-spline", 0.0) < 0,
                "at N = 400, M = 324 the rate of each particle method is negative: $(signs)")
        end
    end

    println("the text that names the Landau methods")
    let section = landau_docs_section(), entries = landau_changelog_entries()
        check(!isempty(section),
            "docs/src/scripts/collisions.md has the section $(LANDAU_DOCS_HEADING)")
        check(!isempty(entries), "CHANGELOG.md has an entry that names landau.jl")
        push!(ranked_texts, "the Landau section of docs/src/scripts/collisions.md" =>
            section)
        foreach(entry -> push!(ranked_texts, "the CHANGELOG entry" => entry), entries)
        hits = [name * ": " * m.match for (name, text) in ranked_texts
                for m in eachmatch(RANKING, text)]
        check(isempty(hits), "no text ranks the methods: $(hits)")
    end

    println("the figures of the scripts")
    for script in filter(endswith(".jl"), readdir(joinpath(ROOT, "scripts")))
        hits = makie_calls(read(joinpath(ROOT, "scripts", script), String))
        check(isempty(hits), "$(script) builds no figure, axis, legend or plot: $(hits)")
    end

    println("the default options of the plotting drivers")
    check(output_after_includes == output_before_includes,
        "including the plotting drivers runs none of them: runs/ and results/ are unchanged")
    let dirs = ["--runs-dir", mktempdir(), "--results-dir", mktempdir()]
        for (script, driver) in driver_modules
            options = Base.structdiff(Base.invokelatest(() -> driver.driver_options(dirs)),
                NamedTuple{(:runs_dir, :results_dir)})
            check(options == DRIVER_DEFAULTS[script],
                "$(script) defaults to $(DRIVER_DEFAULTS[script]): $(options)")
        end
    end
    check(
        Base.invokelatest(() -> landau_damping.RUNS == ((1025, 0.05), (2049, 0.025)) &&
                                landau_damping.TSPAN == (0.0, 40.0)),
        "landau_damping_1d1v.jl runs nv = 1025 at dt = 0.05 and nv = 2049 at dt = 0.025 to t = 40")

    println("the drift report of analytic_quadratic.jl")
    # No run of the driver exceeds the bound, so a synthetic `H` exceeds it at the second save after
    # `t = 0`; a count that includes `t = 0` gives 3.
    let (bound, r, r₀) = Base.invokelatest() do
            b = (analytic_quadratic.TEST_β * analytic_quadratic.DT_REDUCED)^2
            return b, analytic_quadratic.drift_report([1.0, 1.0, 1.0 + 2b, 1.0]),
            analytic_quadratic.drift_report([1.0, 1.0, 1.0 + b / 2])
        end
        check(r.bound == bound && r.first_exceedance == 2 && r.max_drift ≈ 2bound,
            "the first save above the bound is counted from the save after t = 0: $(r)")
        check(r₀.first_exceedance == 0 && r₀.max_drift ≈ bound / 2,
            "a history within the bound has no exceedance: $(r₀)")
    end

    for script in first.(driver_modules)
        expected = SHORT_RUNS[script]
        println(join([script; expected.args], " "))
        # projections starts once training has exited 0, testing and train_hnn once projections has
        # exited 0
        while !haskey(plotting_jobs, script) && !istaskdone(bump_chain)
            sleep(0.2)
        end
        if !check(haskey(plotting_jobs, script), "$(script) starts")
            istaskfailed(bump_chain) && showerror(stdout, bump_chain.exception)
            continue
        end
        job = plotting_jobs[script]
        finish(job; timed = false)
        given = get(plotting_copies, script, String[])
        runs = isdir(job.runs) ? setdiff(readdir(job.runs), given) : String[]
        results = isdir(job.results) ? readdir(job.results) : String[]
        check(runs == sort(expected.runs),
            "it writes the files that SHORT_RUNS lists into --runs-dir: $(runs)")
        check(results == sort(expected.results),
            "it writes the files that SHORT_RUNS lists into --results-dir: $(results)")
        check(
            all(name -> filesize(joinpath(job.runs, name)) > 0, runs) &&
                all(name -> filesize(joinpath(job.results, name)) > 0, results),
            "none of them is empty")
    end

    println("the tests of the plotting functions")
    finish(plotting_tests; timed = false)

    println("the docs build")
    let output = finish(docs_build; timed = false)
        check(occursin("RenderDocument: rendering document.", output), "it renders the document")
    end

    @printf("gate: %d failures, wall-clock time %.1f s\n", length(FAILURES),
        time() - STARTED)
    exit(isempty(FAILURES) ? 0 : 1)
end

if abspath(PROGRAM_FILE) == @__FILE__
    run_gate()
end
