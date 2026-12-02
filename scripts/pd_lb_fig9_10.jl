# Figures 9 and 10 of the Lenard–Bernstein manuscript (PD-LB): the relaxation of a uniform
# distribution under the conservative operator.
#
#   julia --project=scripts scripts/pd_lb_fig9_10.jl [--quick] [--npart 200] [--nbasis 41] \
#       [--tstep 1e-4] [--final-time 1.0] [--nu 1.0] [--seed 1] [--knots tails8] \
#       [--runs-dir dir] [--results-dir dir]
#
# The velocities are drawn from the uniform distribution on [−2, 2] (`UniformDistribution`), after
# seeding the random number generator with `--seed`. The spline has `--nbasis` cubic basis
# functions on [−10, 10] on the knots `--knots`, and `ConservativeLenardBernstein` is integrated
# with its implicit midpoint rule (`sec:time_discretisation`) at the step `--tstep` to
# `--final-time`.
#
# The default knots, `tails8` of `pd_lb_common.jl`, differ from the setup that the manuscript
# states, 41 uniform cubic splines on [−10, 10]: the run takes its knots from its initial
# velocities, equal cells on the core between their 0.5 % and 99.5 % quantiles and 8
# geometrically growing cells on each side out to ±10. `--knots uniform` gives the manuscript's
# uniform knots and reproduces its setup. One run with the defaults, with Julia 1.13.4 on
# 2026-12-02, reaches `t = 1`.
#
# Figure 9 is the initial and the final distribution (`fig:initial_final_dists_uniform`), and
# figure 10 the entropy `S_h` (`fig:entropy_ex3`). The page `docs/src/scripts/collisions.md`
# states how each figure departs from the manuscript's.
#
# `--quick` takes the step 1e-3 and the final time 0.05.

include(joinpath(@__DIR__, "pd_lb_common.jl"))

const QUICK, OPT = pd_lb_options(ARGS;
    paper = (npart = 200, nbasis = 41, tstep = 1e-4, final_time = 1.0, nu = 1.0, seed = 1,
        knots = "tails8"),
    quick = (tstep = 1e-3, final_time = 0.05))

const EXAMPLE = UniformDistribution((0.0, 1.0), (-2.0, 2.0))

@printf("pd_lb_fig9_10: %s run, %d particles, M = %d, h = %g, t = %g, seed %d, %s knots\n",
    QUICK ? "quick" : "paper", OPT.npart, OPT.nbasis, OPT.tstep, OPT.final_time, OPT.seed,
    OPT.knots)

relaxed = relax(EXAMPLE, OPT.npart, OPT; record = "pd_lb_fig9_10.hdf5", seed = OPT.seed)
write_run("pd_lb_fig9_10.hdf5", OPT, relaxed)
save_distribution("pd_lb_fig9.pdf", relaxed, EXAMPLE.xdomain)
save_figure("pd_lb_fig10.pdf", plot_entropy(relaxed.t, relaxed.diagnostics.entropy))

report_time()
