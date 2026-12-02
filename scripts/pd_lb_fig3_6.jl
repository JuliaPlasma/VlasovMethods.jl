# Figures 3 to 6 of the Lenard–Bernstein manuscript (PD-LB): the relaxation of a shifted normal
# distribution under the conservative operator (`sec:first_example`).
#
#   julia --project=scripts scripts/pd_lb_fig3_6.jl [--quick] [--npart 1000] [--npart-fig6 200] \
#       [--nbasis 41] [--tstep 8e-4] [--final-time 1.0] [--nu 1.0] [--seed 1] \
#       [--knots tails8] [--runs-dir dir] [--results-dir dir]
#
# The velocities are drawn from the normal distribution of mean 2 and variance 1
# (`ShiftedNormalV`) after seeding the random number generator with `--seed`, the spline has
# `--nbasis` cubic basis functions on [−10, 10] on the knots `--knots`, and
# `ConservativeLenardBernstein` is integrated with its implicit midpoint rule
# (`sec:time_discretisation`) at the step `--tstep` to `--final-time`.
#
# Figures 3, 4 and 5 come from the run of `--npart` particles: the initial and the final
# distribution (`fig:shifted_normal_example`), the relative drift of the mass, the momentum and
# the energy (`fig:conservation`), and the entropy `S_h` (`fig:entropy_ex1`). Figure 6 is the
# initial and the final distribution of the same run with `--npart-fig6` particles, drawn after
# seeding the generator with `--seed` again (`fig:shifted_normal_ex2`).
#
# The page `docs/src/scripts/collisions.md` states how each figure departs from the manuscript's.
#
# The default knots, `tails8` of `pd_lb_common.jl`, differ from the setup that the manuscript
# states, 41 uniform cubic splines on [−10, 10]: each run takes its knots from its initial
# velocities, equal cells on the core between their 0.5 % and 99.5 % quantiles and 8
# geometrically growing cells on each side out to ±10. `--knots uniform` gives the manuscript's
# uniform knots and reproduces its setup.
#
# Where the projection is not positive at a particle, a run stops (K94), and which runs stop
# depends on the sample and the knots. The default seed is 1, at which both runs reach the final
# time on the `tails8` knots. Over the seeds 1 to 20 on the `tails8` knots, the run of 1000
# particles stops at 3 (2, 9, 12), each in its first step, and the run of 200 at 5. On the uniform
# knots, the run of 1000 particles reaches the final time at 13 of these seeds, the run of 200 at
# 16, and both at 11; at the seed 1 the run of 1000 particles stops in its second step, and the
# seed 2 is the first at which both runs reach the final time, so `--knots uniform --seed 2`
# reaches it with the manuscript's knots.
#
# `--quick` takes 200 particles and the final time 0.05.

include(joinpath(@__DIR__, "pd_lb_common.jl"))

const QUICK, OPT = pd_lb_options(ARGS;
    paper = (npart = 1000, npart_fig6 = 200, nbasis = 41, tstep = 8e-4, final_time = 1.0,
        nu = 1.0, seed = 1, knots = "tails8"),
    quick = (npart = 200, final_time = 0.05))

const EXAMPLE = ShiftedNormalV((-5.0, 5.0), 2.0)

@printf("pd_lb_fig3_6: %s run, %d and %d particles, M = %d, h = %g, t = %g, seed %d, %s knots\n",
    QUICK ? "quick" : "paper", OPT.npart, OPT.npart_fig6, OPT.nbasis, OPT.tstep,
    OPT.final_time, OPT.seed, OPT.knots)

relaxed = relax(EXAMPLE, OPT.npart, OPT; record = "pd_lb_fig3_5.hdf5", seed = OPT.seed)
d = relaxed.diagnostics
write_run("pd_lb_fig3_5.hdf5", OPT, relaxed)
save_distribution("pd_lb_fig3.pdf", relaxed, EXAMPLE.domain)
save_figure("pd_lb_fig4.pdf", plot_drift(relaxed.t, (d.mass, d.momentum, d.energy)))
save_figure("pd_lb_fig5.pdf", plot_entropy(relaxed.t, d.entropy))

const OPT6 = merge(OPT, (; npart = OPT.npart_fig6))
relaxed6 = relax(EXAMPLE, OPT6.npart, OPT6; record = "pd_lb_fig6.hdf5", seed = OPT6.seed)
write_run("pd_lb_fig6.hdf5", OPT6, relaxed6)
save_distribution("pd_lb_fig6.pdf", relaxed6, EXAMPLE.domain)

report_time()
