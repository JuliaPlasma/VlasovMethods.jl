# The default nonlinear solver of the Landau implicit-midpoint and discrete-gradient steps:
# Type-II Anderson acceleration of depth 4 over undamped Picard, falling back to damped
# Anderson acceleration of depth 6 with relaxed Pollock–Rebholz filters on stiff steps.
const _LANDAU_DEFAULT_METHOD = GeometricSolvers.Fallback(
    GeometricSolvers.Anderson(4),
    GeometricSolvers.Anderson(GeometricSolvers.Picard(; damping = 0.5), 6;
        c_s = 0.01, M_alpha = 1e4))

function _landau_no_jacobian!(j, x, params)
    throw(ArgumentError("the fixed-point solve of the Landau step evaluates no Jacobian"))
end

# The residual `F(x) = x - (v_prev + Δt f((x + v_prev)/2))` of one implicit-midpoint step of
# `Landau`, on the flattened `2N` velocity vector `x`. Records each evaluation's max-norm
# residual as a `@debug` message and saves `x` in `p.last_x` so the step can verify whether
# `p.v̇_mid` already holds the vector field at the accepted iterate.
function _landau_residual!(y, x, p)
    N = size(p.v_prev, 2)
    v_guess = reshape(x, 2, N)
    p.v_mid .= (v_guess .+ p.v_prev) ./ 2
    collisional_vectorfield!(p.v̇_mid, p.v_mid, p.vf_params, p.landau)
    T = eltype(y)
    vp_v = vec(p.v_prev)
    v̇_v = vec(p.v̇_mid)
    res = zero(T)
    @inbounds for i in eachindex(y, x, vp_v, v̇_v)
        r = x[i] - (vp_v[i] + p.Δt * v̇_v[i])
        y[i] = r
        a = abs(r)
        if isnan(a) || a > res
            res = a
        end
    end
    k = p.evals[]
    p.evals[] = k + 1
    p.last_res[] = res
    copyto!(p.last_x, x)
    @debug "Landau Picard residual" iteration=k residual=res
    return y
end

function _landau_options(::Type{T}, abstol, max_iterations) where {T}
    GeometricSolvers.Options(T;
        f_abstol = T(abstol),
        f_reltol = zero(T),
        x_abstol = zero(T),
        x_reltol = zero(T),
        max_iterations = max_iterations,
        max_stalls = 10,
        norm = GeometricSolvers.MaxNorm(),
        rate_test = false,
        roundoff = false)
end

function _landau_problem()
    GeometricSolvers.NonlinearProblem(_landau_residual!, _landau_no_jacobian!)
end

function _landau_solver(::Type{T}, n::Int, method = _LANDAU_DEFAULT_METHOD) where {T}
    n == 0 && return nothing
    options = _landau_options(T, one(T), 1)
    GeometricSolvers.init(
        _landau_problem(), zeros(T, n), method, nothing; options = options)
end

# The guess of the first three steps: a midpoint extrapolation of the vector field from
# `(t - Δt, vn)` to `t`, written into `v`. It allocates. The `EquationProblem` constructor of
# `GeometricEquations` sets the first type parameter of the problem with `eval`, so the
# assertion `::GeometricEquations.ODEProblem` states it, and the `extrapolate!` call dispatches
# statically.
function _landau_startup_guess!(v, vn, t, Δt, params, landau)
    # the extrapolation takes its times in one type
    tp, Δtp = promote(t, Δt)
    problemGNI = GeometricEquations.ODEProblem(
        (v̇, t, v, params) -> collisional_vectorfield!(v̇, v, params, landau),
        # a copy, because the `StateVariable` of `GeometricBase` takes no view
        # (JuliaGNI/GeometricBase.jl#41)
        (tp, tp+Δtp), Δtp, copy(vn); parameters = params)::GeometricEquations.ODEProblem
    extrapolate!(tp - Δtp, vn, tp, v, problemGNI, MidpointExtrapolation(5))
end

"""
    Picard_iterate_Landau_nls!(landau, Δt, ti, t, v_prev, v_prev_2, rhs_prev; abstol,
        max_iters = 100, method = _LANDAU_DEFAULT_METHOD)

Take one implicit-midpoint step of the Landau model from the velocities `v_prev` with
`GeometricSolvers` to the max-norm tolerance `abstol`, write the accepted velocities into the
particles of `landau.dist`, and return `(iterations = …, residual = …)`.

The implicit midpoint rule with the entropy gradient at the midpoint is the appendix's choice
(`eq:particle_ode_midpoint`). It is not a discrete gradient, so no discrete H-theorem holds for
this step: the entropy of a step need not decrease. The discrete H-theorem of the manuscript holds
for [`discrete_gradient_step!`](@ref) of [`PairwiseLandau`](@ref), within the limits of its
iteration and its discrete gradient that its docstring states.

From the guess `v₀`, the solver drives the residual ``r(v) = v - (v_{prev} + Δt \\, f((v + v_{prev})/2))``
below ``\\|r\\|_∞ ≤`` `abstol` with `GeometricSolvers.MaxNorm()`. On convergence the particles
take the fixed-point update `v_prev + Δt f_k` at the accepted iterate `v_k`, so that the accepted
velocities and the stored vector field `f_k` belong together and momentum is conserved to
round-off. `iterations` is the number of vector-field evaluations inside the solve, and
`residual` is ``\\|r_k\\|_∞``. The guess of the first three steps evaluates the vector field too;
those evaluations are not counted.

`method` is any Jacobian-free `GeometricSolvers` nonlinear method (such as `Picard`, `Anderson`,
`Broyden`, or a `Fallback` of them). A method that evaluates a Jacobian or a Jacobian–vector
product, such as `Newton`, is refused with an `ArgumentError` before any vector field is
evaluated.
The default is
`GeometricSolvers.Fallback(GeometricSolvers.Anderson(4), GeometricSolvers.Anderson(GeometricSolvers.Picard(; damping = 0.5), 6; c_s = 0.01, M_alpha = 1e4))`.

`abstol` must be finite and positive and `max_iters` at least 1, or an `ArgumentError` is thrown
before any vector field is evaluated. `max_iters` is the step budget: the solve evaluates the
residual at the guess and takes `max_iters - 1` outer iterations, so plain `Picard` makes at
most `max_iters` vector-field evaluations, and `Anderson` up to two per outer iteration. A
`Fallback` of `m` members runs each member from the guess with `fld(max_iters - 1, m)`
iterations, so a larger `max_iters` never gives a member fewer. When no iterate
meets `abstol` within this budget, an `ErrorException` is thrown that names the number of
vector-field evaluations and the last residual, and neither the particles nor `rhs_prev` are
written. A residual that is not finite never meets `abstol`, and an `abstol` below the rounding
error of the residual, about the machine epsilon of the velocities' element type times their size,
may never be met. An exception of the vector field passes through: the projection throws a
`DomainError` once an iterate moves particles out of the velocity domain, which can happen before
the budget is exhausted, and the minimum-norm solve throws a `DomainError` where the numerical
rank of the stacked `K` of an iterate is below `M − 1`.

`ti` counts the steps from 1, and `t` is the time of the new velocities. From the fourth step on,
the guess is the Hermite extrapolation from `v_prev_2` and `v_prev`. Its derivatives at the two
times are the linear extrapolations of the midpoint vector fields `s₁ = rhs_prev[:, :, 1]` and
`s₂ = rhs_prev[:, :, 2]` of the last two steps, `(3s₁ - s₂)/2` at `t - Δt` and `(s₁ + s₂)/2` at
`t - 2Δt`, so that the guess is third order in `Δt`; the first three steps (`ti < 4`) take it
from a midpoint extrapolation of the vector field. On return, `rhs_prev[:, :, 1]` holds the
accepted midpoint vector field `f_k` and `rhs_prev[:, :, 2]` the one it held before.

The residual ``\\|r_k\\|_∞`` of each iterate is sent as the `@debug` message
"Landau Picard residual" with the keyword `iteration = k`; nothing is written to `stdout`.

# Allocations

From the fourth step on, with the default `method`, a call reuses the model's preallocated
solver workspace and allocates at most 1 KiB. A vector-field evaluation allocates nothing: its
minimum-norm solve refactorises the stacked matrix `[K1 K2]` with `GeometricSolvers.refactorize!!`
into the buffers of the SVD `GeometricSolvers.LinearSolver` of the model's cache. The guess of the
first three steps allocates at most 200 kB, for the arrays of GeometricIntegrators' extrapolation
and the problem it is given. `test/integration/landau_solver.jl` asserts the three bounds.
"""
function Picard_iterate_Landau_nls!(
        landau, Δt, ti, t, v_prev, v_prev_2, rhs_prev; abstol, max_iters::Integer = 100,
        method = _LANDAU_DEFAULT_METHOD)
    isfinite(abstol) && abstol > 0 ||
        throw(ArgumentError("abstol must be finite and positive, got $abstol"))
    max_iters ≥ 1 || throw(ArgumentError("max_iters must be at least 1, got $max_iters"))
    _needs_jacobian(method) && throw(ArgumentError(
        "the fixed-point solve of the Landau step evaluates no Jacobian, and $(nameof(typeof(method))) needs one"))

    # ti is the time index at which v_new is being computed, i.e. for t = ti * Δt
    # v_prev is v at the previous timestep
    # v_prev_2 is v at two timesteps prior to t
    # rhs_prev[:,:,1] is the midpoint rhs of the step from t - 2Δt to t - Δt, and rhs_prev[:,:,2]
    # that of the step before

    dist = landau.dist
    ent = landau.entropy
    T = eltype(dist.particles.v)

    # the iterate, in the cache of the particles' element type; both extrapolations below
    # overwrite it
    cache = landau.cache[T]
    v_guess = cache.guess

    vf_params = (dist = dist, ent = ent)

    # use Hermite extrapolation to get an initial guess
    if ti ≥ 4
        # `rhs_prev` holds the midpoint vector fields of the last two steps, the slopes `s₁` of
        # `[t - 2Δt, t - Δt]` and `s₂` of the interval before. The derivatives at the two ends
        # of the last step are their linear extrapolations in time, `(3s₁ - s₂)/2` at `t - Δt`
        # and `(s₁ + s₂)/2` at `t - 2Δt`. They are written into the midpoint buffers, which the
        # residual overwrites before it reads them.
        s₁ = view(rhs_prev, :, :, 1)
        s₂ = view(rhs_prev, :, :, 2)
        ẋ₁ = cache.v
        ẋ₂ = cache.v̇
        @. ẋ₁ = (3s₁ - s₂) / 2
        @. ẋ₂ = (s₁ + s₂) / 2
        # the extrapolation takes its three times in one type
        tp, Δtp = promote(t, Δt)
        extrapolate!(tp - 2Δtp, v_prev_2, ẋ₂, tp - Δtp, v_prev, ẋ₁, tp, v_guess,
            HermiteExtrapolation())
    else
        _landau_startup_guess!(v_guess, v_prev, t, Δt, vf_params, landau)
    end

    # An empty particle list has no spline projection: raise the model's `DomainError` before
    # building a length-0 solver.
    if isempty(v_guess)
        collisional_vectorfield!(cache.v̇, v_guess, vf_params, landau)
    end

    options = _landau_options(T, abstol, _member_iterations(method, max_iters))
    evals = Ref(0)
    last_res = Ref(zero(T))
    solve_params = (
        v_prev = v_prev,
        v_mid = cache.v,
        v̇_mid = cache.v̇,
        vf_params = vf_params,
        landau = landau,
        Δt = T(Δt),
        evals = evals,
        last_res = last_res,
        last_x = cache.last_x)

    x_vec = vec(v_guess)
    xsol, status = if method === _LANDAU_DEFAULT_METHOD && landau.solver !== nothing &&
                      landau.solver.x isa Vector{T}
        _run_solve!(landau.solver, x_vec, solve_params, options)
    else
        _run_solve!(_landau_solver(T, length(x_vec), method), x_vec, solve_params, options)
    end

    if status.code === GeometricSolvers.SUCCESS
        # Ensure `cache.v̇` holds the vector field at `xsol` (already true on `SUCCESS`), then
        # accept the fixed-point update `v_prev + Δt f_k` so state and stored derivative match.
        if xsol != cache.last_x
            _landau_residual!(similar(xsol), xsol, solve_params)
        end
        dist.particles.v .= v_prev .+ T(Δt) .* cache.v̇
        view(rhs_prev, :, :, 2) .= view(rhs_prev, :, :, 1)
        view(rhs_prev, :, :, 1) .= cache.v̇
        return (iterations = evals[], residual = last_res[])
    end

    error("the Landau Picard iteration did not converge in $(evals[]) vector-field ",
        "evaluations ($(status.code)): the last residual is $(last_res[]), above abstol = $abstol")
end
