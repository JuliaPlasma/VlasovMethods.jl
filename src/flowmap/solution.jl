# The result of a run of the flow-map method, and the distribution at a window end.

@doc raw"""
    FlowMapSolution

The result of [`run!`](@ref) of a [`FlowMapIntegrator`](@ref). Read the fields by name; later
versions can add fields.

    sol(t, x, v)

The distribution at the window end `t` and the point `(x, v)`: the value of ``f_0`` at the inverse
of the flow map, in the element type `T` of the run. The position is taken modulo the period ``L``
before the call of ``f_0``, so ``f_0`` is a formula on ``[0, L]``. The call broadcasts over
points.

``f`` is known at the window ends `potential.times` only. A `t` counts as a window end within
``4 \, \varepsilon`` times the larger size of the first and the last window end. Another `t` throws
an `ArgumentError`, and so does an `x` or a `v` that is not finite, or whose inverse map is not
finite.

# Fields

For a run of `N` windows:

  - `f0`: the initial distribution.
  - `potential`: the [`SpaceTimePotential`](@ref) of the run, with the window ends.
  - `substeps`: the number of substeps of a window, which the inverse map needs.
  - `initial_labels`, `labels`: the labels at the first and at the last window end. The positions
    are not taken modulo ``L``, so they are continuous in time.
  - `energy`, `momentum`: ``\frac{1}{2} \sum_p w_p V_p^2 + \frac{1}{2} |\rho(X)|^2`` with
    ``\rho_j(X) = \sum_p w_p \, e_j(X_p)``, and ``\sum_p w_p V_p``, at the `N + 1` window ends.
  - `residual`: the residual of the field equation, relative to ``a_1 \sum_p w_p``, for each
    window.
  - `iterations`: the number of iterations of the solve of each window.
  - `singular_value`: the smallest singular value of the Jacobian of the field equation,
    normalised with the mass matrix in time, for each window. It is 1 when all label weights are
    zero.
  - `converged`: whether the solve of each window converged.
"""
struct FlowMapSolution{T, F, D <: ParticleDistribution{T, 1, 1}}
    f0::F
    potential::SpaceTimePotential{T}
    substeps::Int
    initial_labels::D
    labels::D
    energy::Vector{T}
    momentum::Vector{T}
    residual::Vector{T}
    iterations::Vector{Int}
    singular_value::Vector{T}
    converged::Vector{Bool}
end

# The number of windows before the window end t.
function _window_end(φ::SpaceTimePotential{T}, t::Real) where {T}
    (; times, tstep) = φ
    s, N = T(t), length(times) - 1
    if isfinite(s)
        n = round(Int, clamp((s - first(times)) / tstep, 0, N))
        abs(s - times[n + 1]) <= 4 * eps(T) * max(abs(first(times)), abs(last(times))) &&
            return n
    end
    throw(ArgumentError(
        "FlowMapSolution: f is known at the window ends only, and t = $t is none of them; they " *
        "are $(first(times)) + n * $tstep for n = 0, …, $N, in potential.times"))
end

function (sol::FlowMapSolution{T})(t::Real, x::Real, v::Real) where {T}
    φ = sol.potential
    n = _window_end(φ, t)
    isfinite(T(x)) && isfinite(T(v)) || throw(ArgumentError(
        "FlowMapSolution: x and v are finite in $T, got $x and $v"))
    rule, h = _particle_rule(T, sol.substeps), φ.tstep
    # the point is one label of weight zero, and the steps of the run are undone in reverse order
    W = _FlowMapWork(φ.modes, zeros(T, 1))
    X, V = fill!(W.X, x), fill!(W.V, v)
    finite = true
    for m in n:-1:1
        C = view(φ.coefficients, :, :, m)
        X .-= (h * rule.d[end]) .* V
        for i in reverse(eachindex(rule.b))
            W.c .= view(C, :, 1) .+ rule.ℓ[i] .* view(C, :, 2)
            finite &= _flow_map_kick!(W.r, V, W.k, W.a, W.w, X, W.c, -h * rule.b[i])
            X .-= (h * rule.d[i]) .* V
        end
    end
    finite && isfinite(X[1]) || throw(ArgumentError(
        "FlowMapSolution: the inverse map of x = $x, v = $v is not finite in $T"))
    return T(sol.f0(mod(X[1], φ.modes.L), V[1]))
end
