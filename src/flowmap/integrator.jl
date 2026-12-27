# The flow-map method for the 1D1V Vlasov–Poisson equation: the labels, the method, the solve of
# the field equation of a window, and the run.

# The most iterations of the solve of a window.
const _FLOW_MAP_ITERATIONS = 300

@doc raw"""
    flow_map_labels(f₀, modes, (v₁, v₂), nx, nv)

The labels of a [`FlowMapIntegrator`](@ref) on tensor nodes: a `ParticleDistribution(1, 1, …)` of
`nx * nv` particles at the centres of the cells of ``[0, L] \times [v_1, v_2]``, with the period
``L`` of `modes`, a [`FourierModes`](@ref). The label `i + (j - 1) * nx` is the node ``(i, j)``,
and its weight is ``f_0(x_i, v_j) \, \Delta x \, \Delta v``. The numbers are of the element type of
`modes`.

`nx` is at least ``2K + 1`` for ``K`` modes. The modes are then orthogonal on the nodes, and a
density that is constant in ``x`` gives no field. On ``2K`` nodes ``\cos(k_K x)`` is zero at each
node, so the labels lose that part of ``f_0``.

It throws an `ArgumentError` when `nx < 2K + 1`, when `nx` or `nv` is not an integer of at least
1, when no array holds `nx * nv` labels, when the velocity span is not finite and increasing, when
a value of `f₀` is negative or not finite, or when a weight is not finite.
"""
function flow_map_labels(
        f₀, modes::FourierModes{T}, vspan::Tuple{Real, Real}, nx, nv) where {T}
    _is_count(nx) && _is_count(nv) || throw(ArgumentError(
        "flow_map_labels: the numbers of nodes are integers of at least 1, got $nx and $nv"))
    needed = 2 * big(modes.K) + 1
    nx >= needed || throw(ArgumentError(
        "flow_map_labels: $nx nodes in x do not resolve $(modes.K) modes; take at least $needed"))
    2 * sizeof(T) * big(nx) * nv <= typemax(Int) || throw(ArgumentError(
        "flow_map_labels: $nx × $nv nodes do not fit into an array"))
    # the products of the numbers wrap in a short integer type
    nx, nv = Int(nx), Int(nv)
    v₁, v₂ = T.(vspan)
    isfinite(v₂ - v₁) && v₁ < v₂ || throw(ArgumentError(
        "flow_map_labels: the velocity span is finite and increasing in $T, got $vspan"))
    Δx, Δv = modes.L / nx, (v₂ - v₁) / nv
    mx, ex = frexp(Δx)
    mv, ev = frexp(Δv)
    m_cell, e_cell = mx * mv, ex + ev
    z, w = zeros(T, 2, nx * nv), zeros(T, 1, nx * nv)
    for j in 1:nv, i in 1:nx

        n = i + (j - 1) * nx
        x, v = (i - T(1) / 2) * Δx, v₁ + (j - T(1) / 2) * Δv
        f = T(f₀(x, v))
        isfinite(f) && f >= 0 || throw(ArgumentError(
            "flow_map_labels: f₀ is finite and not negative, got $f at x = $x, v = $v"))
        mf, ef = frexp(f)
        weight = ldexp(mf * m_cell, ef + e_cell)
        isfinite(weight) || throw(ArgumentError(
            "flow_map_labels: a weight is not finite in $T, got $weight at x = $x, v = $v"))
        z[1, n], z[2, n], w[1, n] = x, v, weight
    end
    list = ParticleList(
        z; variables = (x = 1:1, v = 2:2, z = 1:2), particle_parameters = (; w))
    return ParticleDistribution(1, 1, list)
end

# A copy of the labels that owns x, v and w as arrays in the element type T. Each of the three is a
# variable of the list or a parameter. A parameter can have another element type, share its memory
# with another one, or be read-only, such as a range, and a run writes into x and v of a copy.
function _copy_labels(labels::ParticleDistribution{T}) where {T}
    p = labels.particles
    in_T(a) = copyto!(Array{T}(undef, size(a)), a)
    own(params) = merge(deepcopy(params),
        map(in_T, NamedTuple{filter(in((:x, :v, :w)), keys(params))}(params)))
    return ParticleDistribution(1, 1,
        ParticleList(Matrix{T}(p.list); variables = p.indices, parameters = own(p.params),
            particle_parameters = own(p.pparams), p.species, p.speciesindex))
end

# The largest position, 1/√eps periods. Beyond it the phase k₁ x has lost half of its digits.
_largest_position(modes::FourierModes{T}) where {T} = modes.L / sqrt(eps(T))

@doc raw"""
    FlowMapIntegrator(f₀, labels, modes, tspan, tstep; substeps = 1, on_failure = :error)

The flow-map method for the Vlasov–Poisson equation in one position and one velocity dimension,
periodic in ``x``,

```math
\partial_t f + v \, \partial_x f - \partial_x \phi \, \partial_v f = 0 , \qquad
- \partial_x^2 \phi = \int f \, dv - \text{mean} .
```

The distribution at a later time is ``f_0`` composed with the inverse of a flow map, and the
potentials of the windows define this map. The scheme is a discretisation of Low's action.
[`run!`](@ref)`(method)` returns a [`FlowMapSolution`](@ref).

# Arguments

  - `f₀`: the initial distribution, a function of ``x`` and ``v``. A run does not call it; the
    evaluation of the result does, with ``x`` in ``[0, L]``.
  - `labels`: a `ParticleDistribution(1, 1, …)` with the positions `x`, the velocities `v` and the
    weights `w`, such as that of [`flow_map_labels`](@ref). A label stands for the mass `w`, with
    the charge 1 and the mass 1. A label of weight zero is a tracer. The method keeps a copy, with
    the positions, the velocities and the weights in the element type of the labels. This type,
    `Float32` or `Float64`, is that of the run.
  - `modes`: the [`FourierModes`](@ref) of the potential.
  - `tspan`: the first and the last time. The run has as many whole windows as fit into the span.
  - `tstep`: the length ``h`` of a window.
  - `substeps`: the number of substeps of the labels in a window.
  - `on_failure`: what a window does that does not converge. `:error` ends the run. `:warn` warns
    once for the run, goes on, and marks the window in `converged` of the result.

# The scheme of a window

A substep is Suzuki's composition of order 4 of the position Verlet step: five kicks of the
lengths ``p, p, 1 - 4p, p, p`` with ``p = 1 / (4 - 4^{1/3})``, and the drifts between them. With
``b_i`` the lengths of the kicks over the window, ``d_i`` those of the drifts, one more than the
kicks, and ``\ell_i \in [-1, 1]`` the times of the kicks, the labels move by

```math
X \leftarrow X + h \, d_i V , \qquad V \leftarrow V - h \, b_i \, \partial_x \phi(\ell_i, X) ,
```

and the last drift ends the window. The coefficients ``C`` of the potential, in the form of
[`SpaceTimePotential`](@ref), solve the field equation

```math
C M = G(C) , \qquad G_{jr} = \sum_i b_i \, \ell_i^{r-1} \sum_p w_p \, e_j(X_p) , \qquad
M = \operatorname{diag} \Big( \sum_i b_i , \sum_i b_i \ell_i^2 \Big) ,
```

with the positions at the kicks. The method is of order 4 in ``h``.

The iteration is ``C \leftarrow G(C) M^{-1}``, from the potential of the labels at the start of
the window. The residual is ``|C M - G(C)|`` in the Frobenius norm over ``a_1 \sum_p w_p``. A
window has converged where the smallest residual is at most
``\varepsilon (1 + k_1 \max(|X_0| + h |V_0|))``, the round-off of the largest phase. The iteration
stops there once two iterations have brought no smaller residual, or at once where the residual is
zero, and it stops unconverged after 300 iterations. The result is the iterate with the smallest
residual. Take at least ``2K + 1`` labels for ``K`` modes, or a smaller `tstep`: with fewer labels
the iteration can stall above this bound or diverge.

# The structure

These are two claims:

 1. For the potential that a window has found, the map of a characteristic ``(x, v)`` over the
    window is symplectic: its Jacobian has the determinant 1. This holds for each potential, also
    for one that does not solve the field equation.
 2. The whole update of all labels, with the potential as a function of the labels, is symplectic
    in ``\sum_p w_p \, dX_p \wedge dV_p``. This holds where the field equation is solved to
    round-off.

Both need a potential that is twice continuously differentiable in ``x``, which the Fourier modes
give. The energy is not conserved exactly.

# Errors

The constructor throws an `ArgumentError` for labels of another dimension, element type, charge or
mass, for a list that is empty or has not one number for each label in each of `x`, `v` and `w`,
for two of these three in the same row of the list, for a number that is not finite in the element
type of the labels, a negative weight, weights whose sum overflows or a position beyond
``L / \sqrt\varepsilon``, for an `f₀` that does not take two numbers, for a period that is zero in
the element type of the labels or so small that the second derivative of a mode overflows, for a
`tstep` that is not positive or at most ``16 \, \varepsilon \max(|t_0|, |t_1|)``, for a `tspan`
that decreases or whose length overflows, and for a wrong `substeps` or `on_failure`.

[`run!`](@ref) throws an `ErrorException` that names the window

  - where the field equation does not converge, with `on_failure = :error`;
  - where the field equation is singular, with either value of `on_failure`: the smallest singular
    value of its Jacobian, normalised with ``M``, is below ``\sqrt\varepsilon``;
  - where a label or the energy is not finite, or a label is more than
    ``1 / \sqrt\varepsilon`` periods from the origin.
"""
struct FlowMapIntegrator{T, F, D <: ParticleDistribution{T, 1, 1}} <: ParticleMethod
    f0::F
    labels::D
    modes::FourierModes{T}
    tspan::Tuple{T, T}
    tstep::T
    substeps::Int
    on_failure::Symbol

    function FlowMapIntegrator(f₀, labels, modes::FourierModes, tspan::Tuple{Real, Real},
            tstep::Real; substeps = 1, on_failure = :error)
        refuse(text) = throw(ArgumentError("FlowMapIntegrator: " * text))
        labels isa ParticleDistribution && xdim(labels) == 1 && vdim(labels) == 1 ||
            refuse("the labels are a ParticleDistribution with one position and one velocity dimension")
        T = eltype(labels)
        T === Float32 || T === Float64 ||
            refuse("the labels have the element type Float32 or Float64, got $T")
        particles = labels.particles
        all(name -> hasproperty(particles, name), (:x, :v, :w)) ||
            refuse("the particle list of the labels has the entries x, v and w")
        length(particles) >= 1 || refuse("there are no labels")
        numbers(a) = a isa AbstractArray && length(a) == length(particles) &&
                     all(q -> q isa Real, a)
        numbers(particles.x) && numbers(particles.v) && numbers(particles.w) ||
            refuse("each label has one number in each of x, v and w")
        # a run writes the last positions and velocities into the rows of a copy
        indices = [i for (name, i) in pairs(particles.indices) if name in (:x, :v, :w)]
        allunique(only(axes(particles.list, 1)[i]) for i in indices) ||
            refuse("x, v and w are different rows of the particle list")
        own = _copy_labels(labels)
        (; x, v, w) = own.particles
        all(isfinite, x) || refuse("a position is not finite in $T")
        all(isfinite, v) || refuse("a velocity is not finite in $T")
        all(isfinite, w) || refuse("a weight is not finite in $T")
        isfinite(sum(w)) || refuse("the sum of the weights is not finite in $T")
        all(>=(0), w) || refuse("a weight is negative")
        all(s -> charge(s) == 1 && mass(s) == 1, particles.species) ||
            refuse("the labels have the charge 1 and the mass 1")
        applicable(f₀, one(T), one(T)) ||
            refuse("f₀ takes a position and a velocity of the type $T")
        L = T(modes.L)
        isfinite(L) && L > 0 || refuse("the period $(modes.L) is zero or not finite in $T")
        converted = FourierModes(L, modes.K)
        # |e_K''| is at most k_K² a_K = k_K √(2 / L)
        isfinite(2 * T(pi) * modes.K / L * sqrt(2 / L)) ||
            refuse("the period $L is too small for K = $(modes.K): the second derivative of a " *
                   "mode overflows in $T")
        reach = maximum(abs, x)
        reach <= _largest_position(converted) ||
            refuse("the position $reach is more than 1/√eps periods from the origin, where " *
                   "its phase has lost half of its digits")
        _is_count(substeps) ||
            refuse("substeps is an integer of at least 1, got $substeps")
        on_failure === :error || on_failure === :warn ||
            refuse("on_failure is :error or :warn, got $(repr(on_failure))")
        t₀, t₁, h = T(tspan[1]), T(tspan[2]), T(tstep)
        isfinite(h) && h > 0 || refuse("tstep is finite and positive in $T, got $tstep")
        isfinite(t₁ - t₀) && t₀ <= t₁ ||
            refuse("tspan has a finite length in $T and does not decrease, got $tspan")
        h > 16 * eps(T) * max(abs(t₀), abs(t₁)) ||
            refuse("tstep = $tstep does not separate the times of tspan = $tspan in $T")
        return new{T, typeof(f₀), typeof(own)}(
            f₀, own, converted, (t₀, t₁), h, Int(substeps), on_failure)
    end
end

# The buffers of a window: the wave numbers `k` and the amplitudes `a`, the weights `w`, the
# labels `X` and `V`, the coefficients `c` and the loads `r` at one time, and the loads `G` of
# the two time functions.
struct _FlowMapWork{T}
    k::Vector{T}
    a::Vector{T}
    w::Vector{T}
    X::Vector{T}
    V::Vector{T}
    c::Vector{T}
    r::Vector{T}
    G::Matrix{T}
end

function _FlowMapWork(modes::FourierModes{T}, w::Vector{T}) where {T}
    k = _wave_numbers(modes)
    N, n = length(w), 2 * modes.K
    return _FlowMapWork(k, _amplitudes(modes, k), w, zeros(T, N), zeros(T, N),
        zeros(T, n), zeros(T, n), zeros(T, n, 2))
end

# V .-= s ∂ₓφ(X) for the potential with the coefficients c, and r_j = Σ w_p e_j(X_p). The return
# value is false where a phase is not finite, because `sincos` throws there. The higher modes come
# from the first one by the addition theorem.
function _flow_map_kick!(r, V, k, a, w, X, c, s)
    K = length(k)
    fill!(r, 0)
    @inbounds for p in eachindex(X, V, w)
        θ = k[1] * X[p]
        isfinite(θ) || return false
        s₁, c₁ = sincos(θ)
        sn, cs = s₁, c₁
        slope = zero(s)
        for j in 1:K
            slope += a[j] * k[j] * (c[K + j] * cs - c[j] * sn)
            r[j] += w[p] * a[j] * cs
            r[K + j] += w[p] * a[j] * sn
            sn, cs = sn * c₁ + cs * s₁, cs * c₁ - sn * s₁
        end
        V[p] -= s * slope
    end
    return true
end

# The loads ρ_j(X) = Σ w_p e_j(X_p).
function _flow_map_loads(W::_FlowMapWork{T}, X) where {T}
    r = zero(W.r)
    _flow_map_kick!(r, zero(X), W.k, W.a, W.w, X, zero(r), zero(T))
    return r
end

# The sums over the labels take a function and an index range, because `sum` adds these pairwise
# and a generator in order. The round-off of the second grows with the number of labels.
function _flow_map_energy(W::_FlowMapWork{T}, X, V) where {T}
    kinetic = sum(eachindex(V)) do p
        w = W.w[p]
        v = ifelse(iszero(w), zero(T), V[p])
        (w * (v / 2)) * v
    end
    field = abs2(norm(_flow_map_loads(W, X)) / sqrt(T(2)))
    return kinetic + field
end

_flow_map_momentum(W::_FlowMapWork, V) = sum(p -> W.w[p] * V[p], eachindex(V))

# Move the labels from (X₀, V₀) through a window with the coefficients C, into W.X and W.V, and
# write G(C) into W.G. The return value is false where a label is not finite.
function _flow_map_sweep!(W::_FlowMapWork, rule, h, X₀, V₀, C)
    X, V = copyto!(W.X, X₀), copyto!(W.V, V₀)
    fill!(W.G, 0)
    for i in eachindex(rule.b)
        ℓ = rule.ℓ[i]
        X .+= (h * rule.d[i]) .* V
        W.c .= view(C, :, 1) .+ ℓ .* view(C, :, 2)
        _flow_map_kick!(W.r, V, W.k, W.a, W.w, X, W.c, h * rule.b[i]) || return false
        view(W.G, :, 1) .+= rule.b[i] .* W.r
        view(W.G, :, 2) .+= (rule.b[i] * ℓ) .* W.r
    end
    # the last drift carries a velocity that is not finite into the position
    X .+= (h * rule.d[end]) .* V
    return all(isfinite, X)
end

# |C M - G| / (a₁ Σw), and zero where all weights are zero. The two divisions keep the scale
# from overflowing.
function _flow_map_residual(W::_FlowMapWork{T}, m, C) where {T}
    total = sum(W.w)
    iszero(total) && return zero(T)
    return norm((C .* [m[1] m[2]] .- W.G) ./ total ./ W.a[1])
end

# Solve C M = G(C) by the iteration C ← G(C) M⁻¹ from C = [ρ(X₀) 0]. The result is the iterate with
# the smallest residual, and its labels at the end of the window stay in W.X and W.V. `state` is
# `:converged`, `:stalled`, or `:infinite` where an iterate moves a label out of the finite numbers.
function _solve_window!(W::_FlowMapWork{T}, rule, h, X₀, V₀) where {T}
    m = _time_mass(rule)
    bound = eps(T) * (1 + W.k[1] * maximum(p -> abs(X₀[p]) + h * abs(V₀[p]), eachindex(X₀)))
    C = hcat(_flow_map_loads(W, X₀), zero(W.r))
    best, least = copy(C), T(Inf)
    count = rises = 0
    while count < _FLOW_MAP_ITERATIONS
        _flow_map_sweep!(W, rule, h, X₀, V₀, C) ||
            return (; C, residual = T(NaN), count, state = :infinite)
        count += 1
        residual = _flow_map_residual(W, m, C)
        if residual < least
            least, rises = residual, 0
            copyto!(best, C)
        else
            rises += 1
        end
        least <= bound && (rises >= 2 || iszero(residual)) && break
        view(C, :, 1) .= view(W.G, :, 1) ./ m[1]
        view(C, :, 2) .= view(W.G, :, 2) ./ m[2]
    end
    _flow_map_sweep!(W, rule, h, X₀, V₀, best)
    state = least <= bound ? :converged : :stalled
    return (; C = best, residual = least, count, state)
end

# The smallest singular value of M^(-1/2) (∂g/∂C) M^(-1/2) for g = C M - G(C) at the fixed start
# (X₀, V₀) of the window, by the tangent map of the sweep. `dX` and `dV` are the derivatives of the
# labels with respect to the 4K coefficients, those of C[:, 1] first. NaN where a derivative is
# not finite.
function _smallest_singular_value(W::_FlowMapWork{T}, rule, h, X₀, V₀, C) where {T}
    K, N = length(W.k), length(X₀)
    n = 2K
    X, V = copy(X₀), copy(V₀)
    dX, dV, wdX = zeros(T, N, 2n), zeros(T, N, 2n), zeros(T, N, 2n)
    A, R = zeros(T, 2n, 2n), zeros(T, n, 2n)
    E, curvature = zeros(T, N, n), zeros(T, N)      # E[p, j] = e_j'(X_p)
    for i in eachindex(rule.b)
        ℓ, s = rule.ℓ[i], h * rule.b[i]
        X .+= (h * rule.d[i]) .* V
        dX .+= (h * rule.d[i]) .* dV
        c = C[:, 1] .+ ℓ .* C[:, 2]
        @inbounds for p in 1:N
            s₁, c₁ = sincos(W.k[1] * X[p])
            sn, cs = s₁, c₁
            q = zero(T)
            for j in 1:K
                E[p, j] = -W.k[j] * W.a[j] * sn
                E[p, K + j] = W.k[j] * W.a[j] * cs
                # k² can overflow where k² a does not
                q -= W.k[j] * (W.k[j] * W.a[j]) * (c[j] * cs + c[K + j] * sn)
                sn, cs = sn * c₁ + cs * s₁, cs * c₁ - sn * s₁
            end
            curvature[p] = q
        end
        wdX .= W.w .* dX
        mul!(R, transpose(E), wdX)
        view(A, 1:n, :) .-= rule.b[i] .* R
        view(A, (n + 1):(2n), :) .-= (rule.b[i] * ℓ) .* R
        dV .-= s .* (curvature .* dX)
        view(dV, :, 1:n) .-= s .* E
        view(dV, :, (n + 1):(2n)) .-= (s * ℓ) .* E
        V .-= s .* (E * c)
    end
    m = _time_mass(rule)
    d = [fill(sqrt(m[1]), n); fill(sqrt(m[2]), n)]
    A ./= d .* transpose(d)
    for i in 1:(2n)
        A[i, i] += 1
    end
    return all(isfinite, A) ? last(svdvals(A)) : T(NaN)
end

# The largest h² ∂ₓ²φ at the labels X of positive weight, or zero where all are negative, and the
# largest eigenvalue of the matrix A of Σ w e_i'(X) e_j'(X) L / (2 Σw), for the coefficients c.
# A follows from the moments of cos(m k₁ X) and sin(m k₁ X) with m = 0, …, 2K; the last index of
# `moments` is m + 1.
function _window_constants!(moments, A, W::_FlowMapWork{T}, h, X, c, total) where {T}
    K = length(W.k)
    fill!(moments, 0)
    curvature = zero(T)
    mh, eh = frexp(h)
    @inbounds for p in eachindex(X, W.w)
        iszero(W.w[p]) && continue
        w = W.w[p] / total
        s₁, c₁ = sincos(W.k[1] * X[p])
        sn, cs = zero(T), one(T)
        q = zero(T)
        for m in 0:(2K)
            moments[1, m + 1] += w * cs
            moments[2, m + 1] += w * sn
            if 1 <= m <= K
                # h k, h², and k² can each overflow where h² k² a c does not
                s = c[m] * cs + c[K + m] * sn
                if !iszero(s)
                    mk, ek = frexp(W.k[m])
                    mka, eka = frexp(W.k[m] * W.a[m])
                    ms, es = frexp(s)
                    q -= ldexp((mh * mh) * (mk * mka) * ms, 2 * eh + ek + eka + es)
                end
            end
            sn, cs = sn * c₁ + cs * s₁, cs * c₁ - sn * s₁
        end
        curvature = max(curvature, q)
    end
    for j in 1:K, i in 1:K

        near, far = abs(i - j) + 1, i + j + 1
        A[i, j] = (moments[1, near] - moments[1, far]) / 2
        A[K + i, K + j] = (moments[1, near] + moments[1, far]) / 2
        A[i, K + j] = -(moments[2, far] + sign(i - j) * moments[2, near]) / 2
        A[K + j, i] = A[i, K + j]
    end
    # A is positive semidefinite, so this is its largest eigenvalue. `eigmax` can fail in LAPACK
    # where all eigenvalues agree to round-off, as for labels on uniform nodes.
    return curvature, first(svdvals(A))
end

# h² (c₊ + G²) / π² of the window from (X₀, V₀) with the coefficients C: the maxima of the two
# constants over the start, the kicks and the end of the window.
function _window_number(W::_FlowMapWork{T}, rule, h, X₀, V₀, C) where {T}
    total, K = sum(W.w), length(W.k)
    X, V = copy(X₀), copy(V₀)
    moments, A = zeros(T, 2, 2K + 1), zeros(T, 2K, 2K)
    constants(c) = _window_constants!(moments, A, W, h, X, c, total)
    c₊, λ = constants(C[:, 1] .- C[:, 2])
    for i in eachindex(rule.b)
        X .+= (h * rule.d[i]) .* V
        W.c .= view(C, :, 1) .+ rule.ℓ[i] .* view(C, :, 2)
        c₊, λ = max.((c₊, λ), constants(W.c))
        _flow_map_kick!(W.r, V, W.k, W.a, W.w, X, W.c, h * rule.b[i])
    end
    X .+= (h * rule.d[end]) .* V
    c₊, λ = max.((c₊, λ), constants(C[:, 1] .+ C[:, 2]))
    # G² = λ (k₁ a₁)² Σw with k₁ a₁ = √(2 / L), and h² or h k₁ can overflow where h² G² does not
    mh, eh = frexp(h)
    mka, eka = frexp(W.k[1] * W.a[1])
    mw, ew = frexp(sqrt(total))
    hG = ldexp(mh * mka * mw, eh + eka + ew) / T(pi)
    return c₊ / T(pi)^2 + hG * λ * hG
end

@doc raw"""
    run!(method::FlowMapIntegrator)

Run the flow-map method over its time span, and return a [`FlowMapSolution`](@ref). The run writes
no file and changes neither the method nor the labels that built it.

The run has the whole windows that `GeometricIntegrators.TimeSeries(t₀, t₁, tstep)` has steps, so
it can end before ``t_1``, and a span shorter than `tstep` has no window. The errors are those of
[`FlowMapIntegrator`](@ref).
"""
function run!(method::FlowMapIntegrator{T}) where {T}
    (; modes, tstep, substeps, on_failure) = method
    # the series has the first index 0, which `collect` and a comprehension keep and `append!` drops
    times = append!(T[], GeometricIntegrators.TimeSeries(method.tspan..., tstep))
    N = length(times) - 1
    rule = _particle_rule(T, substeps)
    initial = deepcopy(method.labels)
    X, V = Vector{T}(vec(initial.particles.x)), Vector{T}(vec(initial.particles.v))
    W = _FlowMapWork(modes, Vector{T}(vec(initial.particles.w)))
    coefficients = zeros(T, 2 * modes.K, 2, N)
    energy, momentum = T[_flow_map_energy(W, X, V)], T[_flow_map_momentum(W, V)]
    residual, iterations, singular_value, converged = T[], Int[], T[], Bool[]
    charge_singular_values, window_number = zeros(T, 2, N), T[]
    time_scale = transpose(collect(sqrt.(_time_mass(rule))))
    for n in 1:N
        window = "window $n, from t = $(times[n]) to t = $(times[n + 1])"
        solve = _solve_window!(W, rule, tstep, X, V)
        solve.state === :infinite && error("run!: a label is not finite in $window")
        all(x -> abs(x) <= _largest_position(modes), W.X) ||
            error("run!: a label is more than 1/√eps periods from the origin after $window")
        if solve.state === :stalled
            text = "run!: the field equation does not converge in $window: the residual is " *
                   "$(solve.residual) after $(solve.count) iterations. Take a smaller tstep."
            on_failure === :error && error(text)
            all(converged) && @warn text *
                  " The run goes on, and the update of such a window is not symplectic."
        end
        σ = _smallest_singular_value(W, rule, tstep, X, V, solve.C)
        σ >= sqrt(eps(T)) ||
            error("run!: the field equation is singular in $window: its smallest normalised " *
                  "singular value is $σ, not at least √eps. Take another tstep.")
        # the labels at the end of the window stay in W.X and W.V
        push!(window_number, _window_number(W, rule, tstep, X, V, solve.C))
        charge_singular_values[:, n] .= svdvals(solve.C .* time_scale)
        copyto!(X, W.X)
        copyto!(V, W.V)
        coefficients[:, :, n] .= solve.C
        push!(energy, _flow_map_energy(W, X, V))
        push!(momentum, _flow_map_momentum(W, V))
        isfinite(energy[end]) || error("run!: the energy is not finite after $window")
        push!(residual, solve.residual)
        push!(iterations, solve.count)
        push!(singular_value, σ)
        push!(converged, solve.state === :converged)
    end
    isfinite(energy[1]) && isfinite(momentum[1]) ||
        error("run!: the energy or momentum is not finite at t = $(times[1])")
    final = deepcopy(initial)
    vec(final.particles.x) .= X
    vec(final.particles.v) .= V
    potential = SpaceTimePotential(modes, times, tstep, coefficients)
    return FlowMapSolution(
        method.f0, potential, substeps, initial, final, energy, momentum,
        residual, iterations, singular_value, converged, charge_singular_values,
        window_number)
end
