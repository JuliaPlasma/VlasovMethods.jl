# The diagnostics of the flow-map method: the loop integral of labels that any particle method moves,
# and the dual residual of a window of a run.

# The sum of m 2^e and n 2^f as a pair of this form, for terms beyond the range of the type. A sum of
# zero has the lowest exponent, so that it does not set the scale of the next sum.
function _add_scaled((m, e), (n, f))
    top = max(e, f)
    s, shift = frexp(ldexp(m, e - top) + ldexp(n, f - top))
    return (s, iszero(s) ? typemin(Int) ÷ 2 : top + shift)
end

# Write 2^-e (a - a[1]) into x and return e, for which the largest entry of 2^-e a is below 1. The
# difference of two entries of a can overflow, and that of the scaled ones cannot.
function _shift_and_scale!(x, a, ::Type{T}) where {T}
    x .= T.(a)
    e = last(frexp(maximum(abs, x)))
    x .= ldexp.(x, -e)
    x .-= x[1]
    return e
end

@doc raw"""
    loop_integral(w, X, V)

The integral ``\sum_p w_p \oint V_p \, dX_p`` over a closed loop of label states. Row ``p`` of the
matrices `X` and `V` is a label, and column ``m`` is the state of all labels at the point
``2 \pi (m - 1) / M`` of the loop, for `M` columns. `w` holds the weight of each label, as a vector
or as a matrix of one row.

A map that is symplectic in ``\sum_p w_p \, dX_p \wedge dV_p`` keeps this number. To test the
update of a particle method, take a loop of initial states, move each column with a run of its
own, and compare the integral before and after. The test is necessary and not sufficient. It needs
an initial integral that is not zero, and a loop so small that `M` points resolve its image.

The derivative along the loop is that of the trigonometric interpolant, so the integral is exact
where `X` and `V` are trigonometric polynomials of a degree below `M / 2`. The loop closes in
``x``: do not take the positions modulo a period.

The result has the floating-point type to which the element types of the three arrays promote, and
`Float64` for integers. A label of weight zero does not count, whatever its state. A weight can be
negative. The result is `NaN` where a weight is not finite, or where the state of a label of
another weight is not finite. With no labels it is zero.

It throws an `ArgumentError` for fewer than 3 points, whose integral is zero for each loop, and for
element types that promote to no concrete real type or to one without a floating-point type, such as
dual numbers. It throws a `DimensionMismatch` where the sizes differ.
"""
function loop_integral(w::AbstractVecOrMat, X::AbstractMatrix, V::AbstractMatrix)
    Base.require_one_based_indexing(w, X, V)
    N, M = size(X)
    size(V) == (N, M) && size(w) in ((N,), (1, N)) || throw(DimensionMismatch(
        "loop_integral: X and V have one size and w has one weight for each row, got " *
        "$(size(X)), $(size(V)) and $(size(w))"))
    M >= 3 || throw(ArgumentError(
        "loop_integral: a loop has at least 3 points, one for each column, got $M"))
    S = promote_type(eltype(w), eltype(X), eltype(V))
    isconcretetype(S) && S <: Real && float(S) <: AbstractFloat || throw(ArgumentError(
        "loop_integral: the element types promote to a floating-point type, got $S"))
    T = float(S)
    K = promote_type(T, Float64)
    # 2π/M times the derivative at the point i has the entry d[i - j] at the point j
    half = isodd(M) ? (r -> inv(sinpi(K(r) / M))) : (r -> cospi(K(r) / M) / sinpi(K(r) / M))
    d = K[(isodd(r) ? -1 : 1) * K(pi) / M * half(r) for r in 1:(M - 1)]
    # each term is a mantissa and an exponent, because its factors can overflow where the sum does not
    terms = Tuple{K, Int}[]
    x, v = zeros(K, M), zeros(K, M)
    for p in 1:N
        iszero(w[p]) && continue
        # a constant does not change the integral, and its round-off does
        e = _shift_and_scale!(x, view(X, p, :), T) + _shift_and_scale!(v, view(V, p, :), T)
        a, b = maximum(abs, x), maximum(abs, v)
        wp = T(w[p])
        isfinite(wp) && isfinite(a) && isfinite(b) || return T(NaN)
        (iszero(a) || iszero(b)) && continue
        x ./= a
        v ./= b
        s = zero(K)
        for i in 2:M, j in 1:(i - 1)

            s += d[i - j] * (v[i] * x[j] - v[j] * x[i])
        end
        iszero(s) && continue
        parts = frexp.((K(wp), a, b, s))
        push!(terms, (prod(first, parts), e + sum(last, parts)))
    end
    isempty(terms) && return zero(T)
    # `reduce` adds pairwise, so the round-off does not grow with the number of labels
    return T(ldexp(reduce(_add_scaled, terms)...))
end

# The most pieces of a window in the integral of `dual_residual`.
const _DUAL_RESIDUAL_PIECES = 2^14

# x .+= dx by compensated summation. `carry` holds the round-off of the sums so far, and starts at
# zero.
function _add_with_carry!(x, carry, dx)
    @inbounds for p in eachindex(x, carry, dx)
        x[p], carry[p] = compensated_summation(x[p], dx[p], carry[p])
    end
    return x
end

# (∫ |c(t) - ρ(X(t))|² dt)^(1/2) over a window, for the exact path X(t) from (X₀, V₀) in the
# potential with the coefficients C, by M steps of order 4 for the path and Boole's rule at their
# ends. M is a multiple of 4. The integrand is close to a polynomial of degree 4 in t, for which
# Boole's rule is exact and Simpson's rule is not. The path is added up with a carry: its round-off
# would grow with M otherwise, and hide a small residual.
function _dual_residual(W::_FlowMapWork{T}, rule, h, X₀, V₀, C, M) where {T}
    X, V = copyto!(W.X, X₀), copyto!(W.V, V₀)
    carry_X, carry_V, step = zero(X), zero(V), zero(X)
    function drift!(s)
        step .= s .* V
        _add_with_carry!(X, carry_X, step)
    end
    τ = h / M
    values = zeros(T, M + 1)
    for i in 0:M
        if i > 0
            for q in eachindex(rule.b)
                drift!(τ * rule.d[q])
                ℓ = (2 * i - 1 + rule.ℓ[q]) / M - 1
                W.c .= view(C, :, 1) .+ ℓ .* view(C, :, 2)
                fill!(step, 0)
                _flow_map_kick!(W.r, step, W.k, W.a, W.w, X, W.c, τ * rule.b[q]) ||
                    return T(NaN)
                _add_with_carry!(V, carry_V, step)
            end
            drift!(τ * rule.d[end])
        end
        # a kick of the length zero gives the loads
        W.c .= view(C, :, 1) .+ (T(2 * i) / M - 1) .* view(C, :, 2)
        _flow_map_kick!(W.r, step, W.k, W.a, W.w, X, W.c, zero(T)) || return T(NaN)
        W.r .-= W.c
        weight = isodd(i) ? 32 : i % 4 == 2 ? 12 : 0 < i < M ? 14 : 7
        values[i + 1] = sqrt(T(weight)) * norm(W.r)
    end
    return sqrt(2 * τ / 45) * norm(values)
end

@doc raw"""
    dual_residual(sol::FlowMapSolution, n)

The dual residual of the window `n` of a run of the flow-map method,

```math
\Big( \int_{t_{n-1}}^{t_n} \| \phi(t) - \rho(X(t)) \|^2 \, dt \Big)^{1/2} , \qquad
\| \psi \|^2 = \int_0^L \psi'(x)^2 \, dx .
```

``\phi`` is the potential of the window, ``\rho(X)`` that of the labels at ``X``, in the span of
the modes, and ``X(t)`` the exact path of the labels in ``\phi`` from their state at the start of
the window. The path is computed for this integral, because the kicks of the scheme define none.

The number measures how far ``X(t)`` and ``\phi`` are from a solution of the equations with the
modes of the run. Where `window_number` is below 1 it bounds the distance to the solution **with
the same end positions of the labels**, up to a factor. It is no bound for the error that
accumulates over windows. The residual of the field equation, `residual`, is another number: it is
at round-off for each window that converged. The dual residual falls with ``h^{5/2}``, because the
potential is of degree 1 in ``t``.

The path and the integral are of order 4 or higher in the number of pieces of the window. This
number starts at 8, or where the phase of the last mode along the fastest label turns by at most 1
in a piece, but at 8192 at most. It is doubled until the result changes by at most
``\sqrt\varepsilon`` of its value, or by the round-off of ``\rho(X)``. This last change is an
estimate of the error and no bound. In `Float64`, where that phase turns by 1 to 2 in each of 16384
pieces, two values can agree by chance and the error can be larger than the change.

The function moves the labels again through the windows before `n`, so its cost grows with `n`. The
result has the element type of the run, and is zero where all label weights are zero. Labels of
weight zero do not count.

It throws an `ArgumentError` where `n` is not the number of a window, and an `ErrorException` where
the integral does not converge with 16384 pieces, or where that phase turns by 2 or more in each of
them.
"""
function dual_residual(sol::FlowMapSolution{T}, n) where {T}
    φ, h = sol.potential, sol.potential.tstep
    N = size(φ.coefficients, 3)
    N >= 1 || throw(ArgumentError("dual_residual: the run has no window"))
    _is_count(n) && n <= N || throw(ArgumentError(
        "dual_residual: n is the number of a window, an integer from 1 to $N, got $n"))
    (; x, v, w) = sol.initial_labels.particles
    # a label of weight zero does not change ρ
    charged = findall(!iszero, vec(w))
    isempty(charged) && return zero(T)
    X, V = Vector{T}(vec(x)[charged]), Vector{T}(vec(v)[charged])
    W = _FlowMapWork(φ.modes, Vector{T}(vec(w)[charged]))
    rule = _particle_rule(T, sol.substeps)
    for m in 1:(n - 1)
        _flow_map_sweep!(W, rule, h, X, V, view(φ.coefficients, :, :, m))
        copyto!(X, W.X)
        copyto!(V, W.V)
    end
    C = view(φ.coefficients, :, :, Int(n))
    reach = W.k[1] * maximum(p -> abs(X[p]) + h * abs(V[p]), eachindex(X))
    noise = eps(T) * (1 + reach) * sqrt(h) * W.a[1] * sum(W.w)
    piece = _particle_rule(T, 1)
    unresolved = "dual_residual: the integral over window $n does not converge with " *
                 "$_DUAL_RESIDUAL_PIECES pieces"
    # A mode that turns by 2π along a label in each piece has the same phase at all their ends, and
    # gives the same wrong value twice. So a mode turns by at most 1 in a piece of the first number.
    # That number is at most half of the largest one, so that two values are compared; the turns in
    # the pieces of these two are below 4 and 2.
    turn = W.k[end] * (h * maximum(abs, V))
    turn < 2 * _DUAL_RESIDUAL_PIECES || error(unresolved)
    M = 8
    while M < min(turn, _DUAL_RESIDUAL_PIECES ÷ 2)
        M *= 2
    end
    value = _dual_residual(W, piece, h, X, V, C, M)
    while M < _DUAL_RESIDUAL_PIECES
        M *= 2
        last_value, value = value, _dual_residual(W, piece, h, X, V, C, M)
        abs(value - last_value) <= max(sqrt(eps(T)) * value, noise) && return value
    end
    error(unresolved)
end
