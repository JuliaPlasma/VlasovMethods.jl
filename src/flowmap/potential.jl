# The trial space of the flow-map method: the Fourier modes in x, the potential of degree 1 in t in
# each window, and the quadrature rule in t that moves the labels and tests the field equation.

# Whether `n` is a count: an integer of at least 1 that fits into an `Int`, and no `Bool`.
_is_count(n) = n isa Integer && !(n isa Bool) && 1 <= n <= typemax(Int)

@doc raw"""
    FourierModes(L, K)

The space of the ``K`` lowest pairs of Fourier modes of the period ``L``, without the constant:

```math
e_j(x) = a_j \cos(k_j x) , \qquad e_{K+j}(x) = a_j \sin(k_j x) , \qquad
k_j = \frac{2 \pi j}{L} , \qquad a_j = \frac{\sqrt{2 / L}}{k_j} , \qquad j = 1, \dots, K .
```

The ``2K`` functions are orthonormal in ``\int_0^L f'(x) \, g'(x) \, dx``.

The fields are `L`, a floating-point number, and `K`, an `Int`. An `Int` period becomes a
`Float64`. The constructor throws an `ArgumentError` when `K` is not an integer of at least 1, or
when `L` is not finite and positive.
"""
struct FourierModes{T <: AbstractFloat}
    L::T
    K::Int

    function FourierModes(L::Real, K)
        _is_count(K) || throw(ArgumentError(
            "FourierModes: the number K of modes is an integer of at least 1, got $K"))
        l = float(L)
        isfinite(l) && l > 0 || throw(ArgumentError(
            "FourierModes: the period L is finite and positive, got $L"))
        return new{typeof(l)}(l, Int(K))
    end
end

# The wave numbers k_j and the amplitudes a_j of the modes.
_wave_numbers(m::FourierModes{T}) where {T} = T[2 * T(pi) * j / m.L for j in 1:(m.K)]
_amplitudes(m::FourierModes, k) = sqrt(2 / m.L) ./ k

@doc raw"""
    SpaceTimePotential

The potential ``\phi(t, x)`` of a [`FlowMapSolution`](@ref). It is of degree 1 in ``t`` in each
window ``[t_{n-1}, t_n]`` and jumps between windows. With ``\ell = 2 (t - t_{n-1}) / h - 1`` in
``[-1, 1]`` and the basis ``e_i`` of [`FourierModes`](@ref),

```math
\phi(t, x) = \sum_{i = 1}^{2K} \left( C_{i1} + C_{i2} \, \ell \right) e_i(x) ,
\qquad C = \mathtt{coefficients[:, :, n]} .
```

    φ(t, x)

The potential at the time `t` and the position `x`, a number of the element type `T` of the run.
[`electric_field(φ, t, x)`](@ref electric_field(::SpaceTimePotential, ::Real, ::Real)) is the
field ``-\partial_x \phi``, the force on a label. Both broadcast over times and positions.

`t` is any time of the run, not a window end only. A window end belongs to the window that starts
there, and the last one to the last window. A `t` counts as a window end within
``4 \, \varepsilon`` times the larger size of the first and the last window end, as in
[`FlowMapSolution`](@ref). `x` is any finite position, and ``\phi`` has the period ``L``.

Both throw an `ArgumentError` for a `t` outside the run, for a run with no window, and for an `x`
that is not finite in `T`.

# Fields

  - `modes`: the [`FourierModes`](@ref).
  - `times`: the `N + 1` window ends, the start included.
  - `tstep`: the length ``h`` of a window.
  - `coefficients`: the `2K × 2 × N` array of the coefficients.
"""
struct SpaceTimePotential{T <: AbstractFloat}
    modes::FourierModes{T}
    times::Vector{T}
    tstep::T
    coefficients::Array{T, 3}
end

Base.broadcastable(φ::SpaceTimePotential) = Ref(φ)

# The number of windows before the window end s, and `nothing` where s is no window end.
function _nearest_window_end(φ::SpaceTimePotential{T}, s::T) where {T}
    (; times, tstep) = φ
    isfinite(s) || return nothing
    n = round(Int, clamp((s - first(times)) / tstep, 0, length(times) - 1))
    tolerance = 4 * eps(T) * max(abs(first(times)), abs(last(times)))
    return abs(s - times[n + 1]) <= tolerance ? n : nothing
end

# The window that holds the time t, and ℓ in [-1, 1] there.
function _window_at(φ::SpaceTimePotential{T}, t::Real) where {T}
    (; times, tstep) = φ
    s, N = T(t), length(times) - 1
    N >= 1 || throw(ArgumentError(
        "SpaceTimePotential: the run has no window, so it has no potential"))
    n = _nearest_window_end(φ, s)
    n === nothing || return n == N ? (N, one(T)) : (n + 1, -one(T))
    first(times) < s < last(times) || throw(ArgumentError(
        "SpaceTimePotential: t = $t is not in the run from $(first(times)) to $(last(times))"))
    m = searchsortedlast(times, s)
    return m, 2 * (s - times[m]) / tstep - 1
end

# Σ_j term(j, c_j, c_{K+j}, cos k_j x, sin k_j x) with the coefficients c at the time t. The higher
# modes come from the first one by the addition theorem.
function _sum_modes(term, φ::SpaceTimePotential{T}, t::Real, x::Real) where {T}
    n, ℓ = _window_at(φ, t)
    isfinite(T(x)) || throw(ArgumentError("SpaceTimePotential: x is finite in $T, got $x"))
    (; L, K) = φ.modes
    C = view(φ.coefficients, :, :, n)
    s₁, c₁ = sincos(2 * T(pi) / L * mod(T(x), L))
    sn, cs = s₁, c₁
    total = zero(T)
    for j in 1:K
        total += term(j, C[j, 1] + ℓ * C[j, 2], C[K + j, 1] + ℓ * C[K + j, 2], cs, sn)
        sn, cs = sn * c₁ + cs * s₁, cs * c₁ - sn * s₁
    end
    return total
end

function (φ::SpaceTimePotential{T})(t::Real, x::Real) where {T}
    a₁ = _amplitudes(φ.modes, 2 * T(pi) / φ.modes.L)
    return _sum_modes((j, c, s, cs, sn) -> a₁ / j * (c * cs + s * sn), φ, t, x)
end

"""
    electric_field(φ::SpaceTimePotential, t, x)

The field ``-\\partial_x \\phi`` of a [`SpaceTimePotential`](@ref) at the time `t` and the position
`x`, a number of the element type of `φ`. The times, the positions and the errors are those of
`φ(t, x)`.
"""
function electric_field(φ::SpaceTimePotential, t::Real, x::Real)
    slope = sqrt(2 / φ.modes.L)     # k_j a_j for each j
    return _sum_modes((_, c, s, cs, sn) -> slope * (c * sn - s * cs), φ, t, x)
end

# The rule of a window on [0, 1]: `substeps` times Suzuki's composition of order 4 of the position
# Verlet step. `d` are the lengths of the drifts, one more than the kicks, `b` those of the kicks,
# and ℓ = 2t - 1 at the times t of the kicks. The numbers are rounded to `T` once, at the end.
function _particle_rule(::Type{T}, substeps::Int) where {T}
    p = 1 / (4 - cbrt(4.0))
    b = repeat([p, p, 1 - 4p, p, p], substeps) ./ substeps
    d = [b[1] / 2; (b[1:(end - 1)] .+ b[2:end]) ./ 2; b[end] / 2]
    t = cumsum(d)[1:length(b)]
    return (; d = T.(d), b = T.(b), ℓ = T.(2 .* t .- 1))
end

# The diagonal of the mass matrix in time under the rule. Its other entry is Σ b ℓ, which is zero
# because the rule is symmetric.
_time_mass(rule) = (sum(rule.b), sum(rule.b .* rule.ℓ .^ 2))
