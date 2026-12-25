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

The fields are `L`, a floating-point number, and `K`, an `Int`. An integer period becomes a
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
