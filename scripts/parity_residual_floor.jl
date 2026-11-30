# Probe: the round-off floor of the residual of the f⁺ solve of the grid `ParitySplitting`
# against the terms of its residual bound. For each state and step τ, the first half step of f⁻
# is taken, and the f⁺ solve runs with `tol = 0` for its 10 default iterations; the floor is the
# ‖F‖₂ that it ends at. The table gives the floor in units of eps(T) times ‖F0 + f⁺‖₂ (the even
# part), ‖f⁻‖₂ (the odd part) and τ ‖P(f⁻, h(F0 + f⁺))‖₂ (the bracket term of the residual).
# A solve with the default tol = 4 eps(T) meets a bound whose unit is above floor / 4.
# A floor of exactly 0, a solve that meets `tol = 0`, prints `0`; a zero term prints `Inf`, or
# `NaN` with a zero floor.
# The states are (1 + 0.2 cos(x/2)) e^{-v²/2} s(v), with s = v (odd), 1 + v (mixed) and 1 (even),
# on 16 × 32 nodes of [0, 4π) × [−7.5, 7.5], with the default background.
# Run, from the repository root:
#   julia --startup-file=no --project=scripts scripts/parity_residual_floor.jl
using LinearAlgebra, Printf
using PoissonSolvers: FFTWBasis, Potential
using VlasovMethods
using VlasovMethods: parity_split, _parity_bracket, _parity_field, _parity_fminus_step,
                     _parity_fplus_step

function grid_model(T, s)
    xd = (zero(T), T(4π))
    dist = GridDistribution(zeros(T, 16, 32), xd, (-T(7.5), T(7.5)))
    dist.values .= (1 .+ T(0.2) .* cos.(dist.x ./ 2)) .* exp.(-dist.v' .^ 2 ./ 2) .*
                   s.(dist.v')
    return VlasovPoisson(dist, Potential(FFTWBasis(xd, 16)))
end

function floor_ratios(T, s, τ)
    model = grid_model(T, s)
    m = ParitySplitting(model, (0, 1), τ; tol = 0)
    nx = size(m.initial, 1)
    τ = T(τ)
    kinetic = repeat(collect(model.distribution.v) .^ 2 ./ 2; inner = nx)
    F0 = repeat(m.background; inner = nx)
    fp, fm = vec.(parity_split(m.initial, m.background))
    fm = _parity_fminus_step(m, kinetic, F0, fp, fm, τ)
    floor = try
        _parity_fplus_step(m, kinetic, F0, fp, fm, τ)
        zero(T)
    catch e
        parse(T, match(r"‖F‖ = (\S+) after", e.msg)[1])
    end
    g = F0 .+ fp
    P = τ * norm(_parity_bracket(m.arakawa, fm, _parity_field(m, g) .+ kinetic))
    return floor ./ (eps(T) .* (norm(g), norm(fm), P))
end

@printf("%-8s %-6s %5s  %12s %12s %12s\n", "T", "state", "τ", "‖F0 + f⁺‖", "‖f⁻‖",
    "τ‖P(f⁻,h)‖")
for T in (Float32, Float64),
    (name, s) in (("odd", v -> v), ("mixed", v -> 1 + v),
        ("even", v -> one(v))), τ in (0.01, 0.1, 0.5)
    r = floor_ratios(T, s, τ)
    @printf("%-8s %-6s %5.2f  %12.3g %12.3g %12.3g\n", T, name, τ, r...)
end
