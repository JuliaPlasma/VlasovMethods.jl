# Measure the relaxation rates of the coadjoint-orbit collision operator at several ħ and one ν.
#
#   julia --startup-file=no --project=. scripts/coadjoint_collision_rates.jl
#
# The initial state is a Maxwellian of temperature T_eq with the drift u and a density mode k = 1/2
# of 10 %, on L = 4π and a lattice of N modes that covers |v| ≤ 6, so ħ = 24 / N. Collision steps of
# length dt run up to t = 0.2 / ν. The linear Fokker–Planck operator ν ∂_v (v f + T_eq ∂_v f) gives
# the rate ν for the mean momentum and 2ν for the kinetic energy above equilibrium. Each line prints
# the two measured rates relative to these, and the decay rate of the density mode relative to
# ν ħ² k² / (16 T_eq). The last lines repeat one run with the rank caps rmax = 40, which holds the
# Maxwellian, and 16, which does not. Uses public VlasovMethods names only. The script stops with
# an error where a run at ħ ≤ 0.375 misses ν by more than 2 % or 2ν by more than 3 %, or where two
# neighbouring ħ give rates that differ by more than 5 %.

using LinearAlgebra: BLAS
using VlasovMethods

BLAS.set_num_threads(1)

function _density_mode(d)
    n = vec(sum(abs2.(d.U) .* d.Λ', dims = 2))
    return abs(sum(n[j] * cispi(-2 * (j - 1) / length(n)) for j in eachindex(n))) / sum(n)
end

function _rates(::Type{T}, N, ν, dt, u, T_eq; rmax = N) where {T}
    basis = CoadjointFourierBasis((zero(T), T(4π)), N; hbar = 24 / N)
    coll = CoadjointLindbladCollision(basis; ν, T_eq, rmax)
    ws = CoadjointCollisionWorkspace(coll)
    f0(x, v) = (1 + cos(x / 2) / 10) * exp(-(v - u)^2 / (2 * T_eq))
    d = CoadjointOrbitDistribution(basis, f0; rmax)
    weights = exp.(-basis.T_kin ./ T_eq)
    thermal = sum(weights .* basis.T_kin) / sum(weights)
    momentum(i) = i.momentum / i.mass
    excess(i) = i.energy_kinetic / i.mass - thermal
    before, mode = coadjoint_invariants(d), _density_mode(d)
    steps = round(Int, 0.2 / ν / dt)
    for _ in 1:steps
        coadjoint_collision_step!(d, coll, dt, ws)
    end
    after, νt = coadjoint_invariants(d), ν * steps * dt
    p = -log(momentum(after) / momentum(before)) / νt
    e = -log(excess(after) / excess(before)) / (2 * νt)
    change = _density_mode(d) / mode - 1
    n = -log1p(change) / νt / ((24 / N)^2 / (64 * T_eq))
    println("$T, N = $N, rmax = $rmax, ν = $ν, dt = $dt, u = $u, T_eq = $T_eq: ",
        "momentum $(round(p; digits = 4)), energy $(round(e; digits = 4)), ",
        "density $(round(n; digits = 2)) (change $(round(change; sigdigits = 3)))")
    return p, e
end

for T in (Float64, Float32),
    (ν, u, T_eq, Ns) in ((0.1, 1.0, 1.0, (32, 64, 128)), (1.0, 1.0, 1.0, (32, 64)),
        (0.1, 2.5, 1.0, (32, 64)), (0.1, 1.0, 0.5, (64, 96)))

    rates = [_rates(T, N, ν, 0.05, u, T_eq) for N in Ns]
    for ((p, e), N) in zip(rates, Ns)
        N < 64 || abs(p - 1) <= 0.02 && abs(e - 1) <= 0.03 ||
            error("the rates miss ν or 2ν")
    end
    for (a, b) in zip(rates, rates[2:end])
        all(@. abs(b / a - 1) <= 0.05) || error("the rates at two values of ħ differ")
    end
end
for rmax in (40, 16)
    _rates(Float64, 64, 0.1, 0.05, 1.0, 1.0; rmax)
end
