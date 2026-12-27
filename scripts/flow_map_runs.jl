# The runs of the flow-map method to t = 30 for strong Landau damping, two streams and a bump on the
# tail, beside a splitting reference, the numerical flow iteration and a particle-in-cell method.
#
#   julia --threads=4 --project=scripts scripts/flow_map_runs.jl --part landau [--results-dir dir] \
#       [--runs-dir dir]
#
# The parts are `order`, `structure`, `landau`, `two_stream` and `bump_on_tail`. Each is a process of
# its own and writes one table, `flow_map_<part>.tsv`, to `--results-dir`. The committed tables are in
# `docs/src/scripts/flow_map/`. The settings of every row are constants of this file.
#
# The equation is ∂ₜf + v ∂ₓf + F ∂ᵥf = 0 with F = -∂ₓφ and ∂ₓF = ∫ f dv - 1. Only the rows of the
# flow-map method run the package. The reference, the other methods and the evaluation of f from a
# stored history are written here, so that an error of the package cannot cancel. The particle and
# Gauss methods start from the labels of a flow-map row.

include(joinpath(@__DIR__, "options.jl"))
include(joinpath(@__DIR__, "..", "test", "helpers", "flow_map_reference.jl"))

using FFTW: irfft, rfft
using LinearAlgebra: BLAS, det, qr, svd
using StableRNGs: StableRNG

# ---- the problems and the settings ----

maxwell(v) = exp(-v^2 / 2) / sqrt(2 * oftype(v, pi))
beam(v) = 9 * maxwell(v) / 10 + exp(-(2v - 9)^2 / 2) / (5 * sqrt(2 * oftype(v, pi)))
bump_on_tail(x, v) = (1 - 3 * cos(3x / 10) / 100) * beam(v)

# `cut` is the velocity span of the labels. The reference has the velocities -`wide` to `wide`, and the
# error points -`vmax` to `vmax`. `history_charge` is the charge error at t = 30 of a compressed exact
# history, found at the tolerance 1e-2.
const PROBLEMS = (
    landau = (f₀ = landau, k = 1 / 2, cut = (-6.0, 6.0), wide = 8.0, vmax = 6.0,
        history_charge = 7.947444e-3),
    two_stream = (f₀ = two_stream, k = 1 / 2, cut = (-6.0, 6.0), wide = 8.0, vmax = 6.0,
        history_charge = 3.803237e-3),
    bump_on_tail = (
        f₀ = bump_on_tail, k = 3 / 10, cut = (-6.0, 7.5), wide = 10.0, vmax = 10.0,
        history_charge = 9.416069e-3))

const FINAL_TIME = 30.0
const TIMES = (10.0, 20.0, 30.0)
const LIMIT_FACTOR = 3
const LADDER = (8, 12, 16)
const SEED = 20261227

period(p) = 2pi / p.k

# The number of label velocities: the smallest multiple of 256 with k_max T Δv ≤ 0.7.
function label_velocities(p, K)
    256 * ceil(Int, p.k * K * FINAL_TIME * (p.cut[2] - p.cut[1]) / 0.7 / 256)
end

# The rows of the flow-map method. The first three are the ladder in the number of modes. Each other
# row changes one setting of the row K = 12, and the window of the length 1 has 2 substeps.
function flow_map_rows(p)
    row(name, K; h = 0.25, substeps = 1, nx = 4K,
        nv = label_velocities(p, K), shift = 0) = (;
        name, K, h, substeps, nx, nv, shift)
    return [[row("K=$K", K) for K in LADDER];
            row("h=0.5", 12; h = 0.5);
            row("h=1, 2 substeps", 12; h = 1.0, substeps = 2);
            row("labels in x doubled", 12; nx = 96);
            row("labels in v doubled", 12; nv = 2 * label_velocities(p, 12));
            [row("lattice, shift $s", 12; shift = s) for s in 1:2]]
end

# The rows with a dual residual: one number of modes and labels, and three lengths of the window. It
# moves the labels through all windows before its own, so it costs more than the run.
const DUAL_ROWS = ("K=12", "h=0.5", "h=1, 2 substeps")

const REFERENCE = (nx = 256, nv = 2048, dt = 0.1, K = 48)
const COARSE_REFERENCE = (nx = 128, nv = 1024, dt = 0.2, K = 32)
const POINTS = (nx = 64, nv = 1024, shifts = 2)
const RANKS = (1, 2, 3, 4, 6, 8, 11, 15, 20)
const TIME_SPLINES = (12, 16, 24, 32, 48, 64, 96)

# The part `order`: windows of the lengths `hs` up to `t`, with K modes and nx × nv labels, against the
# classical Runge–Kutta method with `steps` steps.
const ORDER = (; problems = PROBLEMS, t = 2.0, hs = (0.5, 0.25, 0.125, 0.0625),
    K = 8, nx = 32, nv = 256, steps = 1024)

# ---- the sums over labels and over points ----

# The labels are added in this many pieces, so that the result does not depend on the threads.
const PIECES = 16

# The density coefficients (2 / L) Σ w cos(j k₁ x) and (2 / L) Σ w sin(j k₁ x), j = 1, …, K.
function density(x::AbstractVector{T}, w, k₁, K) where {T}
    length(w) == length(x) || throw(DimensionMismatch(
        "density: $(length(x)) positions have $(length(w)) weights"))
    parts = zeros(T, 2K, PIECES)
    Threads.@threads for q in 1:PIECES
        r = zeros(T, 2K)
        @inbounds for p in ((q - 1) * length(x) ÷ PIECES + 1):(q * length(x) ÷ PIECES)
            s₁, c₁ = sincos(k₁ * x[p])
            s, c = s₁, c₁
            for j in 1:K
                r[j] += w[p] * c
                r[K + j] += w[p] * s
                s, c = s * c₁ + c * s₁, c * c₁ - s * s₁
            end
        end
        parts[:, q] .= r
    end
    return vec(sum(parts; dims = 2)) .* (k₁ / T(pi))
end

# The coefficients of sin(j k₁ x) and cos(j k₁ x) in the force of the density ρ: ∂ₓF = ρ - mean.
function force_coefficients(ρ::AbstractVector{T}, k₁) where {T}
    K = length(ρ) ÷ 2
    k = k₁ .* T.(1:K)
    return [ρ[1:K] ./ k; .-ρ[(K + 1):(2K)] ./ k]
end

@inline function force_at(F, k₁, x::T) where {T}
    K = size(F, 1) ÷ 2
    s₁, c₁ = sincos(k₁ * x)
    s, c, total = s₁, c₁, zero(T)
    @inbounds for j in 1:K
        total += F[j] * s + F[K + j] * c
        s, c = s * c₁ + c * s₁, c * c₁ - s * s₁
    end
    return total
end

function kick!(v, x, F, k₁, s)
    Threads.@threads for p in eachindex(v, x)
        @inbounds v[p] += s * force_at(F, k₁, x[p])
    end
    return v
end

# ---- a stored history of kicks and drifts ----

# The number of steps of the length h that end at the time t.
function step_count(t, h)
    n = round(Int, t / h)
    n * h ≈ t || throw(ArgumentError("step_count: no step of the length $h ends at t = $t"))
    return n
end

# `force[:, i, n]` belongs to the kick i of the step n, whose length is `kicks[i]`. `drifts[i]` comes
# before it, and the last drift ends the step.
struct KickHistory{T}
    k₁::T
    drifts::Vector{T}
    kicks::Vector{T}
    force::Array{T, 3}
end

# Suzuki's composition of the step h, and the Strang step.
function suzuki_step(::Type{T}, h, substeps = 1) where {T}
    ((d, b, _) = suzuki(substeps); (T.(h .* d), T.(h .* b)))
end
strang_step(::Type{T}, h) where {T} = (T[h / 2, h / 2], T[h])

# The point from which (x, v) comes in n steps.
function trace_back(H::KickHistory{T}, n, x::T, v::T) where {T}
    for m in n:-1:1
        x -= H.drifts[end] * v
        for i in reverse(eachindex(H.kicks))
            v -= H.kicks[i] * force_at(view(H.force, :, i, m), H.k₁, x)
            x -= H.drifts[i] * v
        end
    end
    return x, v
end

# ---- the reference: a splitting method on a grid, with Fourier transforms in x and v ----

"""
    splitting_reference(p, settings, t; T = Float64)

Suzuki's composition of drifts and kicks on `nx × nv` points with the step `dt` up to `t`. The result
is the history of the force in `K` modes and `charge`, the density coefficients at each step end.
"""
function splitting_reference(p, (; nx, nv, dt, K), t; T = Float64)
    2K < nx ||
        throw(ArgumentError("splitting_reference: $K modes need more than $nx points"))
    n, k₁ = step_count(t, dt), T(p.k)
    x = T[period(p) * (i - 1) / nx for i in 1:nx]
    v = T[p.wide * (2 * (j - 1) / nv - 1) for j in 1:nv]
    kx, kv = k₁ .* T.(0:(nx ÷ 2)), T(pi / p.wide) .* T.(0:(nv ÷ 2))
    drifts, kicks = suzuki_step(T, dt)
    # the highest mode of an even grid is real, and so is its factor
    turn(θ, nyquist) = nyquist ? complex(cos(θ)) : cis(θ)
    factors = [[turn(-kx[i] * u * d, iseven(nx) && i == length(kx))
                for i in eachindex(kx), u in v]
               for d in drifts]
    f = p.f₀.(x, v')
    force, charge = zeros(T, 2K, length(kicks), n), zeros(T, 2K, n + 1)
    function coefficients()
        r = rfft(vec(sum(f; dims = 2))) .* (T(2p.wide / nv) * 2 / nx)
        return [real.(r[2:(K + 1)]); .-imag.(r[2:(K + 1)])]
    end
    drift!(i) = (f .= irfft(rfft(f, 1) .* factors[i], nx, 1))
    charge[:, 1] .= coefficients()
    for m in 1:n
        for i in eachindex(kicks)
            drift!(i)
            force[:, i, m] .= F = force_coefficients(coefficients(), k₁)
            s = kicks[i] .* force_at.(Ref(F), k₁, x)
            f .= irfft(
                rfft(f, 2) .*
                turn.(.-s .* kv', iseven(nv) .& ((1:length(kv))' .== length(kv))),
                nv, 2)
        end
        drift!(length(drifts))
        charge[:, m + 1] .= coefficients()
    end
    return (; history = KickHistory{T}(k₁, drifts, kicks, force), charge)
end

# ---- the methods beside the flow-map method ----

"""
    numerical_flow_iteration(p, K, nx, nv, dt, t; T = Float64)

The numerical flow iteration with the Strang step: at each kick the density is a sum over a fixed grid
of `nx × nv` cell centres, where f is f₀ at the end of the way back through the whole history. The
result is that history. See M. Kirchhart and R. P. Wilhelm, SIAM J. Sci. Comput. 46, A1972–A1997
(2024), doi:10.1137/23M154710X.
"""
function numerical_flow_iteration(p, K, nx, nv, dt, t; T = Float64)
    n, L, k₁ = step_count(t, dt), T(period(p)), T(p.k)
    (a, b), h = T.(p.cut), T(dt)
    x = vec([L * T(i - 1 // 2) / nx for i in 1:nx, _ in 1:nv])
    v = vec([a + (b - a) * T(j - 1 // 2) / nv for _ in 1:nx, j in 1:nv])
    H = KickHistory{T}(k₁, strang_step(T, h)..., zeros(T, 2K, 1, n))
    w = zero(x)
    for m in 1:n
        Threads.@threads for q in eachindex(x)
            y, u = trace_back(H, m - 1, x[q] - h / 2 * v[q], v[q])
            w[q] = p.f₀(mod(y, L), u)
        end
        H.force[:, 1, m] .= force_coefficients(
            density(x, w, k₁, K) .*
            (L * (b - a) / (nx * nv)), k₁)
    end
    return H
end

"""
    particle_in_cell(x, v, w, k₁, K, dt, n)

The labels after `n` Strang steps in the force of `K` Fourier modes of their own density.
"""
function particle_in_cell(x, v, w, k₁, K, dt, n)
    x, v = copy(x), copy(v)
    for _ in 1:n
        x .+= dt / 2 .* v
        kick!(v, x, force_coefficients(density(x, w, k₁, K), k₁), k₁, dt)
        x .+= dt / 2 .* v
    end
    return x, v
end

"""
    gauss_collocation(x, v, w, k₁, K, h, n)

The labels after `n` windows of the Gauss collocation method with 2 stages. With a potential of degree
1 in time and the Gauss rule also in the field equation, the potential at a node is that of the labels
there, so the scheme of a window is this Runge–Kutta method in the labels' own field.
"""
function gauss_collocation(x::Vector{T}, v::Vector{T}, w, k₁, K, h, n) where {T}
    a = T[1/4 1/4-sqrt(3)/6; 1/4+sqrt(3)/6 1/4]
    a² = a * a
    x, v, h = copy(x), copy(v), T(h)
    sweeps = 0
    for m in 1:n
        bound = eps(T) * (1 + k₁ * maximum(p -> abs(x[p]) + h * abs(v[p]), eachindex(x)))
        ρ₀ = density(x, w, k₁, K)
        ρ = [ρ₀, ρ₀]
        F = [zero(x), zero(x)]
        least, rises = T(Inf), 0
        while true
            X = [x .+ h * sum(a[i, :]) .* v .+
                 h^2 .* (a²[i, 1] .* F[1] .+ a²[i, 2] .* F[2]) for i in 1:2]
            sweeps += 1
            new = [density(X[i], w, k₁, K) for i in 1:2]
            change = maximum(norm(new[i] - ρ[i]) for i in 1:2) / (sum(w) * k₁ / T(pi))
            ρ .= new
            F .= [kick!(zero(x), X[i], force_coefficients(ρ[i], k₁), k₁, one(T))
                  for i in 1:2]
            rises = change < least ? 0 : rises + 1
            least = min(least, change)
            least <= bound && rises >= 2 && break
            rises < 50 || error("gauss_collocation: window $m does not converge: $least")
        end
        # the weights in x are Σ b_i a_ij = (1 ± 1/√3) / 4
        x .+= h .* v .+
              h^2 .* (T((1 + 1 / sqrt(3)) / 4) .* F[1] .+ T((1 - 1 / sqrt(3)) / 4) .* F[2])
        v .+= h / 2 .* (F[1] .+ F[2])
    end
    return x, v, sweeps
end

# The labels after the time t in their own field by the classical Runge–Kutta method.
function runge_kutta(x, v, w, k₁, K, t, n)
    h = t / n
    F(y) = kick!(
        zero(y), y, force_coefficients(density(y, w, k₁, K), k₁), k₁, one(eltype(y)))
    for _ in 1:n
        k1 = F(x)
        k2 = F(x .+ h / 2 .* v)
        k3 = F(x .+ h / 2 .* v .+ h^2 / 4 .* k1)
        k4 = F(x .+ h .* v .+ h^2 / 2 .* k2)
        x, v = x .+ h .* v .+ h^2 / 6 .* (k1 .+ k2 .+ k3),
        v .+ h / 6 .* (k1 .+ 2 .* k2 .+ 2 .* k3 .+ k4)
    end
    return x, v
end

# ---- the labels ----

# The integer next to n (√5 - 1) / 2 that has no common divisor with n.
function lattice_generator(n)
    target = n * (sqrt(5) - 1) / 2
    near = round(Int, target)
    return argmin(g -> abs(g - target), filter(g -> gcd(g, n) == 1, (near - 50):(near + 50)))
end

# Labels on a lattice of `n` points with a random shift: the point j is (j / n, j g / n) + shift in the
# unit square, with g = lattice_generator(n).
function lattice_labels(p, n, seed; T = Float64)
    r = StableRNG(seed)
    s₁, s₂ = rand(r), rand(r)
    g = lattice_generator(n)
    (a, b), L = p.cut, period(p)
    x = [L * mod(j / n + s₁, 1) for j in 0:(n - 1)]
    v = [a + (b - a) * mod(mod(j * g, n) / n + s₂, 1) for j in 0:(n - 1)]
    return make_labels(x, v, p.f₀.(x, v) .* (L * (b - a) / n); T)
end

function row_labels(p, row; T = Float64)
    row.shift > 0 && return lattice_labels(p, row.nx * row.nv, SEED + row.shift; T)
    return flow_map_labels(p.f₀, FourierModes(T(period(p)), row.K), p.cut, row.nx, row.nv)
end

weights(d) = Vector(vec(d.particles.w))

# ---- compression of a history afterwards ----

# The values of the m clamped cubic B-splines on m - 3 equal intervals of [0, 1] at the times s.
function clamped_splines(s::AbstractVector{T}, m) where {T}
    m >= 4 ||
        throw(ArgumentError("clamped_splines: a clamped cubic space has at least 4 splines, got $m"))
    t = T[zeros(3); range(0, 1; length = m - 2); ones(3)]
    B = [(t[i] <= u < t[i + 1]) || (i == m && u == one(T))
         for u in s, i in 1:(m + 3)] .* one(T)
    ratio(a, b) = iszero(b) ? zero(T) : a / b
    for q in 1:3
        A = B
        B = [ratio(s[l] - t[i], t[i + q] - t[i]) * A[l, i] +
             ratio(t[i + q + 1] - s[l], t[i + q + 1] - t[i + 1]) * A[l, i + 1]
             for l in eachindex(s), i in 1:(m + 3 - q)]
    end
    return B
end

"""
    compress(φ::SpaceTimePotential, R, M, m)

The potential with the modes 1 to `M` of `φ` and the best rank `R` in time and space, with `m` clamped
cubic splines in time, or with all time functions of `φ` for `m = 0`. It keeps `R (2M + m)` numbers, or
`R (2M + 2N)` for `N` windows. The two Gauss nodes of each window carry the potential.
"""
function compress(φ::SpaceTimePotential{T}, R, M, m) where {T}
    C, K, N = φ.coefficients, φ.modes.K, size(φ.coefficients, 3)
    ℓ = 1 / sqrt(T(3))
    A = hcat([C[[1:M; (K + 1):(K + M)], 1, n] .+ s .* C[[1:M; (K + 1):(K + M)], 2, n]
              for n in 1:N for s in (-ℓ, ℓ)]...)
    if m > 0
        t = T[(n - 1 + (1 + s) / 2) / N for n in 1:N for s in (-ℓ, ℓ)]
        Q = Matrix(qr(clamped_splines(t, m)).Q)
        A = A * Q
    end
    U, S, V = svd(A)
    r = min(R, length(S))
    A = U[:, 1:r] * Diagonal(S[1:r]) * transpose(V[:, 1:r])
    m > 0 && (A = A * transpose(Q))
    D = zeros(T, 2M, 2, N)
    for n in 1:N
        D[:, 1, n] .= (A[:, 2n - 1] .+ A[:, 2n]) ./ 2
        D[:, 2, n] .= (A[:, 2n] .- A[:, 2n - 1]) ./ (2ℓ)
    end
    return SpaceTimePotential(FourierModes(φ.modes.L, M), φ.times, φ.tstep, D)
end

compressed_numbers(R, M, m, N) = R * (2M + (m > 0 ? m : 2N))

# The history of the kicks of a potential, from the formula of the scheme and not from the package.
function kick_history(φ::SpaceTimePotential{T}, substeps) where {T}
    K, N = φ.modes.K, size(φ.coefficients, 3)
    ℓ = suzuki(substeps)[3]
    force = zeros(T, 2K, length(ℓ), N)
    for n in 1:N, i in eachindex(ℓ)

        c = φ.coefficients[:, 1, n] .+ T(ℓ[i]) .* φ.coefficients[:, 2, n]
        force[:, i, n] .= sqrt(2 / φ.modes.L) .* [c[1:K]; .-c[(K + 1):(2K)]]
    end
    return KickHistory{T}(2T(pi) / φ.modes.L, suzuki_step(T, φ.tstep, substeps)..., force)
end

# ---- the errors ----

# The error points: `shifts` grids of nx × nv points, each moved by a random part of a cell.
function error_points(p, (; nx, nv, shifts))
    r = StableRNG(SEED)
    L, vmax = period(p), p.vmax
    pts = Array{Tuple{Float64, Float64}, 3}(undef, nx, nv, shifts)
    for k in 1:shifts
        s₁, s₂ = rand(r), rand(r)
        for j in 1:nv, i in 1:nx

            pts[i, j, k] = (L * (i - 1 + s₁) / nx, vmax * (2 * (j - 1 + s₂) / nv - 1))
        end
    end
    return pts
end

# f at the points, for `way(x, v)`, the point from which (x, v) comes.
function values_at(way, p, points)
    f = zeros(size(points))
    Threads.@threads for q in eachindex(points)
        f[q] = p.f₀((((y, u),) -> (mod(y, period(p)), u))(way(points[q]...))...)
    end
    return f
end
history_values(H, n, p, points) = values_at((x, v) -> trace_back(H, n, x, v), p, points)

function solution_values(sol, t, points)
    f = zeros(size(points))
    Threads.@threads for q in eachindex(points)
        f[q] = sol(t, points[q]...)
    end
    return f
end

relative(a, b) = norm(a .- b) / norm(b)

# The relative errors of f and of the charge ∫ f dv - 1 on the points.
function errors(f, g, p)
    charge(a) = sum(a; dims = 2) .* (2p.vmax / size(a, 2)) .- 1
    return (; f = relative(f, g), charge = relative(charge(f), charge(g)))
end

# The relative error of the density coefficients 1 to K of labels, against those of the reference.
function label_charge_error(x, w, k₁, K, ρ)
    M = length(ρ) ÷ 2
    return relative(density(x, w, k₁, K), ρ[[1:K; (M + 1):(M + K)]])
end

# ---- the condition ----

charge_limit(p) = LIMIT_FACTOR * p.history_charge

# The value of a number in a table.
stored(x) = round(x; sigdigits = 4)

# A row meets the condition when its solve converged in each window, and the error of its charge at the
# final time plus that of the reference is at most the limit.
function row_meets(p, charge_error, reference_error, converged)
    converged && charge_error + reference_error <= charge_limit(p)
end

"""
    verdict(p, ladder, reference_error)

`:met` when two neighbouring rows of the ladder in the number of modes meet the condition, `:not_met`
when they do not, and `:unresolved` when the error of the reference is above a third of the limit.
`ladder` holds one pair of the charge error and of `converged` for each row. The errors count with the
4 significant digits of the table, so the table gives the same answer.
"""
function verdict(p, ladder, reference_error)
    reference_error = stored(reference_error)
    3 * reference_error <= charge_limit(p) || return :unresolved
    ok = [row_meets(p, stored(e), reference_error, c) for (e, c) in ladder]
    return any(ok[1:(end - 1)] .& ok[2:end]) ? :met : :not_met
end

# ---- the parts ----

# The commit of the checkout that holds `dir`, with `-dirty` where a tracked file is changed, or
# `unknown` outside one.
function commit(dir = @__DIR__)
    command = setenv(`git describe --always --dirty --abbrev=40 --exclude '*'`; dir)
    return try
        readchomp(pipeline(command; stderr = devnull))
    catch e
        e isa ProcessFailedException || rethrow()
        "unknown"
    end
end

# The table of a part. Its first line names the commit `revision`, the Julia version and the threads.
function write_table(name, rows, revision)
    columns = unique(Iterators.flatten(keys.(rows)))
    show_value(x::AbstractFloat) = string(stored(x))
    show_value(x) = string(x)
    path = results_path("flow_map_$name.tsv")
    open(path, "w") do io
        println(io, "# commit: ", revision, ", Julia ",
            VERSION, ", ", Threads.nthreads(), " threads")
        println(io, join(columns, '\t'))
        for row in rows
            println(io, join((show_value(get(row, c, "-")) for c in columns), '\t'))
        end
    end
    return path
end

# The dual residual of the window `n`, or NaN where its integral does not converge. It is a report on
# the run, so the row keeps its other values and its status.
function dual_residual_or_nan(sol, n)
    return try
        dual_residual(sol, n)
    catch e
        e isa ErrorException || rethrow()
        @warn "window $n has no dual residual" exception = e
        NaN
    end
end

# The reports of a run up to the end of its window `n`. `second_singular_value` is the largest σ₂ / σ₁
# of the potential of a window.
function run_reports(sol, row, n)
    kicks = 5 * row.substeps * n
    return (;
        status = all(sol.converged[1:n]) ? "converged" : "unconverged",
        numbers = 4 * row.K * n, kicks,
        # the solve of a window ends with one more sweep of all labels, from its best iterate
        kicks_of_labels = 5 * row.substeps * sum(sol.iterations[1:n]) + kicks,
        energy = maximum(abs, sol.energy[1:(n + 1)] ./ sol.energy[1] .- 1),
        momentum = maximum(abs, sol.momentum[1:(n + 1)] .- sol.momentum[1]),
        residual = maximum(sol.residual[1:n]), iterations = maximum(sol.iterations[1:n]),
        singular_value = minimum(sol.singular_value[1:n]),
        window_number = maximum(sol.window_number[1:n]),
        second_singular_value = maximum(sol.charge_singular_values[2, 1:n] ./
                                        sol.charge_singular_values[1, 1:n]))
end

# The rows of one run of the flow-map method: one for each time.
function flow_map_records(p, row, T, times, points, reference, charge)
    start = time()
    modes, d = FourierModes(period(p), row.K), row_labels(p, row)
    setting = (;
        row = row.name, method = "flow map", row.K, labels = length(d.particles), row.h)
    sol = try
        run!(FlowMapIntegrator(
            p.f₀, d, modes, (0.0, T), row.h; row.substeps, on_failure = :warn))
    catch e
        e isa ErrorException || rethrow()
        @warn "the row $(row.name) stopped" exception = e
        return [(; setting..., t = T, status = "stopped")], nothing
    end
    N, seconds = length(sol.residual), time() - start
    records = map(times) do t
        n = step_count(t, row.h)
        e = errors(solution_values(sol, t, points), reference[t], p)
        reports = run_reports(sol, row, n)
        record = (;
            setting..., t, e.f, e.charge, reports..., per_time = reports.numbers / t,
            dual_residual = row.name in DUAL_ROWS ? dual_residual_or_nan(sol, n) : "-")
        n == N || return record
        return (; record...,
            label_charge = label_charge_error(
                positions(sol.labels), weights(sol.labels), p.k, row.K, charge),
            seconds)
    end
    return records, sol
end

# The rank R, the modes M and the splines m of each compression of φ that keeps fewer numbers than φ, in
# the order of the numbers. A potential with M modes has at most the rank 2M, and one with m splines or
# all 2N time functions at most the rank m or 2N, so a candidate with a higher rank is left out.
function compression_candidates(φ)
    N = size(φ.coefficients, 3)
    candidates = [(R, M, m)
                  for R in RANKS, M in 1:φ.modes.K, m in (0, TIME_SPLINES...)
                  if R <= 2M && m <= 2N && R <= (m > 0 ? m : 2N) &&
                         compressed_numbers(R, M, m, N) < length(φ.coefficients)]
    return sort!(vec(candidates); by = c -> (compressed_numbers(c..., N), c))
end

# The smallest compressions of a run, in the order of their numbers: the first with a charge error of at
# most the limit, and the first with an error of at most 1.5 times that of the run. `own` is the last
# record of the run, whose status goes to its compressions.
function compression_records(p, sol, substeps, own, points, reference)
    φ = sol.potential
    N, T = size(φ.coefficients, 3), last(φ.times)
    record((R, M, m), name) = begin
        H = kick_history(compress(φ, R, M, m), substeps)
        e = errors(history_values(H, N, p, points), reference, p)
        numbers = compressed_numbers(R, M, m, N)
        (; row = name, method = "compressed", K = M,
            rank = R, splines = m, t = T, own.status,
            e.f, e.charge, numbers, per_time = numbers / T, kicks = size(H.force, 2) * N)
    end
    part = (1:2:size(points, 1), :, 1:1)
    quick(c) = errors(
        history_values(kick_history(compress(φ, c...), substeps), N, p, points[part...]),
        reference[part...], p).charge
    targets = Dict("compressed to the limit" => charge_limit(p),
        "compressed to the error of the run" => 1.5 * own.charge)
    found = NamedTuple[record((1, φ.modes.K, 0), "rank 1")]
    for c in compression_candidates(φ)
        isempty(targets) && break
        # a candidate that fails on a quarter of the points by more than a factor of 2 is left out
        quick(c) <= 2 * maximum(values(targets)) || continue
        r = record(c, "")
        for (name, bound) in collect(targets)
            r.charge <= bound || continue
            push!(found, (; r..., row = name))
            delete!(targets, name)
        end
    end
    append!(found,
        [(; row = name, method = "compressed", t = T, status = "none found")
         for name in sort!(collect(keys(targets)))])
    return found
end

"""
    problem_part(p; T, times, settings…)

All rows of one problem. The keywords are the settings of the study; the tests pass smaller ones.
"""
function problem_part(
        p; T = FINAL_TIME, times = TIMES, rows = flow_map_rows(p), points = POINTS,
        fine = REFERENCE, coarse = COARSE_REFERENCE)
    at = error_points(p, points)
    reference = splitting_reference(p, fine, T)
    values_of(R, dt) = Dict(t => history_values(R.history, step_count(t, dt), p, at)
    for t in times)
    f = values_of(reference, fine.dt)
    charge = reference.charge[:, end]
    records = NamedTuple[]
    start = time()
    other = splitting_reference(p, coarse, T)
    seconds = time() - start
    g = values_of(other, coarse.dt)
    append!(records,
        [(; row = "coarse reference", method = "splitting", t, status = "converged",
             errors(g[t], f[t], p)..., seconds) for t in times])
    reference_error = records[end].charge
    ladder = Tuple{Float64, Bool}[]
    base = nothing
    for row in rows
        new, sol = flow_map_records(p, row, T, times, at, f, charge)
        append!(records, new)
        startswith(row.name, "K=") &&
            push!(ladder, sol === nothing ? (Inf, false) :
                          (new[end].charge, new[end].status == "converged"))
        row.name == "K=12" && sol !== nothing && (base = (; row, sol, record = new[end]))
    end
    if base !== nothing
        (; row, sol, record) = base
        append!(records, compression_records(p, sol, row.substeps, record, at, f[T]))
        append!(records, baseline_records(p, row, record, T, times, at, f, charge))
    end
    # the limit is a string, so the table holds all its digits, as the condition reads it
    push!(records,
        (; row = "condition", method = "flow map", t = T,
            status = String(verdict(p, ladder, reference_error)),
            charge = string(charge_limit(p))))
    return records
end

# The full history, the particle-in-cell method and Gauss collocation, beside the row `row`.
function baseline_records(p, row, record, T, times, points, reference, charge)
    records = NamedTuple[]
    d = row_labels(p, row)
    x, v, w = positions(d), velocities(d), weights(d)
    # as many kicks for a value of f as the flow map
    start = time()
    dt = T / record.kicks
    H = numerical_flow_iteration(p, row.K, 4 * row.K, 512, dt, T)
    seconds = time() - start
    for t in times
        n = step_count(t, dt)
        numbers = 2 * row.K * n
        e = errors(history_values(H, n, p, points), reference[t], p)
        push!(records,
            (; row = "full history", method = "flow iteration",
                row.K, labels = 4 * row.K * 512, h = dt, t, status = "converged",
                e.f, e.charge, numbers, per_time = numbers / t, kicks = n, seconds))
    end
    # as many kicks along a path as the flow map, and as many kicks of all labels as its run
    counts = ("equal kicks" => record.kicks, "equal evaluations" => record.kicks_of_labels)
    for (name, n) in counts
        start = time()
        y, _ = particle_in_cell(x, v, w, p.k, row.K, T / n, n)
        seconds = time() - start
        push!(records,
            (; row = "particles, $name", method = "particle in cell",
                row.K, labels = length(x), h = T / n, t = T,
                status = "converged", numbers = 2 * length(x), kicks_of_labels = n,
                label_charge = label_charge_error(y, w, p.k, row.K, charge), seconds))
    end
    start = time()
    setting = (; row = "Gauss collocation", method = "Gauss",
        row.K, labels = length(x), row.h, t = T)
    try
        y, _, sweeps = gauss_collocation(x, v, w, p.k, row.K, row.h, step_count(T, row.h))
        seconds = time() - start
        push!(records,
            (; setting..., status = "converged",
                numbers = record.numbers, kicks_of_labels = 2 * sweeps,
                label_charge = label_charge_error(y, w, p.k, row.K, charge), seconds))
    catch e
        e isa ErrorException || rethrow()
        @warn "the row $(setting.row) stopped" exception = e
        push!(records, (; setting..., status = "stopped"))
    end
    return records
end

# The largest error of a label at the time t for each length of the window. The particle-in-cell method
# takes 5 steps in a window, one for each kick of the flow map.
function order_part(; settings = ORDER)
    (; problems, t, hs, K, nx, nv, steps) = settings
    records = NamedTuple[]
    for (name, p) in pairs(problems)
        modes = FourierModes(period(p), K)
        d = flow_map_labels(p.f₀, modes, p.cut, nx, nv)
        x, v, w = positions(d), velocities(d), weights(d)
        X = runge_kutta(x, v, w, p.k, K, t, steps)
        check = runge_kutta(x, v, w, p.k, K, t, steps ÷ 2)
        run_package(h) = (s = run!(FlowMapIntegrator(p.f₀, d, modes, (0.0, t), h)).labels;
            (positions(s), velocities(s)))
        methods = ("flow map" => run_package,
            "Gauss" => h -> gauss_collocation(x, v, w, p.k, K, h, step_count(t, h)),
            "particle in cell" =>
                h -> particle_in_cell(x, v, w, p.k, K, h / 5, step_count(t, h / 5)))
        for (method, advance) in methods
            last_error = NaN
            for h in hs
                Y = advance(h)
                e = max(largest_difference(Y[1], X[1]), largest_difference(Y[2], X[2]))
                push!(records,
                    (; problem = name, method, h, error = e, order = log2(last_error / e),
                        reference_change = largest_difference(check[1], X[1])))
                last_error = e
            end
        end
    end
    return records
end

# The two claims of the structure over `n` windows, each beside its control, for 20 labels and 4 modes.
function structure_part(; n = 10, h = 0.25, K = 4)
    L = 4pi
    x, v, w = random_labels(20, L)
    records = NamedTuple[]
    setting = (; K, labels = length(x), h, windows = n)
    add(claim, method, defect) = push!(records, (; claim, method, setting..., defect))
    package(x, v, w) = (
        d = run_labels(x, v, w, L, K, h, n).labels; (positions(d), velocities(d)))
    # 1: a label of weight zero is a characteristic of the field of the others
    tracer(step) = z -> (Y = step([x; z[1]], [v; z[2]], [w; 0.0]); [Y[1][end], Y[2][end]])
    determinant(step) = abs(det(difference_jacobian(tracer(step), [1.0, 0.5], 1e-2)) - 1)
    add("map of a characteristic", "flow map", determinant(package))
    add("map of a characteristic", "control: force from before the drift",
        determinant((a, b, c) -> reference_scheme(a, b, c, L, K, h, n; kick = :before)))
    # 2: the update of all labels
    update(step) = z -> reduce(vcat, step(z[1:20], z[21:40], w))
    whole(step) = symplectic_defect(difference_jacobian(update(step), [x; v], 3e-3), w)
    add("update of all labels", "flow map", whole(package))
    add("update of all labels", "control: potential of the start",
        whole((a, b, c) -> reference_scheme(a, b, c, L, K, h, n; field = :start)))
    add("update of all labels", "Gauss", whole((a, b, c) -> gauss_collocation(
        a, b, c, 2pi / L, K, h, n)[1:2]))
    return records
end

const PARTS = Dict("order" => order_part, "structure" => structure_part,
    (String(name) => (() -> problem_part(p)) for (name, p) in pairs(PROBLEMS))...)

function main(args; read_commit = commit)
    o = parse_arguments(args; part = "structure")
    part = choose(PARTS, "part", o.part)
    # a part can take half an hour, and the checkout can move in this time, so the commit is read first
    revision = read_commit()
    BLAS.set_num_threads(1)     # the threads of Julia share the sums over the labels
    println("wrote ", write_table(o.part, part(), revision))
    return nothing
end

abspath(PROGRAM_FILE) == @__FILE__() && main(ARGS)
