# Labels, densities and references of the flow-map tests. Included by the files of `test/flowmap/`.
# The references share no code with `src/flowmap/`: `reference_scheme` is the same scheme with the
# coefficients of the potential eliminated, `field_defect` is the field equation of a window,
# `reference_dual_residual` and `reference_window_number` are the reports of a window from their
# definitions, and `exact_flow` integrates the motion of the labels in their own field.

using LinearAlgebra: Diagonal, norm, opnorm
using ParticleMethods: ParticleList
using Random: MersenneTwister
using VlasovMethods

landau(x, v) = (1 + cos(x / 2) / 2) * exp(-v^2 / 2) / sqrt(2 * oftype(v, pi))
two_stream(x, v) = (1 + cos(x / 2) / 20) * v^2 * exp(-v^2 / 2) / sqrt(2 * oftype(v, pi))
unit_density(x, v) = one(x)

# The labels with the positions x, the velocities v and the weights w, in the element type T.
function make_labels(x, v, w; T = Float64, kwargs...)
    z = Matrix{T}(permutedims(hcat(x, v)))
    return ParticleDistribution(1, 1,
        ParticleList(z; variables = (x = 1:1, v = 2:2, z = 1:2),
            particle_parameters = (w = Matrix{T}(permutedims(w)),), kwargs...))
end

# The positions, velocities and weights of N labels in one period; the weights are unequal and
# their sum is L.
function random_labels(N, L)
    r = MersenneTwister(1)
    w = 0.5 .+ rand(r, N)
    return L .* rand(r, N), 0.3 .+ randn(r, N), w .* (L / sum(w))
end

positions(d) = Vector(vec(d.particles.x))
velocities(d) = Vector(vec(d.particles.v))
state(d) = [positions(d); velocities(d)]
largest_difference(a, b) = maximum(abs, collect(a) .- collect(b))

# A run over n windows of the length h with K modes.
function run_labels(x, v, w, L, K, h, n; T = Float64, f = unit_density, kwargs...)
    return run!(FlowMapIntegrator(f, make_labels(x, v, w; T), FourierModes(T(L), K),
        (T(0), T(n * h)), T(h); kwargs...))
end

# A run of f on 32 × 256 tensor nodes with 8 modes and the period 4π.
function run_nodes(T, h; f = landau, n = 1, kwargs...)
    modes = FourierModes(T(4pi), 8)
    labels = flow_map_labels(f, modes, (-6, 6), 32, 256)
    return run!(FlowMapIntegrator(f, labels, modes, (0, n * h), h; kwargs...))
end

# The force and the potential of a unit weight at the distance d, for K modes of the period L.
kernel(d, L, K) = sum(sin(2pi * k * d / L) / (pi * k) for k in 1:K)
well(d, L, K) = sum(cos(2pi * k * d / L) * L / (2 * (pi * k)^2) for k in 1:K)
force(x, y, w, L, K) = [sum(w[q] * kernel(p - y[q], L, K) for q in eachindex(y)) for p in x]

# Drifts, kicks and ℓ = 2t - 1 at the kicks, for `m` substeps of Suzuki's composition.
function suzuki(m = 1)
    p = 1 / (4 - 4^(1 / 3))
    b = repeat([p, p, 1 - 4p, p, p], m) ./ m
    d = [i == 0 ? b[1] / 2 : i == 5m ? b[end] / 2 : (b[i] + b[i + 1]) / 2 for i in 0:(5m)]
    return d, b, [2 * sum(d[1:i]) - 1 for i in 1:(5m)]
end

# The scheme over n windows, with the coefficients eliminated: the force of the kick j on the kick
# i has the weight b_j (1 + 3 ℓ_i ℓ_j), because Σ b ℓ² = 1/3. The two keywords give the controls:
# `field = :start` takes the potential from the start of the window, and `kick = :before` takes the
# force at the position before the drift.
function reference_scheme(x, v, w, L, K, h, n; field = :window, kick = :after, substeps = 1)
    d, b, l = suzuki(substeps)
    for _ in 1:n
        Y = [copy(x) for _ in b]
        X, V = x, v
        change = Inf
        for _ in 1:200
            X, V, Z = x, v, similar(Y)
            for i in eachindex(b)
                before = X
                X = X .+ h * d[i] .* V
                Z[i] = X
                at = kick === :before ? before : X
                F = field === :start ? force(at, x, w, L, K) :
                    sum(b[j] * (1 + 3 * l[i] * l[j]) .* force(at, Y[j], w, L, K)
                for j in eachindex(b))
                V = V .+ h * b[i] .* F
            end
            X = X .+ h * d[end] .* V
            change = maximum(largest_difference.(Z, Y))
            Y = Z
            change < 1e-14 && break
        end
        change < 1e-14 || error("the reference scheme did not converge: $change")
        x, v = X, V
    end
    return x, v
end

function reference_energy(x, v, w, L, K)
    pairs = Iterators.product(eachindex(x), eachindex(x))
    return (sum(w .* v .^ 2) +
            sum(w[p] * w[q] * well(x[p] - x[q], L, K) for (p, q) in pairs)) / 2
end

# C M - G(C), a 2K × 2 matrix, for one window of one substep from (x, v), with M = diag(1, 1/3).
function field_defect(C, x, v, w, L, K, h)
    d, b, l = suzuki()
    k = 2pi .* (1:K)' ./ L
    a = sqrt(2 / L) ./ k
    basis(x) = [a .* cos.(k .* x) a .* sin.(k .* x)]
    slope(x) = [-a .* k .* sin.(k .* x) a .* k .* cos.(k .* x)]
    g = C .* [1 1 / 3]
    for i in eachindex(b)
        x = x .+ h * d[i] .* v
        g = g .- b[i] .* (transpose(basis(x)) * w) .* [1 l[i]]
        v = v .- h * b[i] .* (slope(x) * (C[:, 1] .+ l[i] .* C[:, 2]))
    end
    return g
end

# The modes e_j at the points y, one row for each point, with their first and second derivatives, and
# the coefficients C[:, 1] + ℓ C[:, 2] of a window.
wave_numbers(K, L) = 2pi .* (1:K)' ./ L
function basis(y, K, L)
    k = wave_numbers(K, L)
    return sqrt(2 / L) .* [cos.(k .* y) ./ k sin.(k .* y) ./ k]
end
function slopes(y, K, L)
    k = wave_numbers(K, L)
    return sqrt(2 / L) .* [-sin.(k .* y) cos.(k .* y)]
end
function curvatures(y, K, L)
    k = wave_numbers(K, L)
    return sqrt(2 / L) .* [-k .* cos.(k .* y) -k .* sin.(k .* y)]
end
coefficients_at(C, ℓ) = Float64.(C[:, 1]) .+ ℓ .* Float64.(C[:, 2])

# The dual residual of a window with the coefficients C, from the labels at its start: their path by
# the classical Runge–Kutta method with m steps, and Simpson's rule on the same points.
function reference_dual_residual(C, x, v, w, K, L, h; m = 1000)
    τ = h / m
    F(y, t) = -(slopes(y, K, L) * coefficients_at(C, 2t / h - 1))
    gap(y, t) = sum(abs2, coefficients_at(C, 2t / h - 1) .- transpose(basis(y, K, L)) * w)
    total = gap(x, 0.0)
    for i in 1:m
        t = (i - 1) * τ
        k1 = F(x, t)
        k2 = F(x .+ τ / 2 .* v, t + τ / 2)
        k3 = F(x .+ τ / 2 .* v .+ τ^2 / 4 .* k1, t + τ / 2)
        k4 = F(x .+ τ .* v .+ τ^2 / 2 .* k2, t + τ)
        x = x .+ τ .* v .+ τ^2 / 6 .* (k1 .+ k2 .+ k3)
        v = v .+ τ / 6 .* (k1 .+ 2 .* k2 .+ 2 .* k3 .+ k4)
        total += (i == m ? 1 : isodd(i) ? 4 : 2) * gap(x, i * τ)
    end
    return sqrt(total * τ / 3)
end

# h² (c₊ + G²) / π² of a window with the coefficients C, from the labels at its start: the second
# derivative of the potential and the singular values of the N × 2K matrix of the slopes, at the
# start, the kicks and the end of the window.
function reference_window_number(C, x, v, w, K, L, h; substeps = 1)
    d, b, l = suzuki(substeps)
    charged = w .> 0
    c₊ = G² = 0.0
    function sample(x, ℓ)
        c₊ = max(c₊, maximum((curvatures(x, K, L) * coefficients_at(C, ℓ))[charged]))
        G² = max(G², opnorm(sqrt.(w) .* slopes(x, K, L))^2)
    end
    sample(x, -1)
    for i in eachindex(b)
        x = x .+ h * d[i] .* v
        sample(x, l[i])
        v = v .- h * b[i] .* (slopes(x, K, L) * coefficients_at(C, l[i]))
    end
    sample(x .+ h * d[end] .* v, 1)
    return h^2 * (c₊ + G²) / pi^2
end

# The motion of the labels in their own exact field up to the time t, by n steps of the classical
# Runge–Kutta method.
function exact_flow(x, v, w, L, K, t, n)
    h = t / n
    F(y) = force(y, y, w, L, K)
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

# The weights of the central difference of order 8.
const STENCIL = (4 / 5, -1 / 5, 4 / 105, -1 / 280)

# The Jacobian of `step` at z by these differences with the step δ.
function difference_jacobian(step, z, δ)
    J = zeros(length(z), length(z))
    for j in eachindex(z), (m, c) in enumerate(STENCIL)

        e = [i == j ? m * δ : 0.0 for i in eachindex(z)]
        J[:, j] .+= (c / δ) .* (step(z .+ e) .- step(z .- e))
    end
    return J
end

# |JᵀΩJ - Ω| / |Ω| with Ω the matrix of Σ w dX ∧ dV.
function symplectic_defect(J, w)
    D, O = Diagonal(w), zeros(length(w), length(w))
    Ω = [O D; -D O]
    return norm(transpose(J) * Ω * J - Ω) / norm(Ω)
end
