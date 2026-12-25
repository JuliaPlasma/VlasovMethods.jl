# The scheme of the flow-map method against references, and its two claims of symplecticity with a
# control for each.

using LinearAlgebra: det
using Random: MersenneTwister
using Test
using VlasovMethods

include("../helpers/flow_map_reference.jl")

@testset "The scheme written again" begin
    L = 4pi
    x, v, w = random_labels(20, L)
    cases = ((1, 0.3, 5, 1), (4, 0.3, 5, 1), (4, 1.0, 1, 1), (4, 1.0, 1, 2), (4, 1.0, 1, 3))
    for (K, h, n, substeps) in cases
        X, V = reference_scheme(x, v, w, L, K, h, n; substeps)
        for (T, tol) in ((Float64, 1e-12), (Float32, 1e4 * eps(Float32)))
            sol = run_labels(x, v, w, L, K, h, n; substeps, T)
            @test largest_difference(state(sol.labels), [X; V]) < tol
            @test sol.energy[end] ≈ reference_energy(X, V, w, L, K) rtol = tol
            @test sol.momentum[end] ≈ sum(w .* V) atol = 10tol
        end
    end

    # φ(t, x) from the documented formula. The projection of the potential of the exact motion on
    # degree 1 in t differs from it by O(h²).
    K, h = 3, 0.2
    C = run_labels(x, v, w, L, K, h, 1).potential.coefficients[:, :, 1]
    k = 2pi .* (1:K) ./ L
    basis(y) = [sqrt(2 / L) ./ k .* cos.(k .* y); sqrt(2 / L) ./ k .* sin.(k .* y)]
    φ(ℓ, y) = sum((C[:, 1] .+ ℓ .* C[:, 2]) .* basis(y))
    for (ℓ, tol) in ((-1, 0.1), (0, 0.05), (1, 0.1))
        X = exact_flow(x, v, w, L, K, (1 + ℓ) * h / 2, 50)[1]
        exact(y) = sum(w[q] * well(y - X[q], L, K) for q in eachindex(X))
        ys = range(0, L; length = 9)
        @test φ.(ℓ, ys) ≈ exact.(ys) norm=z->maximum(abs, z) atol=tol
        @test maximum(abs, φ.(ℓ, ys)) > 1
    end
end

@testset "The order" begin
    L, K = 4pi, 3
    x, v, w = random_labels(16, L)
    exact = vcat(exact_flow(x, v, w, L, K, 2.0, 2000)...)
    @test largest_difference(exact, vcat(exact_flow(x, v, w, L, K, 2.0, 1000)...)) < 1e-10
    distance(n, substeps) = largest_difference(
        state(run_labels(x, v, w, L, K, 2 / n, n; substeps).labels), exact)
    e = [distance(n, 1) for n in (20, 40, 80)]
    @test e[3] < 1e-5
    @test 3.8 < log2(e[2] / e[3]) < 4.2
    @test e[1] > e[2]
    @test 3.7 < log2(distance(40, 2) / distance(80, 2)) < 4.3
end

@testset "The plasma oscillation" begin
    # a cold uniform beam at rest with the density 1: x = ξ + ε sin(ξ) cos(t)
    N, L, ε = 32, 2pi, 1e-4
    ξ = [(i - 0.5) * L / N for i in 1:N]
    for K in (1, 5), (T, tol) in ((Float64, 1e-3), (Float32, 2e-2))

        sol = run_labels(ξ .+ ε .* sin.(ξ), zero(ξ), fill(L / N, N), L, K, 0.1, 10; T)
        @test largest_difference(positions(sol.labels), ξ .+ ε .* sin.(ξ) .* cos(1)) <
              tol * ε
    end
end

@testset "One label" begin
    # Inside a window a label feels its own charge at the other kicks, so its position is that of a
    # free label up to the error of the scheme. Its velocity at the window ends is exact, by the
    # momentum.
    sol = run_labels([1.0], [0.7], [3.0], 4pi, 4, 0.5, 6)
    @test velocities(sol.labels)[1] ≈ 0.7 atol = 1e-14
    @test positions(sol.labels)[1] ≈ 3.1 atol = 1e-3
    @test all(p -> isapprox(p, 2.1; rtol = 1e-14), sol.momentum)
end

@testset "No field" begin
    f(x, v) = exp(-v^2 / 2)
    for T in (Float64, Float32), K in (1, 8)

        modes = FourierModes(T(4pi), K)
        labels = flow_map_labels(f, modes, (-6, 6), 2K + 1, 64)
        sol = run!(FlowMapIntegrator(f, labels, modes, (0, 5), 0.25))
        scale = sum(labels.particles.w) * sqrt(2 / 4pi) / (2pi / 4pi)
        @test maximum(abs, sol.potential.coefficients) < 50 * eps(T) * scale
        @test largest_difference(
            positions(sol.labels), positions(labels) .+ 5 .* velocities(labels)) <
              2000 * eps(T)
    end
    x, v, w = random_labels(20, 4pi)
    for T in (Float64, Float32)
        sol = run_labels(x, v, zero(w), 4pi, 3, 0.3, 10; T)
        @test largest_difference(positions(sol.labels), x .+ 3 .* v) < 500 * eps(T)
        @test iszero(sol.potential.coefficients) && iszero(sol.residual)
        # a residual of exactly zero stops the iteration at once
        @test all(==(1), sol.iterations)
        @test iszero(sol.energy) && iszero(sol.momentum)
        @test all(sol.converged)
        @test all(s -> isapprox(s, 1; atol = 50 * eps(T)), sol.singular_value)
    end
end

@testset "The map of a characteristic" begin
    # Labels of weight zero are the points of the differences: they move in the potential of the
    # others and do not change it.
    L, K, h, δ = 4pi, 4, 0.3, 2e-3
    x, v, w = random_labels(20, L)
    r = MersenneTwister(3)
    points = [(L * rand(r), 0.3 + randn(r)) for _ in 1:8]
    probes = [(q, dir, m, s) for q in 1:8 for dir in 1:2 for m in 1:4 for s in (1, -1)]
    X = [x; [points[q][1] + (dir == 1) * s * m * δ for (q, dir, m, s) in probes]]
    V = [v; [points[q][2] + (dir == 2) * s * m * δ for (q, dir, m, s) in probes]]
    W = [w; zeros(length(probes))]
    function defect(X1, V1)
        D = zeros(2, 2, 8)
        for (i, (q, dir, m, s)) in enumerate(probes)
            D[:, dir, q] .+= (s * STENCIL[m] / δ) .* [X1[20 + i], V1[20 + i]]
        end
        return maximum(abs(det(D[:, :, q]) - 1) for q in 1:8)
    end
    for n in (1, 10)
        labels = run_labels(X, V, W, L, K, h, n).labels
        @test defect(positions(labels), velocities(labels)) < 1e-10
        # the control: the force at the position before the drift
        @test defect(reference_scheme(X, V, W, L, K, h, n; kick = :before)...) > 1e-3
    end
    # the potential from the start of the window keeps this property, so the control of the whole
    # update below does not break it
    @test defect(reference_scheme(X, V, W, L, K, h, 1; field = :start)...) < 1e-10
end

@testset "The whole update" begin
    L, K, h, N = 4pi, 4, 0.3, 20
    x, v, w = random_labels(N, L)
    split(z) = z[1:N], z[(N + 1):end]
    for (n, substeps, δ, tol) in ((1, 1, 2e-2, 1e-10), (1, 2, 2e-2, 1e-10), (
        10, 1, 2e-3, 1e-9))
        J = difference_jacobian([x; v], δ) do z
            state(run_labels(split(z)..., w, L, K, h, n; substeps).labels)
        end
        @test symplectic_defect(J, w) < tol
    end
    # the control: the potential from the start of the window
    J = difference_jacobian([x; v], 2e-2) do z
        vcat(reference_scheme(split(z)..., w, L, K, h, 1; field = :start)...)
    end
    @test symplectic_defect(J, w) > 1e-2
end
