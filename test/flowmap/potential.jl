# The potential of a run as a function of a time and a position, and its field.

using Test
using VlasovMethods

include("../helpers/allocations.jl")
include("../helpers/flow_map_reference.jl")

@testset "The potential and its field" begin
    L = 4pi
    x, v, w = random_labels(20, L)
    ys = range(-1.5L, 2.5L; length = 23)
    for T in (Float64, Float32), K in (1, 5)

        tol = 200 * eps(T)
        φ = run_labels(x, v, w, L, K, 0.3, 4; T).potential
        for n in 1:4, q in (0.1, 0.5, 0.85)

            t, c = φ.times[n] + q * 0.3, coefficients_at(φ.coefficients[:, :, n], 2q - 1)
            @test largest_difference(φ.(t, ys), basis(ys, K, L) * c) < tol
            @test largest_difference(electric_field.(φ, t, ys), -slopes(ys, K, L) * c) < tol
        end
        @test eltype(φ.(0.4, ys)) === T
        @test (@inferred φ(1 // 2, 1)) isa T
        @test (@inferred electric_field(φ, 1 // 2, 1)) isa T
        # a distant position is reduced by the period before its phase is formed
        far = T(1000.3 * L)
        near = Float64(mod(big(far), big(T(L))))
        c = coefficients_at(φ.coefficients[:, :, 1], 0)
        @test φ(0.15, far) ≈ only(basis([near], K, L) * c) atol = tol
        @test electric_field(φ, 0.15, far) ≈ -only(slopes([near], K, L) * c) atol = tol
    end

    # the plasma oscillation x = ξ + ε sin ξ cos t of a cold beam has φ = -ε cos x cos t
    N, ε = 32, 1e-4
    ξ = [(i - 0.5) * 2pi / N for i in 1:N]
    ts, zs = 0.05:0.1:0.95, range(0, 2pi; length = 9)'
    for (T, tol) in ((Float64, 3e-3 * ε), (Float32, 3e-2 * ε))
        φ = run_labels(ξ .+ ε .* sin.(ξ), zero(ξ), fill(2pi / N, N), 2pi, 5, 0.1, 10; T).potential
        field = -ε .* sin.(zs) .* cos.(ts)
        @test largest_difference(φ.(ts, zs), -ε .* cos.(zs) .* cos.(ts)) < tol
        @test largest_difference(electric_field.(φ, ts, zs), field) < tol
    end
end

@testset "The times of the potential" begin
    L = 4pi
    x, v, w = random_labels(20, L)
    outside = r"^ArgumentError: SpaceTimePotential: t = .* is not in the run from .* to "
    no_position = r"^ArgumentError: SpaceTimePotential: x is finite in Float(32|64), got "
    no_window = r"^ArgumentError: SpaceTimePotential: the run has no window"
    for T in (Float64, Float32), t₀ in (0, 1000)

        go(t₁) = run!(FlowMapIntegrator(unit_density, make_labels(x, v, w; T),
            FourierModes(T(L), 3), (t₀, t₁), 0.3)).potential
        φ, tol = go(t₀ + 1.2), 200 * eps(T)
        value(n, ℓ) = only(basis([1.0], 3, L) * coefficients_at(φ.coefficients[:, :, n], ℓ))
        last_time = φ.times[end]
        for n in 0:3, d in (-3, 0, 3)
            # the potential jumps, so the two windows of an end give two values
            n > 0 && @test abs(value(n, 1) - value(n + 1, -1)) > 10tol
            @test φ(φ.times[n + 1] + d * eps(T) * last_time, 1.0) ≈ value(n + 1, -1) atol = tol
        end
        for d in (-3, 0, 3)
            @test φ(last_time + d * eps(T) * last_time, 1.0) ≈ value(4, 1) atol = tol
        end
        # just before an end, the window that ends
        t₀ == 0 &&
            @test φ(φ.times[2] - 100 * eps(T) * last_time, 1.0) ≈ value(1, 1) atol = 1e-4
        none = go(t₀)
        for f in (φ, (t, y) -> electric_field(φ, t, y))
            for t in (t₀ - 0.1, t₀ + 1.3, 1e300, NaN, Inf, -Inf)
                @test_throws outside f(t, 1.0)
            end
            for y in (NaN, Inf, -Inf)
                @test_throws no_position f(t₀ + 0.1, y)
            end
            T === Float32 && @test_throws no_position f(t₀ + 0.1, 1e300)
            @test isfinite(f(t₀ + 0.1, floatmax(T)))
        end
        for t in (t₀, t₀ + 0.1, NaN)
            @test_throws no_window none(t, 1.0)
            @test_throws no_window electric_field(none, t, 1.0)
        end
    end
end

@testset "Allocations of a point" begin
    if Base.JLOptions().code_coverage == 0 && Base.JLOptions().check_bounds == 0 # skipped where a run forces --check-bounds=yes
        @test min_allocated(collect, 1:4) > 0
        x, v, w = random_labels(20, 4pi)
        for T in (Float64, Float32)
            φ = run_labels(x, v, w, 4pi, 3, 0.3, 2; T).potential
            @test min_allocated(φ, T(0.4), T(1)) == 0
            @test min_allocated(electric_field, φ, T(0.4), T(1)) == 0
        end
    end
end
