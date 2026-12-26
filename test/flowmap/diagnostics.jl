# The loop integral of label states and the dual residual of a window, against closed forms and
# references that share no code with `src/flowmap/`.

using Random: MersenneTwister
using Test
using VlasovMethods

include("../helpers/flow_map_reference.jl")

loop_angles(M) = 2pi .* (0:(M - 1))' ./ M

@testset "The loop integral" begin
    r = MersenneTwister(2)
    for T in (Float64, Float32), M in (3, 4, 7, 16, 33)

        # trigonometric polynomials of the largest degree below M / 2
        N, D = 5, (M - 1) ÷ 2
        a, b, c, d = (randn(r, N, D) for _ in 1:4)
        w, θ = randn(r, N), loop_angles(M)
        wave(p, q) = sum(p[:, k] .* cos.(k .* θ) .+ q[:, k] .* sin.(k .* θ) for k in 1:D)
        X, V = wave(a, b), wave(c, d)
        forward = [w[p] * k * c[p, k] * b[p, k] for p in 1:N, k in 1:D]
        backward = [w[p] * k * d[p, k] * a[p, k] for p in 1:N, k in 1:D]
        exact = pi * (sum(forward) - sum(backward))
        unit = eps(T) * pi * (sum(abs, forward) + sum(abs, backward))
        value = @inferred loop_integral(T.(w), T.(X), T.(V))
        @test value isa T
        @test value ≈ exact atol = 100 * unit
        # the shift rounds the input by 1000 eps
        @test loop_integral(T.(w), T.(X .+ 1000), T.(V .- 1000)) ≈ exact atol = 5000 * unit
    end
end

@testset "The edges of the loop integral" begin
    θ = loop_angles(8)
    X, V = [cos.(θ); 2 .* cos.(θ)], [sin.(θ); sin.(θ)]
    @test loop_integral([1, 2], X, V) ≈ -5pi rtol = 1e-14
    @test loop_integral([1 2], X, V) == loop_integral([1, 2], X, V)
    @test (@inferred loop_integral([1], [1 0 -1 0], [0 1 0 -1])) isa Float64
    @test loop_integral([1, 2], Float32.(X), Float32.(V)) isa Float32
    @test loop_integral([1.0, 2.0], Float32.(X), Float32.(V)) isa Float64
    @test loop_integral(big.([1, 2]), big.(X), big.(V)) isa BigFloat
    # Float16 loops where T(r) / M rounds to 1 or O(M²) summation would lose accuracy
    for M in (512, 2048, 2049, 2050)
        φ = loop_angles(M)
        val = @inferred loop_integral(Float16[1], Float16.(cos.(φ)), Float16.(sin.(φ)))
        @test val isa Float16
        @test isfinite(val)
        @test val ≈ Float16(-pi) rtol = 8 * eps(Float16)
    end
    for E in (Real, Number, Any, Union{Missing, Float64}, ComplexF64)
        refusal = "ArgumentError: loop_integral: the element types promote to a floating-point " *
                  "type, got $E"
        @test_throws refusal loop_integral(E[1, 2], X, V)
        @test_throws refusal loop_integral([1, 2], Matrix{E}(X), V)
        @test_throws refusal loop_integral(E[], zeros(0, 4), zeros(0, 4))
    end
    sizes = r"^DimensionMismatch: loop_integral: "
    @test_throws sizes loop_integral([1, 2], X, V[:, 1:7])
    @test_throws r"\(2, 8\), \(2, 7\) and \(2,\)" loop_integral([1, 2], X, V[:, 1:7])
    @test_throws sizes loop_integral([1, 2, 3], X, V)
    @test_throws r"\(2, 8\), \(2, 8\) and \(3,\)" loop_integral([1, 2, 3], X, V)
    # a matrix of the weights has one row
    @test_throws sizes loop_integral([1 2; 3 4], [X; X], [V; V])
    for T in (Float64, Float32)
        tol = 50 * eps(T)
        @test loop_integral(T[], zeros(T, 0, 4), zeros(T, 0, 4)) === zero(T)
        for M in (0, 1, 2)
            @test_throws Regex("^ArgumentError: loop_integral: .*at least 3 points.*got $M") loop_integral(
                ones(T, 1), ones(T, 1, M), ones(T, 1, M))
        end
        # a label of weight zero does not count, whatever its state
        for bad in (T(Inf), T(NaN), T(0.3) * floatmax(T))
            @test loop_integral(T[0, 1], T.(X) .* [bad, 1], T.(V) .* [bad, 1]) ≈ -2pi rtol = tol
        end
        circle, flat = T.([cos.(θ); sin.(θ)]), ones(T, 1, 8)
        x, v = circle[1:1, :], circle[2:2, :]
        bad = copy(x)
        bad[2] = Inf
        @test isnan(loop_integral(T[1], bad, v)) && isnan(loop_integral(T[1], x, bad))
        @test isnan(loop_integral(T[1], bad, flat)) && isnan(loop_integral(T[1], flat, bad))
        @test isnan(loop_integral(T[Inf], x, v)) && isnan(loop_integral(T[Inf], flat, flat))
        @test loop_integral(T[1, 2], [x; flat], [flat; v]) === zero(T)
        # factors near the ends of the range whose product is of the order of 1
        large, small = T(0.3) * floatmax(T), 3 * floatmin(T)
        product = Float64(big(large) * big(small))
        @test loop_integral([small], large .* x, v) ≈ -pi * product rtol = tol
        for (q, r) in ((small, sqrt(large)), (large, sqrt(small)))
            @test loop_integral([q], r .* x, r .* v) ≈ -pi * product rtol = tol
        end
        # a loop whose range is beyond floatmax
        for g in (T(0.9) * floatmax(T), floatmax(T))
            exact = pi * Float64(big(small) * big(g))
            @test loop_integral([small], g .* x, v) ≈ -exact rtol = tol
            @test loop_integral([small], v, g .* x) ≈ exact rtol = tol
            # the largest entry is small and the smallest one is -g
            below = g .* ((x .- 1) ./ 2)
            below[1] = floatmin(T)
            @test loop_integral([small], below, v) ≈ -exact / 2 rtol = tol
        end
        # a loop of subnormal numbers, whose cosine coefficient is 4 + 3√2 times the smallest one
        least = nextfloat(zero(T))
        steps = least .* T[8 6 0 -6 -8 -6 0 6]
        exact = pi * Float64(big(T(1e30)) * big(least) * (4 + 3 * sqrt(big(2))))
        @test loop_integral([T(1e30)], steps, v) ≈ -exact rtol = tol
        @test loop_integral([T(1e30)], v, steps) ≈ exact rtol = tol
        # terms beyond floatmax that cancel, before a smaller term and before the smallest one
        @test loop_integral([large, -large, large], [4x; 4x; x ./ 8], [v; v; v]) ≈
              -pi * Float64(big(large) / 8) rtol = tol
        @test loop_integral([large, -large, small], [x; x; x], [v; v; v]) ≈
              -pi * Float64(small) rtol = tol
        @test loop_integral([large, -large], [x; x], [v; v]) === zero(T)
        @test loop_integral([small, large], [x; x], [v; v]) ≈ -pi * Float64(large) rtol = tol
        # a term of zero with large factors, of a constant and of a loop without area
        for u in (flat, x)
            @test loop_integral([large, small], [x; x], [u; v]) ≈ -pi * Float64(small) rtol = tol
        end
    end
end

@testset "The loop of a run" begin
    L, K, h, N = 4pi, 4, 0.3, 20
    x, v, w = random_labels(N, L)
    r = MersenneTwister(1)
    a, b, c, d = (randn(r, N) for _ in 1:4)
    θ, e = loop_angles(16), 1e-2
    X = x .+ e .* (a .* cos.(θ) .+ b .* sin.(θ))
    V = v .+ e .* (c .* cos.(θ) .+ d .* sin.(θ))
    first_integral = loop_integral(w, X, V)
    @test first_integral ≈ pi * e^2 * sum(w .* (c .* b .- d .* a)) rtol = 1e-11
    function change(step)
        states = [step(X[:, m], V[:, m]) for m in axes(X, 2)]
        Y, U = reduce(hcat, first.(states)), reduce(hcat, last.(states))
        return abs(loop_integral(w, Y, U) / first_integral - 1)
    end
    for n in (1, 10)
        function method(y, u)
            labels = run_labels(y, u, w, L, K, h, n).labels
            return positions(labels), velocities(labels)
        end
        # the control takes the potential from the start of the window
        control(y, u) = reference_scheme(y, u, w, L, K, h, n; field = :start)
        @test change(method) < 1e-9
        @test change(control) > 1e-3
    end
end

@testset "The dual residual" begin
    L = 4pi
    # The dual residual of a load w a₁ exp(iqℓ) of one mode of the period P, whose potential is the
    # projection A + iBℓ on degree 1 by the rule. A label of the weight w → 0 moves freely and has
    # such a load, with q = πvh/P.
    function free_load(w, v, P, h)
        _, b, l = suzuki()
        q = pi * v * h / P
        A, B = sum(b .* cos.(q .* l)), 3 * sum(b .* l .* sin.(q .* l))
        integral = 2 + 2A^2 + 2B^2 / 3 - 4A * sin(q) / q - 4B * (sin(q) - q * cos(q)) / q^2
        return w * P / (pi * sqrt(2L)) * sqrt(h / 2 * integral)
    end
    # The label of v = 5000 crosses 400 periods in a window.
    for (T, v, h, tol) in ((Float64, 3.0, 0.5, 1e-8), (Float64, 20.0, 1.0, 1e-8),
        (Float64, 5000.0, 1.0, 1e-7), (Float32, 3.0, 0.5, 1e-4), (Float32, 20.0, 1.0, 1e-4))
        sol = run_labels([1.0], [v], [1e-12], L, 1, h, 3; T)
        @test (@inferred dual_residual(sol, 2)) isa T
        @test dual_residual(sol, 2) ≈ free_load(1e-12, v, L, h) rtol = tol
    end
    # labels whose phase turns by 8500 and 15000 in the window
    for v in (1.7e4, 3e4)
        sol = run_labels([1.0], [v], [1e-12], L, 1, 1.0, 1; T = Float32)
        @test dual_residual(sol, 1) ≈ free_load(1e-12, v, L, 1.0) rtol = 2e-3
    end
    # 13 equidistant labels load the mode 13 alone. It turns by 32π in the window, so its phase is the
    # same at the ends of 8 and of 16 pieces.
    row = run_labels(L / 13 .* (1:13), fill(16L / 13, 13), fill(1e-12, 13), L, 13, 1.0, 1)
    @test dual_residual(row, 1) ≈ free_load(13e-12, 16L / 13, L / 13, 1.0) rtol = 1e-8
    x, v, w = random_labels(20, L)
    for (T, tol) in ((Float64, 1e-8), (Float32, 2e-3)),
        (K, h, substeps) in ((1, 0.3, 1), (5, 1.0, 2)), n in (1, 3)
        go(m) = run_labels(x, v, w, L, K, h, m; T, substeps)
        sol, start = go(3), go(n - 1).labels
        reference = reference_dual_residual(sol.potential.coefficients[:, :, n],
            positions(start), velocities(start), w, K, L, h)
        @test dual_residual(sol, n) ≈ reference rtol = tol
    end
    d = [dual_residual(run_labels(x, v, w, L, 4, h, 1), 1) for h in (0.1, 0.05, 0.025)]
    @test all(p -> 2.45 < p < 2.55, log2.(d[1:2] ./ d[2:3]))
end

@testset "The edges of the dual residual" begin
    L = 4pi
    x, v, w = random_labels(20, L)
    no_number = r"^ArgumentError: dual_residual: n is the number of a window, .* from 1 to 2, got "
    for T in (Float64, Float32)
        sol = run_labels(x, v, w, L, 3, 0.3, 2; T)
        numbers() = [state(sol.initial_labels); state(sol.labels);
                     vec(sol.potential.coefficients)]
        before = numbers()
        for n in (0, -1, 3, true, 1.0, "1", big(2)^70)
            @test_throws no_number dual_residual(sol, n)
        end
        for I in (Int8, UInt64, BigInt)
            @test dual_residual(sol, I(1)) === dual_residual(sol, 1)
            @test dual_residual(sol, I(2)) === dual_residual(sol, 2)
        end
        @test numbers() == before
        @test_throws r"^ArgumentError: dual_residual: the run has no window" dual_residual(
            run_labels(x, v, w, L, 3, 0.3, 0; T), 1)
        @test dual_residual(run_labels(x, v, zero(w), L, 3, 0.3, 2; T), 2) === zero(T)
        # labels of weight zero do not count, also a fast one, whose phase has a large round-off
        fast = T === Float64 ? 1e8 : 1e4
        more = run_labels([x; 1.0], [v; fast], [w; 0.0], L, 3, 0.3, 2; T)
        @test dual_residual(more, 2) ≈ dual_residual(sol, 2) rtol = 1000 * eps(T)
        # a uniform beam, at rest and moving, in units of length s and of time q: the loads are
        # round-off, and those of the moving beam change with the time
        ξ = [(i - 0.5) * 2pi / 32 for i in 1:32]
        for u in (0, 0.5), (s, q) in ((1, 1), (3e-8, 1), (1e12, 1), (1, 3e-8), (1, 1e12))

            velocity, density = fill(u * s / q, 32), fill(s / q^2 * 2pi / 32, 32)
            beam = run_labels(s .* ξ, velocity, density, s * 2pi, 5, 0.5q, 2; T)
            @test dual_residual(beam, 2) < 100 * eps(T) * (s / q)^1.5
        end
        # units of length and of time
        tol = T === Float64 ? 1e-7 : 2e-3
        for s in (3e-8, 7e7)
            long = run_labels(s .* x, s .* v, s .* w, s * L, 3, 0.3, 2; T)
            slow = run_labels(x, v ./ s, w ./ s^2, L, 3, 0.3s, 2; T)
            @test dual_residual(long, 2) ≈ s^1.5 * dual_residual(sol, 2) rtol = tol
            @test dual_residual(slow, 2) ≈ s^-1.5 * dual_residual(sol, 2) rtol = tol
        end
    end
    # residuals near the round-off of ρ, which the round-off of the path does not hide, and labels in a
    # fast frame. s and q are the units of length and of time.
    function near_reference(N, K, h, m; s = 1, q = 1, u = 0, load = 1)
        a, b, c = random_labels(N, L)
        X, V, W = s .* a, s / q .* (b .+ u), load * s / q^2 .* c
        P, H = s * L, q * h
        sol = run_labels(X, V, W, P, K, H, 1; T = Float32)
        start = sol.initial_labels
        reference = reference_dual_residual(sol.potential.coefficients[:, :, 1],
            Float64.(positions(start)), Float64.(velocities(start)), W, K, P, H; m)
        k = 2pi / P
        noise = eps(Float32) * (1 + k * maximum(abs.(X) .+ H .* abs.(V))) * sqrt(H) *
                sqrt(2 / P) / k * sum(W)
        return abs(dual_residual(sol, 1) - reference) <= max(noise, 2e-3 * reference)
    end
    @test near_reference(1, 4, 0.04, 400)
    @test near_reference(1, 16, 0.003, 400)
    @test near_reference(5, 1, 2.0, 40000; u = 5000, load = 2)
    for (N, K, h) in ((1, 1, 0.04), (20, 8, 0.003)),
        (s, q) in ((1, 1), (1e-8, 1), (1e8, 1), (1, 1e-8), (1, 1e8))

        @test near_reference(N, K, h, 400; s, q)
    end
    # two fast labels whose loads cancel, so that the value is the round-off of their phases
    for u in (5700, 6900, 8100)
        pair = run_labels([-pi / 2, pi / 2], [u, u], [1, 1], 2pi, 1, 1.0, 1; T = Float32)
        @test dual_residual(pair, 1) <= eps(Float32) * (1 + pi / 2 + u) * sqrt(1 / pi) * 2
    end
    # labels that 16384 pieces do not resolve: one that crosses 8e5 periods in the window, and one
    # whose phase turns by 2π in each piece and is the same at all their ends
    unresolved = r"^dual_residual: the integral over window 1 does not converge with 16384 pieces"
    for u in (1e7, 2^14 * L)
        racing = run_labels([1.0], [u], [1e-12], L, 1, 1.0, 1)
        @test_throws unresolved dual_residual(racing, 1)
    end
    # a fast label too light to change the value, whose phase turns by 1.8 and by 2.2 in each of them
    light(turn) = run_labels(
        [x; 1.0], [v; turn * 2^14 / 0.15], [w; 1e-20], L, 1, 0.3, 1)
    @test dual_residual(light(1.8), 1) ≈ dual_residual(run_labels(x, v, w, L, 1, 0.3, 1), 1) rtol = 1e-7
    @test_throws unresolved dual_residual(light(2.2), 1)
    # a trajectory that leaves the finite numbers inside _dual_residual fails rather than returning
    # a finite norm from partial loads
    let modes = FourierModes(1.0f0, 1),
        W = VlasovMethods._FlowMapWork(modes, Float32[1.0f0]),
        rule = VlasovMethods._particle_rule(Float32, 1),
        C = Float32[0.0 0.0; floatmax(Float32) 0.0]

        @test isnan(VlasovMethods._dual_residual(
            W, rule, 1.0f0, Float32[0.0f0],
            Float32[floatmax(Float32)], zeros(Float32, 2, 2), 8))
        @test isnan(VlasovMethods._dual_residual(
            W, rule, 1.0f0, Float32[0.0f0], Float32[0.0f0], C, 8))
    end
end
