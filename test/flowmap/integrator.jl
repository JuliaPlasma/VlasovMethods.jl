# The arguments of the flow-map method, the solve of a window, and its scales.

using LinearAlgebra: det, norm, svdvals
using ParticleMethods: ParticleList, Species
using Random: MersenneTwister
using Test
using VlasovMethods

include("../helpers/allocations.jl")
include("../helpers/flow_map_reference.jl")

@testset "The refusals of the constructors" begin
    for K in (0, -1, true, 2.0, big(2)^70)
        @test_throws r"^ArgumentError: FourierModes: the number K of modes" FourierModes(4pi, K)
    end
    for L in (0.0, -1.0, NaN, Inf)
        @test_throws r"^ArgumentError: FourierModes: the period L" FourierModes(L, 2)
    end
    @test FourierModes(3, Int32(2)).L === 3.0
    @test FourierModes(3, Int32(2)).K === 2
    @test FourierModes(4.0f0, 1).L === 4.0f0

    x, v, w = [1.0, 2.0], [0.5, -0.5], [1.0, 2.0]
    modes = FourierModes(4pi, 2)
    good = make_labels(x, v, w)
    function build(; f = unit_density, labels = good, modes = modes, tspan = (0.0, 1.0),
            tstep = 0.5, kwargs...)
        return FlowMapIntegrator(f, labels, modes, tspan, tstep; kwargs...)
    end
    @test build() isa VlasovMethods.ParticleMethod
    @test_throws MethodError FlowMapIntegrator(unit_density, good, modes, (0.0, 1.0))

    # the labels
    for bad in (ParticleDistribution(1, 2, 4), ParticleDistribution(2, 1, 4), [1.0 2.0])
        @test_throws r"^ArgumentError: FlowMapIntegrator: .*one velocity dimension" build(labels = bad)
    end
    @test_throws r"^ArgumentError: FlowMapIntegrator: there are no labels" build(
        labels = make_labels(Float64[], Float64[], Float64[]))
    for T in (Int, BigFloat, Float16, Real)
        @test_throws Regex("^ArgumentError: FlowMapIntegrator: .*Float32 or Float64, got $T") build(
            labels = make_labels([1, 2], [0, 1], [1, 1]; T))
    end
    unweighted = ParticleList(zeros(2, 3); variables = (x = 1:1, v = 2:2))
    @test_throws r"^ArgumentError: FlowMapIntegrator: .*x, v and w" build(
        labels = ParticleDistribution(1, 1, unweighted))
    for bad in (NaN, Inf, -Inf)
        @test_throws r"^ArgumentError: FlowMapIntegrator: a position .*not finite" build(
            labels = make_labels([1, bad], v, w))
        @test_throws r"^ArgumentError: FlowMapIntegrator: a velocity .*not finite" build(
            labels = make_labels(x, [1, bad], w))
        @test_throws r"^ArgumentError: FlowMapIntegrator: a weight .*not finite" build(
            labels = make_labels(x, v, [1, bad]))
    end
    @test_throws r"^ArgumentError: FlowMapIntegrator: the sum of the weights is not finite" build(
        labels = make_labels(x, v, fill(0.6floatmax(), 2)))
    # weights that are finite and positive in Float64 alone: Inf in Float32 is refused, 0 is a tracer
    mixed(w) = ParticleDistribution(1, 1,
        ParticleList(Float32[1 2; 0 1]; variables = (x = 1:1, v = 2:2),
            particle_parameters = (; w)))
    @test_throws r"^ArgumentError: FlowMapIntegrator: a weight is not finite in Float32" build(
        labels = mixed([1.0 1e39]))
    @test build(labels = mixed([1.0 1e-60])).labels.particles.w == [1 0]
    # the same for a position and a velocity, where the list holds the other two
    for (name, rest, word) in ((:x, (:v, :w), "position"), (:v, (:x, :w), "velocity"))
        entry(a) = ParticleDistribution(1, 1,
            ParticleList(Float32[1 2; 1 2]; variables = NamedTuple{rest}((1:1, 2:2)),
                particle_parameters = NamedTuple{(name,)}((a,))))
        @test_throws Regex("^ArgumentError: FlowMapIntegrator: a $word is not finite in Float32") build(
            labels = entry([1e39, 0]))
        @test getproperty(build(labels = entry([1, 1e-60])).labels.particles, name) ==
              [1, 0]
    end
    # an entry that is no array of real numbers, and one label whose weight is an array
    weighted(w; z = [1.0 2; 0.5 0.1], kind = :parameters) = ParticleDistribution(1, 1,
        ParticleList(z; variables = (x = 1:1, v = 2:2), (kind => (; w),)...))
    @test_throws r"^ArgumentError: FlowMapIntegrator: each label has one number" build(
        labels = weighted(3.0; z = [1.0; 0.5;;]))
    @test length(run!(build(labels = weighted([3.0]; z = [1.0; 0.5;;]))).energy) == 3
    @test_throws r"^ArgumentError: FlowMapIntegrator: each label has one number" build(
        labels = weighted((1.0, 2.0)))
    for bad in ([1.0 missing], [1.0+1im 2])
        @test_throws r"^ArgumentError: FlowMapIntegrator: each label has one number" build(
            labels = weighted(bad; kind = :particle_parameters))
    end
    # two of the three in one row of the list
    for (z, variables, parameters) in (
        ([1.0 2.0], (x = 1:1, v = 1:1), (; w = [1.0 2.0])),
        ([1.0 2.0; 0.5 0.1], (x = 1:1, v = 2:2, w = 2:2), (;)))
        list = ParticleList(z; variables, parameters)
        @test_throws r"^ArgumentError: FlowMapIntegrator: x, v and w are different rows" build(
            labels = ParticleDistribution(1, 1, list))
    end
    # an entry of the list with more than one number for a label
    wide = zeros(3, 2)
    for (variables, w) in (((x = 1:2, v = 3:3), ones(1, 2)), (
        (x = 1:1, v = 2:3), ones(1, 2)),
        ((x = 1:1, v = 2:2), ones(2, 2)))
        list = ParticleList(wide; variables, particle_parameters = (; w))
        @test_throws r"^ArgumentError: FlowMapIntegrator: each label has one number" build(
            labels = ParticleDistribution(1, 1, list))
    end
    @test_throws r"^ArgumentError: FlowMapIntegrator: a weight is negative" build(
        labels = make_labels(x, v, [1, -1e-3]))
    for species in (Species(:a, 2.0, 1.0), Species(:a, 1.0, 2.0))
        @test_throws r"^ArgumentError: FlowMapIntegrator: .*charge 1 and the mass 1" build(
            labels = make_labels(x, v, w; species = [species]))
    end
    limit = 4pi / sqrt(eps())
    for s in (1, -1)
        @test_throws r"^ArgumentError: FlowMapIntegrator: the position .*half of its digits" build(
            labels = make_labels([1.25 * s * limit, 1], v, w))
        @test build(labels = make_labels([0.75 * s * limit, 1], v, w)) isa FlowMapIntegrator
    end

    # f₀, the period, the times and the keywords
    @test_throws r"^ArgumentError: FlowMapIntegrator: f₀ takes" build(f = x -> x)
    single = make_labels(x, v, w; T = Float32)
    @test_throws r"^ArgumentError: FlowMapIntegrator: the period .*Float32" build(
        labels = single, modes = FourierModes(1e-60, 1))
    @test_throws r"^ArgumentError: FlowMapIntegrator: the period .*Float32" build(
        labels = single, modes = FourierModes(1e60, 1))
    # a period so small that the second derivative of a mode overflows, on both sides of the limit
    rest(T) = make_labels([0, 0], [0, 0], [1, 1]; T)
    for (T, L, K) in ((Float64, 1e-310, 1), (Float32, 1e-38, 1), (Float64, 2.0e-205, 4),
        (Float32, 1.5e-25, 4))
        @test_throws r"^ArgumentError: FlowMapIntegrator: the period .* is too small for K = \d" build(
            labels = rest(T), modes = FourierModes(L, K))
    end
    for (T, L) in ((Float64, 2.0e-205), (Float32, 1.5e-25))
        @test build(labels = rest(T), modes = FourierModes(L, 1)) isa FlowMapIntegrator
    end
    for tstep in (0.0, -0.5, NaN, Inf)
        @test_throws r"^ArgumentError: FlowMapIntegrator: tstep is finite" build(; tstep)
    end
    @test_throws r"^ArgumentError: FlowMapIntegrator: tstep is finite" build(
        labels = single, tstep = 1e-60)
    for tspan in ((1.0, 0.0), (0.0, NaN), (NaN, 1.0), (-Inf, 1.0), (0.0, Inf))
        @test_throws r"^ArgumentError: FlowMapIntegrator: tspan" build(; tspan)
    end
    # a span whose length overflows
    @test_throws r"^ArgumentError: FlowMapIntegrator: tspan" build(
        tspan = (-1.7e308, 1.7e308), tstep = 1e300)
    @test_throws r"^ArgumentError: FlowMapIntegrator: tstep .* separate" build(
        tspan = (1e16, 1e16 + 8), tstep = 2.0)
    # the two sides of 16 eps · max(|t₀|, |t₁|)
    @test_throws r"^ArgumentError: FlowMapIntegrator: tstep .* separate" build(
        tspan = (-1.0, 0.0), tstep = 16eps())
    @test build(tspan = (-1.0, 0.0), tstep = 17eps()) isa FlowMapIntegrator
    for substeps in (0, true, 1.0)
        @test_throws r"^ArgumentError: FlowMapIntegrator: substeps" build(; substeps)
    end
    for on_failure in (:stop, "warn")
        @test_throws r"^ArgumentError: FlowMapIntegrator: on_failure is :error or :warn" build(;
            on_failure)
    end

    # the method keeps a copy of the labels
    mine = make_labels(x, v, w)
    method = build(labels = mine)
    expected = run!(build())
    mine.particles.x .= NaN
    mine.particles.v .= NaN
    mine.particles.w .= NaN
    @test state(run!(method).labels) == state(expected.labels)
    @test run!(method).potential.coefficients == expected.potential.coefficients
end

@testset "The tensor nodes" begin
    modes = FourierModes(4pi, 4)
    d = flow_map_labels(landau, modes, (-6, 6), 9, 128)
    x, v = reshape(positions(d), 9, 128), reshape(velocities(d), 9, 128)
    w = reshape(vec(d.particles.w), 9, 128)
    Δx, Δv = 4pi / 9, 12 / 128
    @test x ≈ [(i - 0.5) * Δx for i in 1:9, j in 1:128] rtol = 1e-14
    @test v ≈ [-6 + (j - 0.5) * Δv for i in 1:9, j in 1:128] rtol = 1e-14
    @test w ≈ landau.(x, v) .* (Δx * Δv) rtol = 1e-14
    # the midpoint rule is exact for the mode in x, and the tail beyond |v| = 6 is 2e-9
    @test sum(w) ≈ 4pi rtol = 1e-8

    single = flow_map_labels(landau, FourierModes(Float32(4pi), 4), (-6, 6), 9, 128)
    @test eltype(single) === eltype(single.particles.w) === Float32
    @test length(flow_map_labels(landau, modes, (-6, 6), 9, 1).particles) == 9

    @test_throws r"^ArgumentError: flow_map_labels: 8 nodes.*at least 9" flow_map_labels(
        landau, modes, (-6, 6), 8, 16)
    # a number of modes whose 2K + 1 does not fit into an Int
    @test_throws r"^ArgumentError: flow_map_labels: 9 nodes" flow_map_labels(
        landau, FourierModes(4pi, typemax(Int)), (-6, 6), 9, 16)
    for (nx, nv) in ((9, 0), (0, 16), (9, true), (9.0, 16))
        @test_throws r"^ArgumentError: flow_map_labels: the numbers of nodes" flow_map_labels(
            landau, modes, (-6, 6), nx, nv)
    end
    # numbers of nodes whose product does not fit into their own type
    for (nx, nv) in ((Int16(32), Int16(1024)), (UInt8(20), UInt8(20)))
        a = flow_map_labels(landau, modes, (-6, 6), nx, nv)
        b = flow_map_labels(landau, modes, (-6, 6), Int(nx), Int(nv))
        @test state(a) == state(b) && a.particles.w == b.particles.w
    end
    # a number of labels that no array holds: the product wraps, and the bytes do
    for n in (2^40, 2^31)
        @test_throws r"^ArgumentError: flow_map_labels: .* nodes do not fit" flow_map_labels(
            landau, modes, (-6, 6), n, n)
    end
    for vspan in ((6, -6), (1, 1), (NaN, 1), (0, Inf), (-floatmax(), floatmax()))
        @test_throws r"^ArgumentError: flow_map_labels: the velocity span" flow_map_labels(
            landau, modes, vspan, 9, 16)
    end
    for f in ((x, v) -> -one(x), (x, v) -> NaN, (x, v) -> Inf)
        @test_throws r"^ArgumentError: flow_map_labels: f₀ is finite and not negative" flow_map_labels(
            f, modes, (-6, 6), 9, 16)
    end
    # a finite f₀ whose cell weight f₀ Δx Δv overflows
    @test_throws r"^ArgumentError: flow_map_labels: a weight is not finite in Float32" flow_map_labels(
        (x, v) -> 1.0f20, FourierModes(1.0f10, 1), (-1.0f10, 1.0f10), 3, 1)
    @test_throws r"^ArgumentError: flow_map_labels: a weight is not finite in Float64" flow_map_labels(
        (x, v) -> 1.0e200, FourierModes(1.0e100, 1), (-1.0e100, 1.0e100), 3, 1)
    # a finite cell weight whose intermediate product f₀ Δx or Δx Δv overflows
    for (T, fval, Lval, vspan, expected) in (
        (Float64, 1.0e300, 1.0e10, (-1.0e-300, 1.0e-300), 2.0e10 / 3),
        (Float32, 1.0f35, 1.0f10, (-1.0f-35, 1.0f-35), 2.0f10 / 3),
        (Float64, 1.0e-300, 3.0e200, (0.0, 1.0e200), 1.0e100))
        scaled = flow_map_labels((x, v) -> fval, FourierModes(Lval, 1), vspan, 3, 1)
        @test eltype(scaled.particles.w) === T
        @test all(wi -> isapprox(wi, expected; rtol = 8 * eps(T)), scaled.particles.w)
    end
end

@testset "The long window" begin
    for (f, h) in ((landau, 3), (landau, 4), (two_stream, 3.5)), T in (Float64, Float32)

        sol = run_nodes(T, h; f)
        @test sol.converged == [true]
        @test sol.residual[1] < 20eps(T)
        @test sol.singular_value[1] > 0.3
        # The residual rises from the third iteration on and falls later, so this window needs more
        # iterations than a stop at a rise allows.
        f === landau && h == 4 && T === Float64 && @test 100 < sol.iterations[1] < 300
    end
end

@testset "The stop of the iteration" begin
    # The history of the residual, from the sweep of the package, and the first iteration where the
    # smallest residual is at the bound and two later ones are not smaller. The residuals there are
    # round-off, so the iteration can differ in single cases where the compiler rounds otherwise.
    x, v, w = random_labels(20, 4pi)
    agree = Bool[]
    for T in (Float64, Float32), h in (0.3, 0.5, 1.0, 1.5, 2.0, 3.0)

        X, V, H = T.(x), T.(v), T(h)
        modes = FourierModes(T(4pi), 3)
        W = VlasovMethods._FlowMapWork(modes, T.(w))
        rule = VlasovMethods._particle_rule(T, 1)
        m = VlasovMethods._time_mass(rule)
        bound = eps(T) * (1 + maximum(abs.(X) .+ H .* abs.(V)) / 2)
        C = [VlasovMethods._flow_map_loads(W, X) zeros(T, 6)]
        history, iterates = T[], Matrix{T}[]
        for _ in 1:100
            VlasovMethods._flow_map_sweep!(W, rule, H, X, V, C)
            push!(history, VlasovMethods._flow_map_residual(W, m, C))
            push!(iterates, C)
            C = W.G ./ [m[1] m[2]]
        end
        stop = findfirst(1:100) do n
            least, at = findmin(history[1:n])
            least <= bound && (at <= n - 2 || iszero(history[n]))
        end
        at = argmin(history[1:stop])
        sol = run_labels(x, v, w, 4pi, 3, h, 1; T)
        push!(agree, sol.iterations == [stop])
        @test sol.potential.coefficients[:, :, 1] ≈ iterates[at] rtol = 100 * eps(T)
    end
    @test count(agree) >= 9     # of 12
end

@testset "The window that does not converge" begin
    for T in (Float64, Float32)
        @test_throws r"^run!: .*does not converge in window 1, from t = 0.0 to t = 5.0: the residual is .* after 300 iterations.*smaller tstep" run_nodes(
            T, 5)
        # fewer labels than 2K + 1: the step decides whether the window converges
        few(h) = run_labels(random_labels(20, 4pi)..., 4pi, 128, h, 1; T)
        @test few(0.25).converged == [true]
        @test_throws r"^run!: .*does not converge in window 1" few(1.0)
    end
    sol = @test_logs (:warn, r"does not converge in window 1") run_nodes(
        Float64, 5; n = 3, on_failure = :warn)
    @test length(sol.converged) == size(sol.potential.coefficients, 3) == 3
    @test !sol.converged[1]
    @test sol.iterations[1] == 300
    # the bound is eps · (1 + k₁ max(|X₀| + h |V₀|)), below 1e-13 for these labels
    @test sol.converged == (sol.residual .< 1e-12)
    @test sol.residual[1] > 1e-3
    @test all(isfinite, sol.energy) && all(isfinite, state(sol.labels))
    # the labels of an unconverged window are those of its stored potential, so f keeps its value
    one_window = @test_logs (:warn,) run_nodes(Float64, 5; on_failure = :warn)
    value = one_window.(5, positions(one_window.labels), velocities(one_window.labels))
    first_labels = one_window.initial_labels
    @test value ≈ landau.(positions(first_labels), velocities(first_labels)) atol = 1e-10
    # the stored residual is that of the stored potential, not that of the last iterate
    w = vec(first_labels.particles.w)
    g = field_defect(one_window.potential.coefficients[:, :, 1], positions(first_labels),
        velocities(first_labels), w, 4pi, 8, 5)
    a₁ = sqrt(2 / 4pi) / (1 / 2)
    @test one_window.residual[1] ≈ norm(g) / (a₁ * sum(w)) rtol = 1e-10

    a = run_nodes(Float64, 0.25; n = 3)
    b = @test_logs run_nodes(Float64, 0.25; n = 3, on_failure = :warn)
    @test state(a.labels) == state(b.labels)
    @test all(b.converged)
end

# The field equation of a cold uniform beam at rest with the density 1 and one mode is linear for a
# small potential. This is its 2 × 2 matrix, normalised with the mass matrix in time.
function beam_matrix(h)
    d, b, l = suzuki()
    A = zeros(2, 2)
    for s in 1:2
        X = V = 0.0
        for i in 1:5
            X += h * d[i] * V
            A[1, s] += b[i] * X
            A[2, s] += b[i] * l[i] * X
            V += h * b[i] * (s == 1 ? 1 : l[i])
        end
    end
    m = sum(b .* l .^ 2)
    A[1, 1] += 1
    A[2, 2] += m
    return A ./ ([1, sqrt(m)] .* [1 sqrt(m)])
end

# The step between 6.5 and 7.5 where this matrix is singular, by bisection.
function singular_step()
    lo, hi = 6.5, 7.5
    for _ in 1:60
        mid = (lo + hi) / 2
        det(beam_matrix(mid)) * det(beam_matrix(lo)) > 0 ? (lo = mid) : (hi = mid)
    end
    return lo
end

@testset "The singular field equation" begin
    N, L = 16, 2pi
    q = [(i - 0.5) * L / N for i in 1:N]
    beam(h; T = Float64, kwargs...) = run_labels(
        q, zero(q), fill(L / N, N), L, 1, h, 1; T, kwargs...)
    for h in (0.5, 2.0, 4.0)
        @test beam(h).singular_value[1] ≈ minimum(svdvals(beam_matrix(h))) atol = 1e-13
    end
    # The Jacobian of the field equation at the stored coefficients, by differences. It holds the
    # curvature of the potential, which is zero for the beam.
    x, v, w = random_labels(20, 4pi)
    K = 3
    for h in (1.0, 2.0)
        sol = run_labels(x, v, w, 4pi, K, h, 1)
        J = difference_jacobian(vec(sol.potential.coefficients), 1e-2) do c
            vec(field_defect(reshape(c, 2K, 2), x, v, w, 4pi, K, h))
        end
        s = [ones(2K); fill(sqrt(3), 2K)]       # M^(-1/2)
        @test sol.singular_value[1] ≈ minimum(svdvals(s .* J .* transpose(s))) atol = 1e-10
    end

    h = singular_step()
    @test h ≈ 6.99051 atol = 1e-5
    slope = minimum(svdvals(beam_matrix(h + 1e-4))) / 1e-4
    for T in (Float64, Float32), on_failure in (:error, :warn)

        δ = sqrt(eps(T)) / slope
        singular = r"^run!: the field equation is singular in window 1, .*singular value is \d"
        @test_throws singular beam(h; T, on_failure)
        @test_throws singular beam(h + 0.75δ; T, on_failure)
        @test beam(h + 1.25δ; T, on_failure).singular_value[1] ≈ 1.25 * sqrt(eps(T)) rtol = 0.1
    end
end

@testset "Units and shifts" begin
    x, v, w = random_labels(20, 4pi)
    for T in (Float64, Float32)
        base = run_labels(x, v, w, 4pi, 3, 0.3, 5; T)
        for s in (3.0e-8, 7.0e7)
            # another unit of length: x, v, w and L scale alike
            r = run_labels(s .* x, s .* v, s .* w, s * 4pi, 3, 0.3, 5; T)
            @test all(r.converged) && maximum(r.residual) < 20eps(T)
            @test largest_difference(state(r.labels) ./ T(s), state(base.labels)) <
                  1e4 * eps(T)
            @test r.energy[end] / T(s)^3≈base.energy[end] rtol=1e4 * eps(T)
            @test r.singular_value ≈ base.singular_value rtol = 1e3 * eps(T)
            @test r.window_number ≈ base.window_number rtol = 1e4 * eps(T)
            charge = s^1.5 .* base.charge_singular_values
            @test r.charge_singular_values ≈ charge rtol = 1e4 * eps(T)
            # another unit of time: v / s, w / s² and the times × s
            r = run_labels(x, v ./ s, w ./ s^2, 4pi, 3, 0.3 * s, 5; T)
            @test all(r.converged) && maximum(r.residual) < 20eps(T)
            @test largest_difference(positions(r.labels), positions(base.labels)) <
                  1e4 * eps(T)
            @test r.energy[end] * T(s)^4≈base.energy[end] rtol=1e4 * eps(T)
            @test r.singular_value ≈ base.singular_value rtol = 1e3 * eps(T)
            @test r.window_number ≈ base.window_number rtol = 1e4 * eps(T)
            charge = base.charge_singular_values ./ s^2
            @test r.charge_singular_values ≈ charge rtol = 1e4 * eps(T)
        end
        # units in which h² overflows, or is subnormal, in Float32
        for (s, q) in ((1e14, 1e20), (1e-14, 1e-19))
            r = run_labels(s .* x, s / q .* v, s / q / q .* w, s * 4pi, 3, 0.3q, 5; T)
            @test r.window_number ≈ base.window_number rtol = 1e4 * eps(T)
        end
        # a unit of length in which the square of a wave number overflows, but no mode does
        s = T === Float32 ? 3e-20 : 1e-155
        r = run_labels(s .* x, s .* v, s .* w, s * 4pi, 3, 0.3, 5; T)
        @test all(r.converged) && maximum(r.residual) < 20eps(T)
        @test largest_difference(state(r.labels) ./ T(s), state(base.labels)) < 1e4 * eps(T)
        @test r.singular_value ≈ base.singular_value rtol = 1e3 * eps(T)
        for n in (3, 1000)
            r = run_labels(x .+ n * 4pi, v, w, 4pi, 3, 0.3, 5; T)
            @test all(r.converged)
            @test largest_difference(r.potential.coefficients, base.potential.coefficients) <
                  1000 * n * eps(T)
        end
        # The phases of fast labels lose digits, which the bound of the residual allows for.
        fast = run_labels(x, v .+ 1000, w, 4pi, 3, 1.0, 1; T)
        @test fast.converged == [true]
        @test fast.residual[1] < 1000 * eps(T)

        # a label that leaves the range of the positions
        for speed in (1e20, -1e20)
            @test_throws r"^run!: a label is more than 1/√eps periods from the origin after window 1, from t = 0.0" run_labels(
                [1.0, 2.0], [speed, 0.0], [1.0, 1.0], 4pi, 3, 0.3, 5; T)
        end
        # a phase k₁ x that overflows, and a position that overflows in the last drift
        big = floatmax(T)
        for (L, h) in ((0.1, 0.3), (4pi, 1.2))
            @test_throws r"^run!: a label is not finite in window 1, from t = 0.0" run_labels(
                [L / 9, L / 3], [0.9big, 0], [1, 1], L, 3, h, 5; T)
        end
        # weights near the largest number
        @test_throws r"^run!: .* window 1, from t = 0.0" run_labels(
            [1.0, 2.0], [1.0, 0.0], [0.1big, 0.1big], 4pi, 3, 0.3, 5; T)
        # one label at rest at x = 0 feels no force, and the Jacobian of the field equation overflows
        @test_throws r"^run!: the field equation is singular in window 1, .* singular value is NaN" run_labels(
            [0.0], [0.0], [0.3big], 4pi, 1, 30.0, 1; T)
        # a kinetic energy that overflows while the labels stay in their period
        speed = 2 * sqrt(big)
        @test_throws r"^run!: the energy is not finite after window 1, from t = 0.0" run_labels(
            [1.0], [speed], [1.0], 4pi, 3, inv(speed), 2; T)
        @test_throws r"^run!: the energy or momentum is not finite at t = 0\.0" run!(
            FlowMapIntegrator(unit_density, make_labels([1.0], [speed], [1.0]; T),
            FourierModes(T(4pi), 3), (zero(T), zero(T)), T(0.25)))
        # a zero-weight tracer whose velocity squared overflows still has zero energy and momentum
        tracer_v = T === Float64 ? 1.0e200 : 1.0f30
        tracer = run!(FlowMapIntegrator(
            unit_density, make_labels([zero(T)], [tracer_v], [zero(T)]; T),
            FourierModes(T(4pi), 1), (zero(T), zero(T)), T(0.25)))
        @test tracer.energy == [zero(T)]
        @test tracer.momentum == [zero(T)]
        # a load whose square overflows before dividing by two, while the field energy w² / π fits
        w_hi = T === Float64 ? 2.0e154 : 2.5f19
        high_field = run!(FlowMapIntegrator(
            unit_density, make_labels([zero(T)], [zero(T)], [w_hi]; T),
            FourierModes(T(4pi), 1), (zero(T), zero(T)), T(0.25)))
        @test isapprox(high_field.energy[1], T(BigFloat(w_hi)^2 / BigFloat(pi)); rtol = 8 *
                                                                                        eps(T))
        @test high_field.momentum == [zero(T)]
        @test_throws r"^run!: the energy or momentum is not finite at t = 0\.0" run!(
            FlowMapIntegrator(
            unit_density, make_labels([zero(T)], [zero(T)], [2 * w_hi]; T),
            FourierModes(T(4pi), 1), (zero(T), zero(T)), T(0.25)))
    end
    # f₀ enters the result through its values alone
    a = run_nodes(Float64, 0.25; n = 2)
    b = run!(FlowMapIntegrator((x, v) -> 1e-30 * landau(x, v), a.initial_labels,
        FourierModes(4pi, 8), (0, 0.5), 0.25))
    @test b(0.5, 1.0, 0.3) ≈ 1e-30 * a(0.5, 1.0, 0.3) rtol = 1e-14
end

@testset "The singular values of the charge" begin
    L = 4pi
    x, v, w = random_labels(20, L)
    for T in (Float64, Float32), K in (1, 5)

        sol = run_labels(x, v, w, L, K, 0.5, 4; T)
        @test sol.charge_singular_values isa Matrix{T}
        for n in 1:4
            # σ² are the eigenvalues of the 2 × 2 matrix of the products in time, where 1 and ℓ
            # have the mean squares 1 and 1/3
            c₁, c₂ = eachcol(big.(sol.potential.coefficients[:, :, n]))
            a, b, d = sum(abs2, c₁), sum(c₁ .* c₂) / sqrt(big(3)), sum(abs2, c₂) / 3
            r = sqrt((a - d)^2 / 4 + b^2)
            σ₁, σ₂ = sol.charge_singular_values[:, n]
            @test σ₁ ≈ sqrt((a + d) / 2 + r) rtol = 20 * eps(T)
            @test σ₂ ≈ sqrt((a + d) / 2 - r) atol = 20 * eps(T) * σ₁
            @test σ₁ >= σ₂ > 1e-3
        end
    end
    @test iszero(run_labels(x, v, zero(w), L, 3, 0.5, 2).charge_singular_values)
end

@testset "The window number" begin
    L, N, K = 4pi, 32, 5
    x, v, w = random_labels(20, L)
    ξ = [(i - 0.5) * 2pi / N for i in 1:N]
    for T in (Float64, Float32), h in (0.5, 4.0)

        beam = run_labels(ξ, zero(ξ), fill(2pi / N, N), 2pi, K, h, 1; T)
        @test beam.window_number[1] ≈ h^2 / pi^2 rtol = 100 * eps(T)
        # the potential of one label is concave at the label, so c₊ is zero
        one_label = run_labels([1.0], [0.0], [3.0], L, K, h / 10, 2; T)
        @test one_label.window_number[2] ≈ (h / 10)^2 * 6K / (L * pi^2) rtol = 100 * eps(T)
    end
    for T in (Float64, Float32), K in (1, 5), substeps in (1, 2), n in (1, 3)
        go(m) = run_labels(x, v, w, L, K, 0.7, m; T, substeps)
        sol, start = go(3), go(n - 1).labels
        reference = reference_window_number(sol.potential.coefficients[:, :, n],
            Float64.(positions(start)), Float64.(velocities(start)), w, K, L, 0.7; substeps)
        @test sol.window_number isa Vector{T}
        @test sol.window_number[n] ≈ reference rtol = 200 * eps(T)
    end
    # labels that meet in the middle of the window, so that G² is largest at a kick
    for T in (Float64, Float32), K in (1, 5)

        meeting = 1 .- 0.35 .* v
        sol = run_labels(meeting, v, w ./ 10, L, K, 0.7, 1; T)
        reference = reference_window_number(
            sol.potential.coefficients[:, :, 1], meeting, v, w ./ 10, K, L, 0.7)
        @test sol.window_number[1] ≈ reference rtol = 200 * eps(T)
    end
    # labels of weight zero do not count, wherever they are
    r = MersenneTwister(5)
    base = run_labels(x, v, w, L, K, 0.7, 3)
    more = run_labels([x; L .* rand(r, 200); 1.0], [v; randn(r, 200); 1e6],
        [w; zeros(201)], L, K, 0.7, 3)
    @test more.window_number ≈ base.window_number rtol = 16 * eps(Float64)
    @test iszero(run_labels(x, v, zero(w), L, 3, 0.5, 2).window_number)
    # h * k₁ overflows Float32 while h * √(2 / L) and the window number are finite
    small_period = run_labels(
        [0.0f0], [0.0f0], [1.0f-37], 1.5f-25, 1, 1.0f13, 1; T = Float32)
    @test isfinite(small_period.window_number[1])
    @test small_period.window_number[1] ≈
          Float32(big(1.0f13)^2 * 2 * big(1.0f-37) / (big(1.5f-25) * big(pi)^2)) rtol = 100 *
                                                                                        eps(Float32)
end

function _reset_and_kick!(W, X, V, V₀, c, s)
    copyto!(V, V₀)
    return VlasovMethods._flow_map_kick!(W.r, V, W.k, W.a, W.w, X, c, s)
end

@testset "Hot-path allocations" begin
    if Base.JLOptions().code_coverage == 0 && Base.JLOptions().check_bounds == 0 # skipped where a run forces --check-bounds=yes
        @test min_allocated(collect, 1:4) > 0
        x, v, w = random_labels(20, 4pi)
        for T in (Float64, Float32)
            modes = FourierModes(T(4pi), 3)
            X, V₀, V = T.(x), T.(v), T.(v)
            W = VlasovMethods._FlowMapWork(modes, T.(w))
            rule = VlasovMethods._particle_rule(T, 1)
            C = hcat(VlasovMethods._flow_map_loads(W, X), zero(W.r))
            c = copy(view(C, :, 1))
            @test min_allocated(_reset_and_kick!, W, X, V, V₀, c, T(0.25)) == 0
            @test min_allocated(
                VlasovMethods._flow_map_sweep!, W, rule, T(0.25), X, V₀, C) ==
                  0
        end
    end
end
