# The result of a run of the flow-map method: the value of f, the window ends and the records.

using ParticleMethods: ParticleList
using Test
using VlasovMethods

include("../helpers/flow_map_reference.jl")

@testset "The value of f" begin
    # a formula on one period only
    f(x, v) = 0 <= x <= 4pi ? (2 + sin(x / 2 + 0.3)) * exp(-(v - 0.2)^2 / 2) : NaN
    for (T, tol) in ((Float64, 1e-11), (Float32, 5e-3)), substeps in (1, 2)

        x, v, w = random_labels(20, 4pi)
        x = x .+ 4pi .* (-10:9)
        modes = FourierModes(T(4pi), 3)
        sol = run!(FlowMapIntegrator(
            f, make_labels(x, v, w; T), modes, (1, 4), 0.3; substeps))
        value = sol.(4, positions(sol.labels), velocities(sol.labels))
        @test eltype(value) === T
        @test largest_difference(value, f.(mod.(x, 4pi), v)) < tol
        @test sol(4, 1.0, 0.5) ≈ sol(4, 1.0 + 4pi, 0.5) atol = tol
        @test sol(1, 1, 0.5) === T(f(T(1), T(0.5)))
        # the buffers of a run are in T, so its result does not show a rule in another type
        @test all(a -> eltype(a) === T, VlasovMethods._particle_rule(T, substeps))

        seen = Set{Type}()
        g(x, v) = (push!(seen, typeof(x), typeof(v)); one(x))
        run!(FlowMapIntegrator(g, make_labels(x, v, w; T), modes, (1, 4), 0.3; substeps))(4, 1.0, 0.5)
        @test seen == Set([T])
    end

    sol = run_nodes(Float64, 0.5; n = 4)
    half = run_nodes(Float64, 0.5; n = 2)
    xs, vs = 0.1:1.7:12, (-3:0.7:3)'
    @test sol.(1.0, xs, vs) == half.(1.0, xs, vs)
    @test largest_difference(sol.(1.0, xs, vs), sol.(2.0, xs, vs)) > 1e-2
    for bad in (NaN, Inf, -Inf)
        @test_throws r"^ArgumentError: FlowMapSolution: x and v are finite" sol(1.0, bad, 0.0)
        @test_throws r"^ArgumentError: FlowMapSolution: x and v are finite" sol(1.0, 0.0, bad)
    end
    # a finite point whose inverse map overflows: in a phase k₁ x, and in the last drift
    for T in (Float64, Float32), (L, h) in ((0.1, 0.5), (4pi, 1.2))

        short = run_labels([L / 9], [0.0], [1.0], L, 1, h, 1; T)
        @test_throws r"^ArgumentError: FlowMapSolution: the inverse map .* is not finite" short(
            h, 0.0, 0.9 * floatmax(T))
    end
end

@testset "The window ends" begin
    x, v, w = random_labels(20, 4pi)
    function go(tspan, h; T = Float64)
        return run!(FlowMapIntegrator(
            unit_density, make_labels(x, v, w; T), FourierModes(T(4pi), 2), tspan, h))
    end
    sol = go((0.0, 1.0), 0.3)
    @test sol.potential.times ≈ [0.0, 0.3, 0.6, 0.9] rtol = 1e-15
    @test sol.potential.tstep === 0.3
    @test state(sol.labels) == state(go((0.0, 0.9), 0.3).labels)
    @test_throws r"^ArgumentError: FlowMapSolution: .*window ends.*t = 1\.0 .*0\.0 \+ n \* 0\.3 for n = 0, …, 3" sol(
        1.0, 1.0, 0.0)
    @test sol(3 * 0.1 * 3, 1.0, 0.0) == 1.0
    for t in (0.15, 0.3 + 1e-9, -0.3, 1.2, 1e300, NaN, Inf, -Inf)
        @test_throws r"^ArgumentError: FlowMapSolution: .*window ends" sol(t, 1.0, 0.0)
    end
    # the two sides of 4 eps · max(|first|, |last|)
    last_time = sol.potential.times[end]
    @test sol(last_time + 3 * eps() * last_time, 1.0, 0.0) == 1.0
    @test_throws r"^ArgumentError: FlowMapSolution: .*window ends" sol(
        last_time + 6 * eps() * last_time, 1.0, 0.0)
    before = go((-1.0, 0.0), 0.25)
    @test before(3 * eps(), 1.0, 0.0) == 1.0
    @test_throws r"^ArgumentError: FlowMapSolution: .*window ends" before(
        6 * eps(), 1.0, 0.0)

    for tspan in ((0.0, 0.2), (2.0, 2.0)), T in (Float64, Float32)

        none = go(tspan, 0.3; T)
        @test none.potential.times == T[tspan[1]]
        @test length(none.energy) == length(none.momentum) == 1
        @test isempty(none.residual) && isempty(none.iterations)
        @test isempty(none.singular_value) && isempty(none.converged)
        @test isempty(none.window_number) && size(none.charge_singular_values) == (2, 0)
        @test size(none.potential.coefficients) == (4, 2, 0)
        @test state(none.labels) == T[x; v]
        @test none(tspan[1], 1.0, 0.0) === one(T)
    end

    for T in (Float64, Float32)
        late = go((1000, 1003), 0.1; T)
        @test length(late.residual) == 30
        @test all(==(1), [late(1000 + n / 10, 1.0, 0.0) for n in 0:30])
        @test_throws r"^ArgumentError: FlowMapSolution: .*window ends" late(
            1000.05, 1.0, 0.0)
    end
end

@testset "The records" begin
    L, K = 4pi, 3
    x, v, w = random_labels(20, L)
    modes = FourierModes(L, K)
    mine = make_labels(x, v, w)
    method = FlowMapIntegrator(unit_density, mine, modes, (0.0, 1.5), 0.3; substeps = 2)
    sol = run!(method)
    @test sol isa FlowMapSolution
    @test sol.potential isa SpaceTimePotential
    @test sol.f0 === unit_density
    @test sol.substeps == 2
    @test length(sol.residual) == length(sol.iterations) == 5
    @test length(sol.singular_value) == length(sol.converged) == 5
    @test length(sol.window_number) == 5 && size(sol.charge_singular_values) == (2, 5)
    @test length(sol.energy) == length(sol.momentum) == length(sol.potential.times) == 6
    @test size(sol.potential.coefficients) == (2K, 2, 5)
    @test sol.energy[1] ≈ reference_energy(x, v, w, L, K) rtol = 1e-13
    @test sol.momentum[1] ≈ sum(w .* v) rtol = 1e-13
    @test sol.energy[3] ≈ run_labels(x, v, w, L, K, 0.3, 2; substeps = 2).energy[end] rtol = 1e-14
    @test state(sol.initial_labels) == [x; v]
    @test state(sol.labels) != [x; v]
    @test vec(sol.labels.particles.w) == vec(sol.initial_labels.particles.w) == w
    @test state(mine) == [x; v] && vec(mine.particles.w) == w

    again = run!(method)
    @test state(again.labels) == state(sol.labels)
    @test again.potential.coefficients == sol.potential.coefficients

    # no memory is shared
    sol.labels.particles.x .= 0
    sol.labels.particles.w .= 7
    @test state(sol.initial_labels) == [x; v]
    @test vec(sol.initial_labels.particles.w) == w
    sol.initial_labels.particles.x .= 0
    sol.initial_labels.particles.v .= 0
    sol.initial_labels.particles.w .= 1
    third = run!(method)
    @test third.potential.coefficients == again.potential.coefficients
    @test state(third.labels) == state(again.labels)

    # the weights as a variable of the list
    list = ParticleList(permutedims([x v w]); variables = (x = 1:1, v = 2:2, w = 3:3))
    other = run!(FlowMapIntegrator(unit_density, ParticleDistribution(1, 1, list), modes,
        (0.0, 1.5), 0.3; substeps = 2))
    @test other.potential.coefficients == again.potential.coefficients

    # weights of another element type become weights in T, in their own shape, as a parameter of
    # each particle and as one of the list
    for (T, weights) in ((Float32, permutedims(w)), (Float32, permutedims(1:20)),
            (Float64, permutedims(1:20)), (Float32, w), (Float64, Float32.(w))),
        kind in (:particle_parameters, :parameters)

        go(w) = run!(FlowMapIntegrator(unit_density,
            ParticleDistribution(1, 1,
                ParticleList(T.(permutedims([x v])); variables = (x = 1:1, v = 2:2),
                    (kind => (; w, tag = 1:20),)...)),
            FourierModes(T(L), K), (0, 0.6), 0.3))
        given = copy(weights)
        r = go(given)
        for labels in (r.initial_labels, r.labels)
            @test eltype(labels.particles.w) === T
            @test labels.particles.w == T.(weights)
            @test labels.particles.tag == 1:20
        end
        @test r.potential.coefficients == go(T.(weights)).potential.coefficients
        @test typeof(given) === typeof(copy(weights)) && given == weights
    end

    for (T, S) in ((Float64, Float32), (Float32, Float64))
        go(list) = run!(@inferred(FlowMapIntegrator(unit_density,
            ParticleDistribution(1, 1, list), FourierModes(T(L), K), (0, 0.6), 0.3)))
        rows = T.(permutedims([x v w]))
        names = (:x, :v, :w)
        # each of x, v and w as a parameter: a range of integers, and a matrix in the other
        # precision, against the run with all three as variables
        for (i, name) in enumerate(names), kind in (:particle_parameters, :parameters),
            a in (1:20, permutedims(S.(range(0.1, 2, 20))))
            others = setdiff(1:3, i)
            given = copy(a)
            r = go(ParticleList(rows[others, :];
                variables = NamedTuple{names[others]}((1:1, 2:2)),
                (kind => NamedTuple{(name, :tag)}((given, 1:20)),)...))
            full = copy(rows)
            full[i, :] .= vec(a)
            expected = go(ParticleList(full; variables = (x = 1:1, v = 2:2, w = 3:3)))
            for (labels, reference) in ((r.initial_labels, expected.initial_labels),
                (r.labels, expected.labels))
                for n in names
                    entry = getproperty(labels.particles, n)
                    @test eltype(entry) === T
                    @test vec(entry) == vec(getproperty(reference.particles, n))
                end
                @test size(getproperty(labels.particles, name)) == size(a)
                @test labels.particles.tag == 1:20
            end
            @test typeof(given) === typeof(copy(a)) && given == a
        end
        # one array as both x and v
        a = collect(T, range(0.1, 2, 20))
        shared, separate = map((a, copy(a))) do b
            go(ParticleList(rows[3:3, :]; variables = (w = 1:1,),
                particle_parameters = (x = a, v = b)))
        end
        @test state(shared.labels) == state(separate.labels)
        @test state(shared.labels) != [a; a]
        @test a == collect(T, range(0.1, 2, 20))
        # a list that cannot be written
        fixed = reshape(range(T(0.1), T(6), 60), 3, 20)
        readonly, written = map((fixed, Matrix(fixed))) do z
            go(ParticleList(z; variables = (x = 1:1, v = 2:2, w = 3:3)))
        end
        @test state(readonly.labels) == state(written.labels)
        @test readonly.labels.particles.w == written.labels.particles.w
    end

    # the method has a copy of the other parameters too
    tag = collect(1:20)
    list = ParticleList(permutedims([x v w]); variables = (x = 1:1, v = 2:2, w = 3:3),
        parameters = (; tag))
    method = @inferred FlowMapIntegrator(
        unit_density, ParticleDistribution(1, 1, list), modes, (0.0, 1.5), 0.3)
    tag .= 0
    @test method.labels.particles.tag == 1:20
end

@testset "Two precisions" begin
    d, s = run_nodes(Float64, 0.25; n = 40), run_nodes(Float32, 0.25; n = 40)
    @test largest_difference(s.potential.coefficients, d.potential.coefficients) <
          1e-4 * maximum(abs, d.potential.coefficients)
    @test eltype(s.labels) === eltype(s.initial_labels) === Float32
    for a in (s.potential.coefficients, s.potential.times, s.energy, s.momentum, s.residual,
        s.singular_value)
        @test eltype(a) === Float32
    end
    @test s.potential.tstep === 0.25f0
    @test s.potential.modes.L === Float32(4pi)
    for (r, T) in ((d, Float64), (s, Float32))
        @test all(r.converged)
        @test maximum(r.residual) < 20eps(T)
        @test maximum(r.iterations) < 30
        @test 0.9 < minimum(r.singular_value) <= 1
        # Σ w |v| is about 10
        @test largest_difference(r.momentum, r.momentum[1]) < 1000 * eps(T)
        @test largest_difference(r.energy ./ r.energy[1], 1) < 1e-4
    end

    # The sums of the energy and the momentum over many labels, against BigFloat. The density does
    # not depend on x, so the energy of the field is round-off squared.
    drift(x, v) = exp(-(v - 1)^2 / 2) / sqrt(2 * oftype(v, pi))
    for T in (Float64, Float32), nv in (1, 4096)

        modes = FourierModes(T(4pi), 1)
        labels = flow_map_labels(drift, modes, (-5, 7), 3, nv)
        start = run!(FlowMapIntegrator(drift, labels, modes, (0, 0), 0.25))
        w, v = big.(vec(labels.particles.w)), big.(velocities(labels))
        @test start.energy[1]≈sum(w .* v .^ 2) / 2 rtol=5 * eps(T)
        @test start.momentum[1] ≈ sum(w .* v) rtol = 5 * eps(T)
        @test eltype(start.energy) === eltype(start.momentum) === T
    end
end
