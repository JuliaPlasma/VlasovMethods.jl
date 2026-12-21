using SimpleSplines: Free, derivative
using StableRNGs: StableRNG
using Test
using VlasovMethods

@testset "Moment Projections" begin
    @testset "compute_f_densities and compute_df_densities are not defined" begin
        @test !isdefined(VlasovMethods, :compute_f_densities)
        @test !isdefined(VlasovMethods, :compute_df_densities)
    end

    @testset "moment projections on 1D SplineDistribution, $T" for T in (Float32, Float64)
        s = SplineDistribution(1, 1, 21, 4, (T(-6), T(6)), 0, Free())
        @test eltype(s) === T

        # Project an asymmetric smooth density so density, momentum, second moment, third
        # moment and derivative sums are all nonzero and well separated.
        g(v) = exp(-T(0.5) * (v - T(0.7))^2) + T(0.3) * exp(-T(0.5) * (v + T(1.2))^2)
        project_function(g, s)

        rng = StableRNG(20261220)
        # Draw in Float64 and round to T so both precisions sample the same stream.
        vp = T[T(-4) + T(8) * rand(rng) for _ in 1:100]
        @test eltype(vp) === T

        fvals = s.spline.(vp)
        f′ = derivative(s.spline)
        dfvals = f′.(vp)
        rtol = 16 * eps(T)

        d = VlasovMethods.projection_density(s, vp)
        m = VlasovMethods.projection_momentum(s, vp)
        m2 = VlasovMethods.projection_second_moment(s, vp)
        m3 = projection(v -> v^3, s, vp)
        df = projection(v -> one(v), s, vp; isDerivative = true)

        @test d isa T
        @test m isa T
        @test m2 isa T
        @test m3 isa T
        @test df isa T

        @test isapprox(d, sum(fvals); rtol)
        @test isapprox(m, sum(vp .* fvals); rtol)
        @test isapprox(m2, sum((vp .^ 2) .* fvals); rtol)
        @test isapprox(m3, sum((vp .^ 3) .* fvals); rtol)
        @test isapprox(df, sum(dfvals); rtol)

        # Forward `isDerivative = true` through the three named wrappers.
        dd = VlasovMethods.projection_density(s, vp; isDerivative = true)
        dm = VlasovMethods.projection_momentum(s, vp; isDerivative = true)
        dm2 = VlasovMethods.projection_second_moment(s, vp; isDerivative = true)
        @test dd isa T && isapprox(dd, sum(dfvals); rtol)
        @test dm isa T && isapprox(dm, sum(vp .* dfvals); rtol)
        @test dm2 isa T && isapprox(dm2, sum((vp .^ 2) .* dfvals); rtol)

        # Non-degeneracy checks: momentum differs from second moment, and derivative differs
        # from value, so the assertions catch swapped moments or an ignored `isDerivative`.
        @test !isapprox(m, m2; rtol = T(1e-2))
        @test !isapprox(d, df; rtol = T(1e-2))
    end
end
