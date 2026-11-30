import GeometricSolvers
using Test
using VlasovMethods

const VM = VlasovMethods
const GS = GeometricSolvers

@testset "a step budget gives each member of a Fallback an equal share that never falls" begin
    # a single method takes `max_iters - 1` outer iterations after the first evaluation
    @test [VM._member_iterations(GS.Picard(), n) for n in 1:6] == 0:5
    @test [VM._member_iterations(GS.Anderson(4), n) for n in 1:6] == 0:5

    two = GS.Fallback(GS.Anderson(4), GS.Picard(; damping = 0.5))
    three = GS.Fallback(GS.Picard(; damping = 0.5), GS.Anderson(3), GS.Broyden(4))
    @test [VM._member_iterations(two, n) for n in 1:8] == [0, 0, 1, 1, 2, 2, 3, 3]
    @test [VM._member_iterations(three, n) for n in 1:8] == [0, 0, 0, 1, 1, 1, 2, 2]

    for method in (GS.Fallback(GS.Anderson(4)), two, three,
        VM._LANDAU_DEFAULT_METHOD, VM._MLB_DEFAULT_METHOD)
        m = length(method.members)
        shares = [VM._member_iterations(method, n) for n in 1:200]
        # no member gets fewer iterations when the budget grows
        @test all(n -> shares[n + 1] ≥ shares[n], 1:199)
        # the members together take at most `max_iters - 1` outer iterations, and one more
        # iteration for each would exceed it
        @test all(n -> m * shares[n] ≤ n - 1 < m * (shares[n] + 1), 1:200)
    end

    # the shares of the default methods at the default budgets of the steps
    @test VM._member_iterations(VM._LANDAU_DEFAULT_METHOD, 100) == 49
    @test VM._member_iterations(VM._MLB_DEFAULT_METHOD, 1000) == 499
end

@testset "the methods that need a Jacobian" begin
    for method in (GS.Picard(), GS.Picard(; damping = 0.5), GS.Anderson(4), GS.Broyden(4),
        VM._LANDAU_DEFAULT_METHOD, VM._MLB_DEFAULT_METHOD)
        @test !VM._needs_jacobian(method)
    end
    for method in (GS.Newton(), GS.Newton(; linsolve = GS.GMRES()),
        GS.Fallback(GS.Anderson(4), GS.Newton()))
        @test VM._needs_jacobian(method)
    end
end
