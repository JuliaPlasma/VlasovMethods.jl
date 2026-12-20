using VlasovMethods
using LinearAlgebra
using Random
using Test

const VM = VlasovMethods

@testset "SplineDistribution construction" begin
    # 1-D velocity space, cubic (order 4) as both manuscripts specify, on [-10, 10]
    sd = SplineDistribution(1, 1, 41, 4, (-10.0, 10.0), 0, Free())
    @test ndims(sd) == 1
    @test length(sd) == 40 + 3               # n + p = 40 cells + degree 3
    @test polynomial_reproduction(sd.basis) == 3
    @test eltype(sd) == Float64

    # the boundary conditions that break conservation report it
    @test polynomial_reproduction(
        SplineDistribution(1, 1, 41, 4, (-10.0, 10.0), 0, Periodic()).basis) == 0
    @test polynomial_reproduction(
        SplineDistribution(1, 1, 41, 4, (-10.0, 10.0), 0, Dirichlet()).basis) == -1

    # the capitalised symbols the drivers in `scripts/` pass select these spaces
    @test polynomial_reproduction(
        SplineDistribution(1, 1, 21, 3, (-5.0, 5.0), 0, :nothing).basis) == 2
    @test polynomial_reproduction(
        SplineDistribution(1, 1, 21, 3, (-5.0, 5.0), 0, :Dirichlet).basis) == -1
    @test polynomial_reproduction(
        SplineDistribution(1, 1, 21, 3, (-5.0, 5.0), 0, :Periodic).basis) == 0
    # ...and a typo is an error rather than a silent fall-through to the clamped basis
    @test_throws ArgumentError SplineDistribution(1, 1, 21, 3, (-5.0, 5.0), 0, :Perodic)
    # `:Natural` is not one of them: `Natural()` is a distinct boundary condition, and a
    # symbol that silently selected `Free()` instead would be the wrong spline space.
    @test_throws ArgumentError SplineDistribution(1, 1, 21, 3, (-5.0, 5.0), 0, :Natural)
    @test polynomial_reproduction(
        SplineDistribution(1, 1, 21, 3, (-5.0, 5.0), 0, Natural()).basis) !=
          polynomial_reproduction(
        SplineDistribution(1, 1, 21, 3, (-5.0, 5.0), 0, Free()).basis)

    # `domain` is anything with a `first` and a `last`, and all three forms agree
    @test length(SplineDistribution(1, 1, 41, 4, (-10.0, 10.0))) ==
          length(SplineDistribution(1, 1, 41, 4, [-10.0, 10.0])) ==
          length(SplineDistribution(1, 1, 41, 4, -10.0:20.0:10.0))

    # oversized end cells
    sb = SplineDistribution(1, 1, 21, 4, (-5.0, 5.0), 3.0, Free())
    @test VM.domain(sb.basis) == (-8.0 .. 8.0)
    @test ncells(sb.basis) == 22            # 20 interior + one at each end

    # 2-D velocity space: a tensor product
    s2 = SplineDistribution(1, 2, 11, 3, (-4.0, 4.0), 0, Free())
    @test ndims(s2) == 2
    @test size(s2) == (12, 12)
    @test length(s2) == 144
    @test s2.basis isa TensorProductBasis
    @test polynomial_reproduction(s2.basis) == 2

    # there is no lumped-mass flag: a trailing boolean is not a valid argument
    @test_throws MethodError SplineDistribution(1, 1, 21, 3, (-5.0, 5.0), 0, Free(), false)
end

# The coefficients take the floating-point type of the mesh: the domain's for a uniform mesh,
# promoted with `length_big_cell` for the mesh with oversized end cells, and Float64 for an
# integer domain, which SimpleSplines floats.
@testset "SplineDistribution coefficients in the mesh type, $vdim, $domain, $(repr(lbc))" for vdim in (
        1, 2),
    (domain, lbc, T) in (((-5.0f0, 5.0f0), 0, Float32), ((-5.0, 5.0), 0, Float64),
        ((-5, 5), 0, Float64), ((-5.0f0, 5.0f0), 1.0, Float64),
        ((-5.0f0, 5.0f0), 1.0f0, Float32), ((-5.0f0, 5.0), 0, Float64))

    sd = SplineDistribution(1, vdim, 9, 4, domain, lbc)
    @test eltype(sd) == T
    @test eltype(sd.coefficients) == T
    @test eltype(sd.basis) == T
    @test ndims(sd.coefficients) == vdim
    @test iszero(sd.coefficients)
end

@testset "particle projection reproduces moments" begin
    npart = 20000
    Random.seed!(0xC0FFEE)

    pd = ParticleDistribution(1, 1, npart)
    pd.particles.v[1, :] .= randn(npart)
    pd.particles.x[1, :] .= rand(npart)
    pd.particles.w[1, :] .= 1 / npart

    sd = SplineDistribution(1, 1, 41, 4, (-10.0, 10.0), 0, Free())
    v = pd.particles.v[1, :]
    fs = projection(v, pd, sd)

    q = sd.quadrature
    w = quadrature_weights(q)

    # ∫ f_s dv, ∫ v f_s dv, ∫ v² f_s dv against the particle moments. This is the property
    # that makes the schemes conserve: 1, v, v² are in the span of a clamped cubic basis, so
    # the L² projection reproduces all three exactly (up to quadrature).
    x = quadrature_nodes(q)
    fvals = fs.(x)
    m0 = sum(w .* fvals)
    m1 = sum(w .* x .* fvals)
    m2 = sum(w .* x .^ 2 .* fvals)

    p0 = sum(pd.particles.w[1, :])
    p1 = sum(pd.particles.w[1, :] .* v)
    p2 = sum(pd.particles.w[1, :] .* v .^ 2)

    @test isapprox(m0, p0; rtol = 1e-10)
    @test isapprox(m1, p1; atol = 1e-10)
    @test isapprox(m2, p2; rtol = 1e-10)

    # A Dirichlet basis cannot represent the constants at all, so the mass is *not* an
    # invariant of the projection. How large the error is depends on how much of the
    # distribution reaches the boundary: for a unit normal on [-10,10] it is only ~1e-8,
    # because f is already negligible where the constraint bites. The loss is structural
    # rather than proportional, so a fair demonstration needs support that reaches the edge.
    npu = 20000
    pu = ParticleDistribution(1, 1, npu)
    pu.particles.v[1, :] .= range(-4.9, 4.9; length = npu)     # fills the domain
    pu.particles.w[1, :] .= 1 / npu
    vu = pu.particles.v[1, :]

    for (bc, tol) in ((Free(), 1e-10), (Dirichlet(), nothing))
        s = SplineDistribution(1, 1, 41, 4, (-5.0, 5.0), 0, bc)
        f = projection(vu, pu, s)
        qq = s.quadrature
        m = sum(quadrature_weights(qq) .* f.(quadrature_nodes(qq)))
        if tol === nothing
            # the Dirichlet projection loses a per-cent-level fraction of the mass here
            @test abs(m - 1) > 1e-3
        else
            @test isapprox(m, 1; rtol = tol)
        end
    end
end

@testset "particles outside the domain are an error" begin
    npart = 100
    pd = ParticleDistribution(1, 1, npart)
    pd.particles.v[1, :] .= range(-1, 1; length = npart)
    pd.particles.v[1, 1] = 50.0                       # outside
    pd.particles.w[1, :] .= 1 / npart

    sd = SplineDistribution(1, 1, 21, 4, (-5.0, 5.0), 0, Free())
    @test_throws DomainError projection(pd.particles.v[1, :], pd, sd)
end

@testset "deposition does not allocate per particle" begin
    # `_deposit!` is the innermost loop of every step. Its cost must be independent of the
    # particle count: the arrays it writes into are allocated once per `projection`, and
    # nothing inside the particle loop is. A closure that assigns to a captured variable
    # boxes it and reintroduces one allocation per particle, which is invisible to every
    # other test here -- the results stay correct, only the run time changes.
    #
    # Asserted only under `--check-bounds=auto`. `Pkg.test()` defaults to `=yes`, which
    # inflates allocation counts and would make any ceiling here meaningless.
    if Base.JLOptions().check_bounds == 0
        sd2 = SplineDistribution(1, 2, 11, 4, (-6.0, 6.0), 0, Free())
        for np in (500, 4000)
            Random.seed!(0x0DEB0512)
            pd2 = ParticleDistribution(1, 2, np)
            pd2.particles.v .= randn(2, np)
            pd2.particles.w[1, :] .= 1 / np

            projection(pd2.particles.v, pd2, sd2)             # compile and warm up
            a = @allocated projection(pd2.particles.v, pd2, sd2)
            # A generous ceiling: the fixed cost is a few kB, while one box per particle is
            # ~2.3 kB *each*. Bounding by a constant rather than per-particle is the point.
            @test a < 50_000
        end

        # the 1-D method has always been box-free; assert both so a regression in either shows
        sd1 = SplineDistribution(1, 1, 21, 4, (-6.0, 6.0), 0, Free())
        Random.seed!(0x0DEB0512)
        pd1 = ParticleDistribution(1, 1, 4000)
        pd1.particles.v[1, :] .= randn(4000)
        pd1.particles.w[1, :] .= 1 / 4000
        v1 = pd1.particles.v[1, :]
        projection(v1, pd1, sd1)
        @test (@allocated projection(v1, pd1, sd1)) < 50_000
    end
end

@testset "project a function and a Maxwellian" begin
    # A smooth function converges at the order of the basis. Checked by refinement rather
    # than against a fixed tolerance: a wrong projection would not converge at all.
    g = v -> exp(-v^2 / 2) / sqrt(2π)
    pts = collect(range(-3, 3; length = 13))
    # h = 0.8, 0.4, 0.2 on a distribution of unit width: coarser than this is not yet in the
    # asymptotic regime and the measured ratio means nothing.
    errs = Float64[]
    for nk in (21, 41, 81)
        s = SplineDistribution(1, 1, nk, 4, (-8.0, 8.0), 0, Free())
        project_function(g, s)
        push!(errs, maximum(abs(s.spline(v) - g(v)) for v in pts))
    end
    @test errs[1] > errs[2] > errs[3]
    @test errs[1] / errs[2] > 6          # cubic: fourth order
    @test errs[2] / errs[3] > 6

    # exact for polynomials up to the degree — the conservation predicate, and the one place a
    # fixed tolerance is right, because the answer really is exact
    sp = SplineDistribution(1, 1, 21, 4, (-3.0, 3.0), 0, Free())
    project_function(v -> 1 + 2v - 0.5v^2, sp)
    for v in (-2.0, 0.0, 1.5)
        @test isapprox(sp.spline(v), 1 + 2v - 0.5v^2; atol = 1e-9)
    end

    # 2-D Maxwellian
    G = v -> exp(-(v[1]^2 + v[2]^2) / 2) / (2π)
    p2 = [(1.0, -0.5), (0.0, 0.0), (2.0, 2.0), (-1.5, 0.7)]
    e2 = Float64[]
    for nk in (11, 21, 41)
        s2 = SplineDistribution(1, 2, nk, 4, (-6.0, 6.0), 0, Free())
        project_Maxwellian(s2)
        push!(e2, maximum(abs(s2.spline(v) - G(v)) for v in p2))
    end
    @test e2[1] > e2[2] > e2[3]
    @test e2[1] / e2[2] > 6
    @test e2[2] / e2[3] > 6
    @test e2[3] < 1e-4

    # ...and for VD == 1, where the normalisation is 1/sqrt(2π) rather than 1/(2π): it is
    # dimension-dependent, so one method covering both dimensions has to get this right.
    s1 = SplineDistribution(1, 1, 41, 4, (-6.0, 6.0), 0, Free())
    project_Maxwellian(s1)
    @test isapprox(s1.spline(0.0), 1 / sqrt(2π); atol = 1e-4)
    q1 = s1.quadrature
    @test isapprox(sum(quadrature_weights(q1) .* s1.spline.(quadrature_nodes(q1))), 1;
        atol = 1e-6)
end

@testset "conservative Lenard-Bernstein coefficients" begin
    npart = 5000
    Random.seed!(0xBEEF)

    pd = ParticleDistribution(1, 1, npart)
    pd.particles.v[1, :] .= randn(npart)
    pd.particles.w[1, :] .= 1 / npart

    sd = SplineDistribution(1, 1, 31, 4, (-8.0, 8.0), 0, Free())
    v = pd.particles.v[1, :]
    projection(v, pd, sd)

    A1, A2 = VM.compute_coefficients(sd, pd, v)
    @test isfinite(A1) && isfinite(A2)

    # The whole point: with these coefficients the right-hand side annihilates
    # Σ w v̇ (momentum) and Σ w v v̇ (energy).
    fs = sd.spline
    dfs = derivative(fs)
    ν = 1.0
    v̇ = @. -ν * (dfs(v) / fs(v) + A1 + A2 * v)
    w = pd.particles.w[1, :]

    scale = maximum(abs, v̇)
    @test abs(sum(w .* v̇)) < 1e-12 * scale
    @test abs(sum(w .* v .* v̇)) < 1e-11 * scale

    # ...and with NON-uniform weights too. This is what the missing w_α broke: the old code
    # annihilated Σ v̇ rather than Σ w v̇.
    pd2 = ParticleDistribution(1, 1, npart)
    pd2.particles.v[1, :] .= v
    pd2.particles.w[1, :] .= (1 .+ rand(npart)) ./ npart
    sd2 = SplineDistribution(1, 1, 31, 4, (-8.0, 8.0), 0, Free())
    projection(v, pd2, sd2)
    B1, B2 = VM.compute_coefficients(sd2, pd2, v)
    fs2 = sd2.spline
    dfs2 = derivative(fs2)
    v̇2 = @. -ν * (dfs2(v) / fs2(v) + B1 + B2 * v)
    w2 = pd2.particles.w[1, :]
    scale2 = maximum(abs, v̇2)
    @test abs(sum(w2 .* v̇2)) < 1e-12 * scale2
    @test abs(sum(w2 .* v .* v̇2)) < 1e-11 * scale2
end

@testset "entropy" begin
    npart = 5000
    Random.seed!(0x1234)
    pd = ParticleDistribution(1, 1, npart)
    pd.particles.v[1, :] .= randn(npart)
    pd.particles.w[1, :] .= 1 / npart

    sd = SplineDistribution(1, 1, 25, 4, (-6.0, 6.0), 0, Free())
    project_function(v -> exp(-v^2 / 2) / sqrt(2π), sd)

    ent = CollisionEntropy(sd)
    S = ent()
    # ∫ f log f for a unit normal is -½(1 + log 2π) ≈ -1.4189
    @test isapprox(S, -0.5 * (1 + log(2π)); atol = 1e-6)
end

# The entropy ∫ f_s log|f_s| of `eq:disc_entropy`, on projections that undershoot below zero at
# a quadrature node, against the quadrature sum written out over the same nodes and weights.
@testset "entropy of a sign-changing projection" begin
    sd1 = SplineDistribution(1, 1, 9, 3, (-4.0, 4.0), 0, Free())
    project_function(v -> exp(-4v^2), sd1)
    x = quadrature_nodes(sd1.quadrature)
    w = quadrature_weights(sd1.quadrature)
    f1 = [sd1.spline(xr) for xr in x]
    @test minimum(f1) < 0
    S1 = sum(w[r] * f1[r] * log(abs(f1[r])) for r in eachindex(x))
    @test isfinite(CollisionEntropy(sd1)())
    @test isapprox(CollisionEntropy(sd1)(), S1; rtol = 1e-12)

    sd2 = SplineDistribution(1, 2, 7, 3, (-4.0, 4.0), 0, Free())
    project_function(v -> exp(-(v[1]^2 + v[2]^2) / 2) / (2π), sd2)
    X = quadrature_nodes(sd2.quadrature)
    W = quadrature_weights(sd2.quadrature)
    f2 = [sd2.spline((a, b)) for a in X[1], b in X[2]]
    @test minimum(f2) < 0
    S2 = sum(W[1][i] * W[2][j] * f2[i, j] * log(abs(f2[i, j]))
    for i in eachindex(X[1]), j in eachindex(X[2]))
    @test isfinite(CollisionEntropy(sd2)())
    @test isapprox(CollisionEntropy(sd2)(), S2; rtol = 1e-12)
end

# The entropy against the sum over the nodes of the point evaluation `fs(p)`, to 8 eps(T) times
# the sum of the absolute values of its terms, in one and two velocity dimensions.
@testset "the entropy is the sum of the point evaluations, $T" for T in (Float32, Float64)
    sd1 = SplineDistribution(1, 1, 9, 3, (T(-4), T(4)), 0, Free())
    project_function(v -> exp(-4v^2), sd1)
    x = quadrature_nodes(sd1.quadrature)
    w = quadrature_weights(sd1.quadrature)
    terms1 = [w[r] * sd1.spline(x[r]) * log(abs(sd1.spline(x[r]))) for r in eachindex(x)]
    S1 = CollisionEntropy(sd1)()
    @test S1 isa T
    @test abs(S1 - foldl(+, terms1)) ≤ 8 * eps(T) * sum(abs, terms1)

    sd2 = SplineDistribution(1, 2, 7, 3, (T(-4), T(4)), 0, Free())
    project_function(v -> exp(-(v[1]^2 + 2v[2]^2) / 2) / (2π) + v[1] / 50, sd2)
    X = quadrature_nodes(sd2.quadrature)
    W = quadrature_weights(sd2.quadrature)
    terms2 = [W[1][i] * W[2][j] * sd2.spline((X[1][i], X[2][j])) *
              log(abs(sd2.spline((X[1][i], X[2][j]))))
              for i in eachindex(X[1]), j in eachindex(X[2])]
    S2 = CollisionEntropy(sd2)()
    @test S2 isa T
    @test abs(S2 - foldl(+, terms2)) ≤ 8 * eps(T) * sum(abs, terms2)
end

# S_h as the loop `S += w * f * log|f|` over the point evaluations `f = sd.spline(v)` at the
# nodes, from `zero(eltype(sd))`: the entropy that `CollisionEntropy` evaluates in buffers.
function entropy_by_points(sd::SplineDistribution{<:Any, <:Any, 1})
    x = quadrature_nodes(sd.quadrature)
    w = quadrature_weights(sd.quadrature)
    S = zero(eltype(sd))
    for r in eachindex(x)
        f = sd.spline(x[r])
        S += w[r] * f * log(abs(f))
    end
    return S
end
function entropy_by_points(sd::SplineDistribution{<:Any, <:Any, 2})
    X = quadrature_nodes(sd.quadrature)
    W = quadrature_weights(sd.quadrature)
    S = zero(eltype(sd))
    for j in eachindex(X[2]), i in eachindex(X[1])

        f = sd.spline((X[1][i], X[2][j]))
        S += W[1][i] * W[2][j] * f * log(abs(f))
    end
    return S
end

# A quadratic spline on 4 cells of [a, b] per axis, with the basis in `BT` and the coefficients,
# all different and positive, in `CT`; built by the inner constructor, which takes the three
# element types as they are.
function mixed_distribution(VD, BT, CT, a, b)
    axis = BSplineBasis(UniformMesh(4, BT(a) .. BT(b)), 2, Free())
    n = nbasis(axis)
    if VD == 1
        return SplineDistribution{1, 1}(
            axis, VM.SplineQuadrature(axis), CT.(1 .+ 0.1 .* (1:n)))
    end
    B = TensorProductBasis((axis, axis))
    c = CT[1 + 0.1 * i + 0.03 * j for i in 1:n, j in 1:n]
    return SplineDistribution{1, 2}(B, VM.TensorProductQuadrature(B), c)
end

function same_value(S, ref)
    isbitstype(typeof(ref)) ? S === ref : (typeof(S) === typeof(ref) && S == ref)
end

# A basis and coefficients of different element types: the entropy evaluates each node in the
# type of the point evaluation, and equals the sum of the point evaluations to the last bit, also
# where a node rounded to the coefficients' type would fall outside the basis ([1e8 + 1, 1e8 + 2]
# with `Float32` coefficients). `BigFloat` coefficients evaluate the `Float64` node unchanged, and
# `Float64` coefficients on a `Float32` basis sum in `Float32`, as the point evaluation does. The
# distributions of one element type are the controls.
@testset "the entropy of mixed precisions is the sum of the point evaluations, $VD, $BT, $CT, $dom" for VD in (
        1, 2),
    (BT, CT, doms) in ((Float64, Float32, ((-5, 5), (1e4, 1e4 + 1), (1e8 + 1, 1e8 + 2))),
        (Float64, BigFloat, ((-5, 5), (1e8 + 1, 1e8 + 2))),
        (Float32, Float64, ((-5, 5),)), (Float32, Float32, ((-5, 5),)),
        (Float64, Float64, ((-5, 5),))),
    dom in doms
    sd = mixed_distribution(VD, BT, CT, dom...)
    ref = entropy_by_points(sd)
    @test same_value(CollisionEntropy(sd)(), ref)
    # Buffers of a cache serve the sum where they, the nodes and the coefficients have one
    # element type, and are replaced otherwise.
    for VT in (Float32, Float64)
        bufs = VM._local_buffers(sd.basis, VT)
        @test same_value(VM._collision_entropy!(bufs, CollisionEntropy(sd)), ref)
    end
end

# On a `Dirichlet` or `Neumann` basis the block of an end cell reaches past the basis; the
# entropy skips those terms, as the point evaluation does.
@testset "the entropy on a $bc basis is the sum of the point evaluations, $T" for bc in (
        Dirichlet(), Neumann()),
    T in (Float32, Float64)

    axis = BSplineBasis(UniformMesh(4, T(-5) .. T(5)), 3, bc)
    n = nbasis(axis)
    sd = SplineDistribution{1, 1}(axis, VM.SplineQuadrature(axis), T.(1 .+ 0.1 .* (1:n)))
    S = CollisionEntropy(sd)()
    @test S isa T
    @test S === entropy_by_points(sd)
end

# log|f_s| is -Inf at a zero of f_s and undefined at a non-finite value, so the entropy and the
# vector 𝕃 of `compute_J!` refuse both.
@testset "a zero projection throws" begin
    sd1 = SplineDistribution(1, 1, 9, 3, (-4.0, 4.0), 0, Free())
    sd1.coefficients .= 0
    @test_throws DomainError CollisionEntropy(sd1)()

    pd = ParticleDistribution(1, 2, 4)
    sd2 = SplineDistribution(1, 2, 7, 3, (-4.0, 4.0), 0, Free())
    landau = Landau(pd, CollisionEntropy(sd2))
    sd2.coefficients .= 0
    @test_throws DomainError CollisionEntropy(sd2)()
    @test_throws DomainError VM.compute_J!(zeros(length(sd2)), sd2, landau)
end

@testset "a non-finite projection throws" begin
    pd = ParticleDistribution(1, 2, 4)
    sd2 = SplineDistribution(1, 2, 7, 3, (-4.0, 4.0), 0, Free())
    landau = Landau(pd, CollisionEntropy(sd2))
    sd1 = SplineDistribution(1, 1, 9, 3, (-4.0, 4.0), 0, Free())
    for bad in (NaN, Inf)
        sd1.coefficients .= 1
        sd1.coefficients[3] = bad
        @test_throws DomainError CollisionEntropy(sd1)()

        sd2.coefficients .= 1
        sd2.coefficients[3, 4] = bad
        @test_throws DomainError CollisionEntropy(sd2)()
        @test_throws DomainError VM.compute_J!(zeros(length(sd2)), sd2, landau)
    end
end

# The particles and the basis of the testset "Landau: K, J and L assemble": 400 normal particles
# of seed 0xABBA, 7 knots of order 3 on [-4, 4]².
function landau_fixture()
    npart = 400
    Random.seed!(0xABBA)
    pd = ParticleDistribution(1, 2, npart)
    pd.particles.v .= randn(2, npart)
    pd.particles.w[1, :] .= 1 / npart
    sd = SplineDistribution(1, 2, 7, 3, (-4.0, 4.0), 0, Free())
    return pd, sd, Landau(pd, CollisionEntropy(sd))
end

# ∂S_h/∂v_{c,α} = Σ_k K_c[k, α] J_k: the gradient of the entropy ∫ f_s log|f_s| of the projected
# particles, with J from `compute_J!`, against a central difference of `CollisionEntropy`.
@testset "Landau gradient on a sign-changing projection" begin
    pd, sd, landau = landau_fixture()
    npart = size(pd.particles.v, 2)
    M = length(sd)
    v = copy(pd.particles.v)
    projection(v, pd, sd)

    # f_s changes sign at the nodes, and no node value is close enough to zero for the
    # difference step to cross the singularity of log|f_s|
    X = quadrature_nodes(sd.quadrature)
    fnodes = [sd.spline((a, b)) for a in X[1], b in X[2]]
    @test minimum(fnodes) < 0
    @test minimum(abs, fnodes) > 1e-8

    K1 = zeros(M, npart)
    K2 = zeros(M, npart)
    VM.compute_K!(K1, K2, v, sd, landau)
    J = zeros(M)
    VM.compute_J!(J, sd, landau)
    grad = (K1' * J, K2' * J)

    entropy_at(u) = (projection(u, pd, sd); CollisionEntropy(sd)())
    h = 1e-6
    particles = 1:40:npart
    exact = [grad[c][α] for c in 1:2, α in particles]
    central = similar(exact)
    for (j, α) in enumerate(particles), c in 1:2

        vp = copy(v)
        vm = copy(v)
        vp[c, α] += h
        vm[c, α] -= h
        central[c, j] = (entropy_at(vp) - entropy_at(vm)) / 2h
    end
    @test maximum(abs, central - exact) ≤ 1e-5 * maximum(abs, exact)
end

# The Landau manuscript's appendix bracket with the mobility M(f) = |f|
# (`eq:landau_bracket_modified`): 𝕃 is symmetric, positive semi-definite and annihilates the
# constants on a projection that changes sign. The control is the defining double sum with the
# signed weights W_a f_s(v_a), which has a negative eigenvalue on the same projection.
@testset "𝕃 is positive semi-definite on a sign-changing projection" begin
    _, sd, landau = landau_fixture()
    M = length(sd)
    project_function(v -> exp(-(v[1]^2 + v[2]^2) / 2) / (2π), sd)

    X = quadrature_nodes(sd.quadrature)
    W = quadrature_weights(sd.quadrature)
    Q1, Q2 = length(X[1]), length(X[2])
    pts = [VM.SVector(X[1][a1], X[2][a2]) for a2 in 1:Q2 for a1 in 1:Q1]
    signed = [W[1][a1] * W[2][a2] * sd.spline((X[1][a1], X[2][a2]))
              for a2 in 1:Q2 for a1 in 1:Q1]
    @test minimum(signed) < 0

    L = zeros(M, M)
    VM.compute_L!(L, sd, landau)
    scale = maximum(abs, L)
    @test maximum(abs, L - L') ≤ 1e-10 * scale
    @test maximum(abs, L * ones(M)) ≤ 1e-10 * scale
    @test minimum(eigvals(Symmetric(L))) ≥ -1e-12 * scale

    # The control: L_ij = ½ Σ_ab s_a s_b Σ_cd (∂_c φ_i(v_a) − ∂_c φ_i(v_b)) U^cd(v_a, v_b)
    # (∂_d φ_j(v_a) − ∂_d φ_j(v_b)), with s_a = W_a f_s(v_a). With P^cd_ab = s_a s_b U^cd_ab,
    # symmetric in a and b, the sum over a and b is D^c (diag(P^cd 1) − P^cd) (D^d)ᵀ.
    D = map(Matrix, VM.gradient_tabulations(sd))
    Q = Q1 * Q2
    Lsigned = zeros(M, M)
    for c in 1:2, d in 1:2

        P = [signed[a] * signed[b] * VM.kernel(pts[a], pts[b], landau)[c, d]
             for a in 1:Q, b in 1:Q]
        Lsigned .+= D[c] * (Diagonal(vec(sum(P; dims = 2))) - P) * D[d]'
    end
    @test minimum(eigvals(Symmetric(Lsigned))) < -1e-8 * maximum(abs, Lsigned)
end

@testset "Landau: K, J and L assemble" begin
    npart = 400
    Random.seed!(0xABBA)
    pd = ParticleDistribution(1, 2, npart)
    pd.particles.v .= randn(2, npart)
    pd.particles.w[1, :] .= 1 / npart

    # small basis so that L is quick
    sd = SplineDistribution(1, 2, 7, 3, (-4.0, 4.0), 0, Free())
    M = length(sd)
    projection(pd.particles.v, pd, sd)

    ent = CollisionEntropy(sd)
    landau = Landau(pd, ent)

    K1 = zeros(M, npart)
    K2 = zeros(M, npart)
    VM.compute_K!(K1, K2, pd.particles.v, sd, landau)

    # K_{k,α} = w_α ∂_c φ_k(v_α): check one particle against direct evaluation
    B = sd.basis
    α = 7
    v = pd.particles.v[:, α]
    for k in 1:M
        I = CartesianIndices(B)[k]
        d1 = evaluate(B, I, (v[1], v[2]), (1, 0))
        d2 = evaluate(B, I, (v[1], v[2]), (0, 1))
        @test isapprox(K1[k, α], pd.particles.w[1, α] * d1; atol = 1e-12)
        @test isapprox(K2[k, α], pd.particles.w[1, α] * d2; atol = 1e-12)
    end

    # calling twice must give the same answer: the arrays are cleared, so stale entries from
    # the previous call cannot survive
    K1b = copy(K1)
    pd.particles.v[:, 1] .+= 2.0     # move a particle to a different cell
    VM.compute_K!(K1, K2, pd.particles.v, sd, landau)
    VM.compute_K!(K1b, K2, pd.particles.v, sd, landau)
    @test K1 == K1b

    # A coarse L² projection of a peaked function undershoots into negative values. J projects
    # 1 + log|f_s| (`eq:defn_Lk`), which is finite there.
    project_function(v -> exp(-(v[1]^2 + v[2]^2) / 2) / (2π), sd)
    X = quadrature_nodes(sd.quadrature)
    @test minimum(sd.spline((a, b)) for a in X[1], b in X[2]) < 0
    Jneg = zeros(M)
    VM.compute_J!(Jneg, sd, landau)
    @test all(isfinite, Jneg)

    # J = M⁻¹ ∫ φ (1 + log f_s), on a distribution that stays positive
    project_function(v -> exp(-(v[1]^2 + v[2]^2) / 2) / (2π) + 0.05, sd)
    J = zeros(M)
    VM.compute_J!(J, sd, landau)
    @test all(isfinite, J)
    # J is the projection of 1 + log f_s, so the spline it defines should match pointwise
    # J defines the spline that approximates 1 + log f_s. The basis here is deliberately tiny
    # (6 cells, quadratic) so that L is quick to assemble, so the projection error is O(0.1);
    # the point of the check is that J is that projection at all.
    JS = Spline(sd.basis, reshape(copy(J), size(sd)))
    for v in ((0.0, 0.0), (1.0, -1.0))
        f = sd.spline(v)
        @test isapprox(JS(v), 1 + log(f); atol = 0.2)
    end

    # L is symmetric
    L = zeros(M, M)
    VM.compute_L!(L, sd, landau)
    @test all(isfinite, L)
    @test maximum(abs, L - L') < 1e-10 * maximum(abs, L)
end

@testset "L equals the defining double sum" begin
    # `compute_L!` expands the two gradient differences of `eq:discrete-landau-matrix` into
    # four terms, folds them in pairs using the symmetry of U, and contracts the result as
    # sparse-times-dense products. That is an algebraic identity, and this is the only check
    # that the folding is right: symmetry and finiteness survive a wrong rearrangement.
    #
    # The direct form is O(Q² M²), so the basis is deliberately tiny (M = 16, Q = 36).
    sd = SplineDistribution(1, 2, 4, 2, (-3.0, 3.0), 0, Free())
    M = length(sd)
    npart = 200
    Random.seed!(0x51DEA1)
    pd = ParticleDistribution(1, 2, npart)
    pd.particles.v .= randn(2, npart) ./ 2
    pd.particles.w[1, :] .= 1 / npart
    projection(pd.particles.v, pd, sd)
    landau = Landau(pd, CollisionEntropy(sd))

    # the same quadrature, summed as written: s_a = w_a |f_s(v_a)| and
    # L_ij = ½ Σ_ab s_a s_b Σ_cd (∂_c φ_i(v_a) − ∂_c φ_i(v_b)) U^cd (∂_d φ_j(v_a) − ∂_d φ_j(v_b))
    q = sd.quadrature
    X = quadrature_nodes(q)
    W = quadrature_weights(q)
    Q1, Q2 = length(X[1]), length(X[2])
    fs = sd.spline
    pts = [VM.SVector(X[1][a1], X[2][a2]) for a2 in 1:Q2 for a1 in 1:Q1]
    Dc = map(Matrix, VM.gradient_tabulations(sd))
    Q = Q1 * Q2
    nodal() = [fs(VM.SVector(X[1][a1], X[2][a2])) for a2 in 1:Q2 for a1 in 1:Q1]

    function direct_sum()
        s = [W[1][a1] * W[2][a2] * abs(fs(VM.SVector(X[1][a1], X[2][a2])))
             for a2 in 1:Q2 for a1 in 1:Q1]
        Lslow = zeros(M, M)
        for a in 1:Q, b in 1:Q

            U = VM.kernel(pts[a], pts[b], landau)
            sab = s[a] * s[b]
            iszero(sab) && continue
            for i in 1:M, j in 1:M

                acc = 0.0
                for c in 1:2, d in 1:2

                    acc += (Dc[c][i, a] - Dc[c][i, b]) * U[c, d] *
                           (Dc[d][j, a] - Dc[d][j, b])
                end
                Lslow[i, j] += sab * acc / 2
            end
        end
        return Lslow
    end

    # the projection of the particles, and on the same basis the projection of a peaked
    # function, which undershoots to a negative value at a node
    Lfast = zeros(M, M)
    VM.compute_L!(Lfast, sd, landau)
    Lslow = direct_sum()
    @test maximum(abs, Lfast - Lslow) < 1e-10 * maximum(abs, Lslow)

    project_function(v -> exp(-4 * (v[1]^2 + v[2]^2)), sd)
    @test minimum(nodal()) < 0
    VM.compute_L!(Lfast, sd, landau)
    Lslow = direct_sum()
    @test maximum(abs, Lfast - Lslow) < 1e-10 * maximum(abs, Lslow)
end

@testset "gradient tabulations match direct evaluation" begin
    sd = SplineDistribution(1, 2, 6, 3, (-2.0, 2.0), 0, Free())
    D1, D2 = VM.gradient_tabulations(sd)
    B = sd.basis
    q = sd.quadrature
    X = quadrature_nodes(q)
    Q1, Q2 = length(X[1]), length(X[2])
    @test size(D1) == (length(sd), Q1 * Q2)

    lin = LinearIndices(B)
    for a1 in (1, 3, Q1), a2 in (2, Q2)

        a = (a2 - 1) * Q1 + a1
        pt = (X[1][a1], X[2][a2])
        for i in (1, 2, size(B, 1)), j in (1, size(B, 2))

            k = lin[i, j]
            @test isapprox(D1[k, a], evaluate(B, (i, j), pt, (1, 0)); atol = 1e-12)
            @test isapprox(D2[k, a], evaluate(B, (i, j), pt, (0, 1)); atol = 1e-12)
        end
    end
end
