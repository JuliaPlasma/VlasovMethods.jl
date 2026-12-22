using HDF5: attrs, h5open
using LinearAlgebra: I, diag, isdiag, norm
using PoissonSolvers: FFTWBasis, Potential
using Random: Xoshiro
using SimpleSplines: BSplineBasis, PeriodicBSplineBasis, UniformMesh, Free, (..),
                     quadrature_nodes
using Test
using VlasovMethods
using VlasovMethods: LowRankFields1D1V, SplineLowRankFields1D1V, _basis, _basis_x, _basis_v,
                     _cholesky_qr, _spline_1d1v_rhs!

include("../helpers/dense_spline_bug.jl")
include("../helpers/reference_lowrank_path.jl")

# Every spline fixture holds the cubic spline space of `nxc × nvc` cells on
# x ∈ [0, 4π) × v ∈ [-25, 25], with the L² projection `F` of the shifted profile
# f(x, v) = (1 + 0.3 cos(x/2)) M(v - sin(x/2)), computed in Float64 by the default quadratures of
# the space and rounded to T. The expected values come from the dense transcription of each
# paper's algorithm in `test/helpers/dense_spline_bug.jl`, from the RK4 step of the full-order
# field `_spline_1d1v_rhs!`, or from the mass matrices of the space. The spectral radius of the
# linearised field at the shifted state is 5975 on (16, 97) cells and at most 1239 on (16, 13)
# and (16, 21), so the steps τ = 1e-4 and 1e-3 lie inside the stability interval 2.8 of RK4;
# f at v = ±25 is zero to round-off.

rel(a, b) = norm(a .- b) / norm(b)
reconstruction(Y) = Y.X * Y.S * Y.V'
factors(Y) = (copy(Y.X), copy(Y.S), copy(Y.V))
copy_state(Y) = LowRankDistribution(Y.space, factors(Y)...; nfixed = Y.nfixed)
maxdev(A) = maximum(abs, A - I)

maxwellian(v) = exp(-v^2 / 2) / sqrt(2 * oftype(v, π))
shifted(x, v) = (1 + 0.3 * cos(x / 2)) * maxwellian(v - sin(x / 2))

function spline_bases(T, nxc, nvc; xmax = 4π)
    xb = PeriodicBSplineBasis(UniformMesh(nxc, zero(T) .. T(xmax)), 3)
    vb = BSplineBasis(UniformMesh(nvc, T(-25) .. T(25)), 3, Free())
    return xb, vb
end

# the L² projection Mx⁻¹ (∫ φᵢ ψⱼ f) Mv⁻¹ of the shifted profile on the Float64 space
const PROJECTIONS = Dict{Any, Matrix{Float64}}()
function projection(nxc, nvc)
    get!(PROJECTIONS, (nxc, nvc)) do
        space = SplineFactorSpace(spline_bases(Float64, nxc, nvc)...)
        w = SplineLowRankFields1D1V(space)
        xq = collect(quadrature_nodes(space.xquadrature))
        vq = collect(quadrature_nodes(space.vquadrature))
        B = w.Φ0' * ((w.wx .* [shifted(x, v) for x in xq, v in vq] .* w.wv') * w.Ψ0)
        Matrix(space.Mx) \ (B / Matrix(space.Mv))
    end
end

# the space, its workspace, the projection F, its factorisation at rank r, and the dense model
# and mass matrices of the transcription
function fixture(T, nxc, nvc; r, fixed = nothing)
    xb, vb = spline_bases(T, nxc, nvc)
    space = SplineFactorSpace(xb, vb)
    F = T.(projection(nxc, nvc))
    model = VlasovPoisson(TensorSplineDistribution(xb, vb, copy(F)), Potential(xb))
    Y = fixed === nothing ? LowRankDistribution(space, F, r) :
        LowRankDistribution(space, F, r; fixed)
    d = (; model, Mx = Matrix(space.Mx), Mv = Matrix(space.Mv), Ux = Matrix(space.Ux),
        Uv = Matrix(space.Uv))
    return (; space, w = SplineLowRankFields1D1V(space), F, model, Y, d)
end

# the grid fixture of `test/lowrank/bug.jl`: 16 × 64 nodes of [0, 4π) × [-10, 10] at r = 2
function grid_fixture(T)
    xd, vd = (zero(T), T(4π)), (T(-10), T(10))
    dist = GridDistribution(zeros(T, 16, 64), xd, vd)
    dist.values .= [T(shifted(x, v)) for x in dist.x, v in dist.v]
    model = VlasovPoisson(dist, Potential(FFTWBasis(xd, 16)))
    Y = LowRankDistribution(dist, 2)
    return (; Y, w = LowRankFields1D1V(Y, model.work))
end

# the largest deviation of QᵀMxQ and of PᵀMvP from the identity
function orthonormality(Y)
    max(maxdev(Y.X' * (Y.space.Mx * Y.X)), maxdev(Y.V' * (Y.space.Mv * Y.V)))
end

const METHODS = (BUG(), AugmentedBUG(), MidpointBUG())

@testset "the bases of the factor space, $T" for T in (Float64, Float32)
    fx = fixture(T, 16, 97; r = 2)
    space = fx.space
    A = T.(randn(Xoshiro(1), 16, 5))
    B = T.(randn(Xoshiro(2), 100, 5))
    W = hcat(A, A, A, A, A)

    # the Q of the Cholesky QR, bit for bit, with min(size(A)...) columns
    QA, QB, QW = _basis_x(space, A), _basis_v(space, B), _basis_x(space, W)
    @test QA == first(_cholesky_qr(A, space.Ux, 16, "x"))
    @test QB == first(_cholesky_qr(B, space.Uv, 100, "v"))
    @test QW == first(_cholesky_qr(W, space.Ux, 16, "x"))
    @test size(QA) == (16, 5) && size(QB) == (100, 5) && size(QW) == (16, 16)
    @test eltype(QA) == eltype(QB) == eltype(QW) == T

    # orthonormal in the mass matrices, and spanning the columns of A
    @test maxdev(QA' * (space.Mx * QA)) ≤ 50 * eps(T)
    @test maxdev(QB' * (space.Mv * QB)) ≤ 50 * eps(T)
    @test maxdev(QW' * (space.Mx * QW)) ≤ 50 * eps(T)
    @test maximum(abs, QA * (QA' * (space.Mx * A)) - A) ≤ 50 * eps(T) * maximum(abs, A)
    @test maximum(abs, QB * (QB' * (space.Mv * B)) - B) ≤ 50 * eps(T) * maximum(abs, B)

    # a zero matrix gives an orthonormal basis
    for (Q, M) in ((_basis_x(space, zeros(T, 16, 3)), space.Mx),
        (_basis_v(space, zeros(T, 100, 3)), space.Mv))
        @test size(Q, 2) == 3 && eltype(Q) == T
        @test maxdev(Q' * (M * Q)) ≤ 50 * eps(T)
    end

    # the entries are not checked: a non-finite entry propagates into the basis
    @test !all(isfinite, _basis_x(space, fill(T(NaN), 16, 2)))
    @test !all(isfinite, _basis_v(space, fill(T(Inf), 100, 2)))

    # the grid bases are the weighted Householder bases of the grid, bit for bit
    grid = grid_fixture(T).Y.space
    Ag, Bg = T.(randn(Xoshiro(3), 16, 3)), T.(randn(Xoshiro(4), 64, 3))
    @test _basis_x(grid, Ag) == _basis(Ag, step(grid.x))
    @test _basis_v(grid, Bg) == _basis(Bg, step(grid.v))
    @test eltype(_basis_x(grid, Ag)) == eltype(_basis_v(grid, Bg)) == T

    # one row too many on either space
    @test_throws r"^DimensionMismatch: a factor of 17 rows on the x " _basis_x(space,
        zeros(T, 17, 2))
    @test_throws r"^DimensionMismatch: a factor of 101 rows on the v " _basis_v(space,
        zeros(T, 101, 2))
    @test_throws r"^DimensionMismatch: a factor of 17 rows on the x " _basis_x(grid,
        zeros(T, 17, 2))
    @test_throws r"^DimensionMismatch: a factor of 65 rows on the v " _basis_v(grid,
        zeros(T, 65, 2))
end

@testset "one step against the dense transcription, $T" for T in (Float64, Float32)
    # r = 2 on (16, 97) cells, one step of τ = 1e-4: the smallest singular values of the
    # augmented matrices lie above round-off at this rank, so no augmented direction comes from
    # round-off
    fx = fixture(T, 16, 97; r = 2)
    bound = T === Float64 ? 1e-13 : 2e-5
    τ = T(1e-4)
    X, S, V = factors(fx.Y)
    d = fx.d
    cases = (
        (BUG(), false, () -> dense_spline_bug(d, X, S, V, τ)),
        (AugmentedBUG(), true, () -> dense_spline_augmented_bug(d, X, S, V, τ)),
        (AugmentedBUG(1e-6; rmin = 1, rmax = 6), true,
            () -> dense_spline_augmented_bug(d, X, S, V, τ; tol = 1e-6, rmin = 1, rmax = 6)),
        (MidpointBUG(), true, () -> dense_spline_midpoint_bug(d, X, S, V, τ)))
    for (method, truncates, dense) in cases
        Y = copy_state(fx.Y)
        @test lowrank_step!(Y, method, fx.w, zero(T), τ) === Y
        Xd, Sd, Vd = dense()
        @test eltype(Y.X) == eltype(Y.S) == eltype(Y.V) == T
        @test rel(reconstruction(Y), Xd * Sd * Vd') ≤ bound
        @test size(Y.S, 1) == size(Sd, 1)
        @test rel(reconstruction(Y), X * S * V') > 2e-5
        if truncates
            @test isdiag(Y.S)
            @test issorted(diag(Y.S); rev = true)
            @test all(≥(0), diag(Y.S))
        end
    end
end

@testset "full rank is the full-order RK4 step, $T" for T in (Float64, Float32)
    # r = nx = 16 ≤ nv ≤ 2 nx, where every projection of the augmented and the midpoint BUG is
    # the identity, and r = nx = nv for BUG(): 20 steps of τ = 1e-3 against 20 RK4 steps of the
    # full-order field
    bound = T === Float64 ? 1e-11 : 2e-4
    τ = T(1e-3)
    for (nvc, methods) in ((13, (BUG(), AugmentedBUG(), MidpointBUG())),
        (21, (AugmentedBUG(), AugmentedBUG(0; rmin = 16, rmax = 16), MidpointBUG())))
        fx = fixture(T, 16, nvc; r = 16)
        reference = Matrix{T}[]
        F = copy(fx.F)
        for _ in 1:20
            F = dense_spline_rk4(F -> dense_spline_rhs(fx.d, F), F, τ)
            push!(reference, F)
        end
        for method in methods
            Y = copy_state(fx.Y)
            for n in 1:20
                lowrank_step!(Y, method, fx.w, (n - 1) * τ, τ)
                @test rel(reconstruction(Y), reference[n]) ≤ bound
            end
            @test size(Y.S) == (16, 16)
            @test eltype(Y.X) == eltype(Y.S) == eltype(Y.V) == T
        end
    end
end

@testset "the truncation is in the L² norm of the spline, $T" for T in (Float64, Float32)
    # rank 4 on (16, 97) cells, τ = 1e-4: the tolerance √(σ₃ σ₄) of the untruncated step lies
    # between two singular values; on the Mx- and Mv-orthonormal bases the discarded tail is the
    # L² norm ‖Ux A Uvᵀ‖ of the discarded part A, not its coefficient norm ‖A‖
    fx = fixture(T, 16, 97; r = 4)
    τ = T(1e-4)
    Yu = copy_state(fx.Y)
    lowrank_step!(Yu, AugmentedBUG(0; rmin = 1, rmax = 8), fx.w, zero(T), τ)
    σ = diag(Yu.S)
    tol = sqrt(σ[3] * σ[4])
    Yt = copy_state(fx.Y)
    lowrank_step!(Yt, AugmentedBUG(tol; rmin = 1, rmax = 8), fx.w, zero(T), τ)
    @test size(Yt.S) == (3, 3)
    A = reconstruction(Yt) - reconstruction(Yu)
    discarded = norm(fx.d.Ux * A * fx.d.Uv')
    @test discarded ≤ tol
    @test abs(discarded - norm(σ[4:end])) ≤ 64 * eps(T) * norm(σ)
    @test abs(norm(A) - norm(σ[4:end])) > 64 * eps(T) * norm(σ)
end

@testset "τ, the rank bounds and the time, $T" for T in (Float64, Float32)
    fx = fixture(T, 16, 97; r = 2)
    methods = (METHODS..., AugmentedBUG(1e-8; rmin = 1, rmax = 4))

    # a non-finite step is refused before any write
    phrase = r"^the step τ is not finite in the element type "
    for method in methods, τ in (NaN, Inf, -Inf, T(NaN), T(Inf), T(-Inf))

        Y = copy_state(fx.Y)
        before = factors(Y)
        err = try
            lowrank_step!(Y, method, fx.w, zero(T), τ)
        catch e
            e
        end
        @test err isa ArgumentError
        @test occursin(phrase, err.msg)
        @test factors(Y) == before
    end
    if T === Float32
        # a finite Float64 step that overflows in Float32 is refused with the step as given
        for method in methods, (τ, given) in ((1e300, "1.0e300"), (1.0e39, "1.0e39"))

            Y = copy_state(fx.Y)
            before = factors(Y)
            err = try
                lowrank_step!(Y, method, fx.w, zero(T), τ)
            catch e
                e
            end
            @test err isa ArgumentError
            @test err.msg ==
                  "the step τ is not finite in the element type Float32 of the state; " *
                  "got τ = $given"
            @test factors(Y) == before
        end
    end

    # τ of another float type is converted to T
    for method in methods
        Y₁, Y₂ = copy_state(fx.Y), copy_state(fx.Y)
        lowrank_step!(Y₁, method, fx.w, 0, 0.0001)
        lowrank_step!(Y₂, method, fx.w, 0, T(1e-4))
        @test factors(Y₁) == factors(Y₂)
        @test eltype(Y₁.X) == eltype(Y₁.S) == eltype(Y₁.V) == T
    end

    # a zero step keeps X S Vᵀ
    for method in METHODS
        Y = copy_state(fx.Y)
        lowrank_step!(Y, method, fx.w, zero(T), zero(T))
        @test rel(reconstruction(Y), reconstruction(fx.Y)) ≤ 32 * eps(T)
    end

    # a rank outside rmin:rmax is refused before any write
    Y4 = fixture(T, 16, 97; r = 4).Y
    w4 = SplineLowRankFields1D1V(Y4.space)
    for method in (AugmentedBUG(1e-8; rmin = 5, rmax = 8), AugmentedBUG(1e-8; rmin = 1, rmax = 3))
        Y = copy_state(Y4)
        before = factors(Y)
        @test_throws r"^ArgumentError: the rank 4 of the state is not in rmin:rmax = " lowrank_step!(
            Y, method, w4, zero(T), T(1e-4))
        @test factors(Y) == before
    end
end

@testset "non-finite, zero, wide and fixed-mode states, $T" for T in (Float64, Float32)
    fx = fixture(T, 16, 97; r = 3)
    τ = T(1e-4)

    # a non-finite core does not throw: BUG() keeps its non-finite factors, the augmented and the
    # midpoint BUG install the first r columns of their bases and an r × r core of NaN
    for method in METHODS, value in (T(NaN), T(Inf))

        Y = copy_state(fx.Y)
        Y.S[1, 1] = value
        @test lowrank_step!(Y, method, fx.w, zero(T), τ) === Y
        @test size(Y.S) == (3, 3) && size(Y.X) == (16, 3) && size(Y.V) == (100, 3)
        @test eltype(Y.X) == eltype(Y.S) == eltype(Y.V) == T
        @test !all(isfinite, Y.S)
        method isa BUG || @test all(isnan, Y.S)
        @test LowRankDistribution(Y.space, Y.X, Y.S, Y.V) isa LowRankDistribution{T}
    end

    # the zero state stays zero, with orthonormal bases
    for method in METHODS
        Y = copy_state(fx.Y)
        Y.S .= 0
        lowrank_step!(Y, method, fx.w, zero(T), τ)
        @test Y.S == zeros(T, 3, 3)
        @test orthonormality(Y) ≤ 50 * eps(T)
    end

    # r = 12 on nx = 16: [K X] has 2r > nx and the midpoint's augmentation 4r > nx columns, and
    # the bases are the full x basis
    wide = fixture(T, 16, 97; r = 12)
    for method in (AugmentedBUG(), MidpointBUG())
        Y = copy_state(wide.Y)
        lowrank_step!(Y, method, wide.w, zero(T), τ)
        @test size(Y.S) == (12, 12) && size(Y.X) == (16, 12) && size(Y.V) == (100, 12)
        @test all(isfinite, Y.S) && all(isfinite, Y.X) && all(isfinite, Y.V)
        @test orthonormality(Y) ≤ 50 * eps(T)
    end

    # a step counts the fixed mode 1 in the rank and sets nfixed = 0
    one_v = fx.d.Mv \ (fx.w.Ψ0' * fx.w.wv)
    withfixed = fixture(T, 16, 97; r = 4, fixed = reshape(one_v, :, 1))
    @test withfixed.Y.nfixed == 1
    Y = copy_state(withfixed.Y)
    lowrank_step!(Y, AugmentedBUG(), withfixed.w, zero(T), τ)
    @test size(Y.S) == (4, 4)
    @test Y.nfixed == 0
end

@testset "the refused fields" begin
    for T in (Float64, Float32)
        fx = fixture(T, 16, 97; r = 2)
        grid = grid_fixture(T)
        other = T === Float64 ? Float32 : Float64
        w_other = SplineLowRankFields1D1V(SplineFactorSpace(spline_bases(other, 16, 97)...))
        w2 = SplineLowRankFields1D1V(SplineFactorSpace(spline_bases(T, 16, 97; xmax = 2π)...))
        # a workspace of another element type, of the other space kind, or of another spline
        # space of the same size is refused with an ArgumentError before any write
        for method in (METHODS..., AugmentedBUG(1e-8; rmin = 1, rmax = 4)),
            (Y0, w, pattern) in (
                (fx.Y, w_other,
                Regex("^ArgumentError: BUG takes a field of the element type $T of the state; got $other\$")),
                (fx.Y, grid.w,
                r"^ArgumentError: BUG takes a field of the state's factor space; got a LowRankFields1D1V on a state of a SplineFactorSpace$"),
                (grid.Y, fx.w,
                r"^ArgumentError: BUG takes a field of the state's factor space; got a SplineLowRankFields1D1V on a state of a GridFactorSpace$"),
                (fx.Y, w2,
                r"^ArgumentError: BUG takes a SplineLowRankFields1D1V built on the state's spline space; the field's x basis")
            )

            Y = copy_state(Y0)
            before = (copy(Y.X), copy(Y.S), copy(Y.V), Y.nfixed)
            err = try
                lowrank_step!(Y, method, w, zero(T), T(1e-4))
                nothing
            catch e
                e
            end
            @test err isa ArgumentError
            @test occursin(pattern, sprint(showerror, err))
            @test isequal(Y.X, before[1]) && isequal(Y.S, before[2]) &&
                  isequal(Y.V, before[3]) && Y.nfixed == before[4]
        end
    end
end

@testset "a run of a spline state, $T" for T in (Float64, Float32)
    fx = fixture(T, 16, 97; r = 2)
    Y = copy_state(fx.Y)
    file = joinpath(mktempdir(), "run.h5")
    int = LowRankIntegrator(Y, AugmentedBUG(1e-8; rmin = 1, rmax = 4), fx.w,
        (zero(T), T(5e-4)), T(1e-4))
    @test run!(int, file) === Y
    h5open(file, "r") do h5
        @test attrs(h5)["status"] == "ok"
        @test size(read(h5["X"])) == (16, 4, 6)
        @test size(read(h5["V"])) == (100, 4, 6)
        @test eltype(read(h5["S"])) == T
        @test all(r -> 1 ≤ r ≤ 4, read(h5["rank"]))
    end
end

# Three steps of `method` from the fixture `fx`, on a new state each time, so that the step and
# the reference start from the same factors and share no array.
function three_steps(method, fx, τ)
    local Y = copy_state(fx.Y)
    for s in 1:3
        lowrank_step!(Y, method, fx.w, (s - 1) * τ, τ)
    end
    return Y
end

# The stepped state Y against that of its reference: the ranks exactly, the coefficients X S Vᵀ to
# `bound * eps(T)` in norm, and orthonormal factors. Each bound is the smallest power of two that
# is at least four times the largest change of the state, in Float64 and Float32, under a relative
# perturbation of size eps(T) of every entry of X and S of the start: 25 eps(T) for the BUG methods
# and 8.8 eps(T) for the projector splitting (`scripts/lowrank_reference_roundoff.jl`).
function check_state(Y, Y_ref; bound)
    T = eltype(Y)
    @test size(Y.S) == size(Y_ref.S)
    @test agree(reconstruction(Y), reconstruction(Y_ref); bound)
    @test orthonormality(Y) ≤ 50 * eps(T)
end

# The reference evaluates the K-, L- and S-fields and the potentials of the spline workspace with
# new arrays on every call (`test/helpers/reference_lowrank_path.jl`); the steps evaluate them in
# the scratch of the workspace, which each call reuses.
@testset "three BUG steps on the spline fields against the reference, $T" for T in (Float64, Float32)
    fx = fixture(T, 16, 13; r = 4)
    τ = T(1e-3)
    for method in (BUG(), AugmentedBUG(), MidpointBUG())
        Y = three_steps(method, fx, τ)
        fields = REFERENCE_CALLS[:fields]
        Y_ref = with_reference_path(() -> three_steps(method, fx, τ))
        @test REFERENCE_CALLS[:fields] > fields
        @test Y !== Y_ref
        @test eltype(Y.S) == eltype(Y.X) == eltype(Y.V) == T
        @test !isequal(factors(Y), factors(fx.Y))
        check_state(Y, Y_ref; bound = 128)
    end
end

@testset "three projector-splitting steps on the spline fields against the reference, $T" for T in (
    Float64, Float32)
    fx = fixture(T, 16, 13; r = 4)
    τ = T(1e-3)
    for c in (:lie, :strang)
        method = ProjectorSplitting(c)
        Y = three_steps(method, fx, τ)
        fields = REFERENCE_CALLS[:fields]
        Y_ref = with_reference_path(() -> three_steps(method, fx, τ))
        @test REFERENCE_CALLS[:fields] > fields
        @test Y !== Y_ref
        @test eltype(Y.S) == eltype(Y.X) == eltype(Y.V) == T
        @test !isequal(factors(Y), factors(fx.Y))
        check_state(Y, Y_ref; bound = 64)
    end
end
