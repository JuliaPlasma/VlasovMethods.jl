using GeometricBrackets: Arakawa, poisson_apply
using GeometricIntegrators: GeometricIntegrators
using LinearAlgebra: mul!, norm, qr
using PoissonSolvers: FFTWBasis, Potential
using Random: Xoshiro
using SimpleSplines: BSplineBasis, PeriodicBSplineBasis, UniformMesh, GradedMesh, Free, (..)
using Test
using VlasovMethods
using VlasovMethods: LowRankFields1D1V, SplineLowRankFields1D1V, _kfield!, _lfield!,
                     _potential!, _sfield!, _kfield_potential!, _lfield_potential!,
                     _sfield_potential!

include("../helpers/allocation_barriers.jl")
include("../helpers/reference_lowrank_path.jl")

const VM = VlasovMethods

# Every expected value comes from the full-order right-hand side `_grid_1d1v_rhs!` of the model,
# or from GeometricBrackets' `poisson_apply`, applied to the grid function `f` that the test
# forms from the factors, and projected onto the other factor. The tolerance `1e-12` in `Float64`
# is 4504 eps(Float64); the same budget in units of eps(T), rounded down to a power of 2, gives
# `4096 eps(Float32)` in `Float32`.

tolerance(::Type{Float64}) = 1e-12
tolerance(::Type{Float32}) = 4096 * eps(Float32)

rel(a, b) = norm(a .- b) / norm(b)

# the grid on [0, 4π) × [-6, 6], its model, the parameters of the model's integrator (with the
# buffers `ρ`, `ϕ` and `h`) and the workspace of the fields, both of the velocity closure `closure`
function problem(T, nx, nv, closure)
    xd = (zero(T), T(4π))
    vd = (T(-6), T(6))
    dist = GridDistribution(zeros(T, nx, nv), xd, vd)
    model = VlasovPoisson(dist, Potential(FFTWBasis(xd, nx)))
    int = GeometricIntegrator(
        model, (zero(T), one(T)), T(1) / 10, GeometricIntegrators.RK4();
        closure)
    w = LowRankFields1D1V(Arakawa(nx, nv, step(dist.x), step(dist.v)), model.work, dist.v;
        closure)
    return (dist = dist, model = model, p = int.equation.parameters, w = w)
end

const PROBLEMS = Dict{Any, Any}()
function cached_problem(T, nx, nv, closure = PeriodicVelocityClosure())
    get!(() -> problem(T, nx, nv, closure), PROBLEMS, (T, nx, nv, closure))
end

# F(f) of the model's buffered `_grid_1d1v_rhs!`, which also leaves `G (hv Σⱼ f)` in `p.ϕ`
function dense(f, p)
    a = p.arakawa
    ḟ = similar(vec(f))
    VM._grid_1d1v_rhs!(ḟ, zero(eltype(f)), copy(vec(f)), p)
    return reshape(ḟ, a.nx, a.nv)
end

# F_ϕ(f) = [ϕ ⊗ 1 + 1 ⊗ v²/2, f] at a given ϕ, by GeometricBrackets' `poisson_apply`
function dense_at(f, ϕ, p)
    a = p.arakawa
    h = vec(ϕ .+ p.kinetic')
    return reshape(poisson_apply(a, vec(f), h) ./ (a.hx * a.hv), a.nx, a.nv)
end

# The bounded velocity closure: the unknowns are the nodes j = 2 … nv-1, and the field is
# F_b(f) = χ ∘ [Ph, χ ∘ f] with Ph = χ ∘ (ϕ ⊗ 1 + 1 ⊗ v²/2). `cut` sets columns 1 and nv to zero
# by assignment.
function cut(a::AbstractMatrix)
    b = copy(a)
    b[:, [1, end]] .= 0
    return b
end

# F_b(f) of the model's bounded vector field
function dense_bounded(f, p)
    a = p.arakawa
    ḟ = similar(vec(f))
    VM._grid_1d1v_bounded_rhs!(ḟ, zero(eltype(f)), copy(vec(f)), p)
    return reshape(ḟ, a.nx, a.nv)
end

# F_b(f) at a given ϕ, by GeometricBrackets' `poisson_apply` on the cut data
function dense_bounded_at(f, ϕ, p)
    a = p.arakawa
    Ph = cut(ϕ .+ p.kinetic')
    return cut(reshape(poisson_apply(a, vec(cut(f)), vec(Ph)) ./ (a.hx * a.hv), a.nx, a.nv))
end

# the potential G (hv Σ_{j=2}^{nv-1} f) of the bounded closure
bounded_potential(f, p) = p.G * (p.arakawa.hv .* vec(sum(cut(f); dims = 2)))

# standard-normal draws in Float64, rounded to T
draw(rng, T, dims...) = T.(randn(rng, dims...))

function factors(T, nx, nv, r, seed)
    rng = Xoshiro(seed)
    X, V = draw(rng, T, nx, r), draw(rng, T, nv, r)
    S, K, L = draw(rng, T, r, r), draw(rng, T, nx, r), draw(rng, T, nv, r)
    return X, S, V, K, L
end

# `f!(out, args...)` returns its output `out`, and the test reads the output buffer itself
function written(f!, out, args...)
    @test f!(out, args...) === out
    return out
end

kfield(K, V, w) = written(_kfield!, similar(K), K, V, w)
lfield(X, L, w) = written(_lfield!, similar(L), X, L, w)
sfield(X, S, V, w) = written(_sfield!, similar(S), X, S, V, w)
kfield(K, V, w, ϕ) = written(_kfield!, similar(K), K, V, w, ϕ)
lfield(X, L, w, ϕ) = written(_lfield!, similar(L), X, L, w, ϕ)
sfield(X, S, V, w, ϕ) = written(_sfield!, similar(S), X, S, V, w, ϕ)
potential(K, V, w) = written(_potential!, zeros(eltype(K), size(K, 1)), K, V, w)
potential(X, S, V, w) = written(_potential!, zeros(eltype(X), size(X, 1)), X, S, V, w)

# columns orthonormal in the weighted product h Σ aᵢ bᵢ
orth(A, h) = Matrix(qr(sqrt(h) .* A).Q)[:, 1:size(A, 2)] ./ sqrt(h)

# the DLR field P(f)F(f) = K̇Vᵀ + X L̇ᵀ − X Ṡ Vᵀ from the factored fields at f = X S Vᵀ
function dlr(X, S, V, w)
    K̇ = kfield(X * S, V, w)
    L̇ = lfield(X, V * S', w)
    Ṡ = sfield(X, S, V, w)
    return K̇ * V' .+ X * L̇' .- X * Ṡ * V'
end

const SIZES = ((3, 3, 2), (16, 24, 4), (32, 64, 6), (17, 40, 1))
const SEEDS = 1:5

@testset "the factored fields equal the dense evaluation, $T" for T in (Float64, Float32)
    tol = tolerance(T)
    for (nx, nv, r) in SIZES, seed in SEEDS

        (; p, w) = cached_problem(T, nx, nv)
        hx, hv = p.arakawa.hx, p.arakawa.hv
        X, S, V, K, L = factors(T, nx, nv, r, seed)

        K̇ = kfield(K, V, w)
        L̇ = lfield(X, L, w)
        Ṡ = sfield(X, S, V, w)
        @test eltype(K̇) === eltype(L̇) === eltype(Ṡ) === T
        @test rel(K̇, dense(K * V', p) * (hv .* V)) ≤ tol
        @test rel(L̇, dense(X * L', p)' * (hx .* X)) ≤ tol
        # at r = 1 the S-field vanishes; its own testset checks it against a scale
        r > 1 && @test rel(Ṡ, (hx * hv) .* (X' * dense(X * S * V', p) * V)) ≤ tol
    end
end

@testset "the scale extremes, $T" for T in (Float64, Float32)
    for closure in (PeriodicVelocityClosure(), BoundedVelocityClosure())
        (; p, w) = cached_problem(T, 16, 24, closure)
        hv = p.arakawa.hv
        F = closure isa BoundedVelocityClosure ? dense_bounded : dense
        for s in (1e-8, 1e8), seed in SEEDS

            rng = Xoshiro(seed)
            K, V = T.(s .* randn(rng, 16, 4)), draw(rng, T, 24, 4)
            K̇ = kfield(K, V, w)
            @test eltype(K̇) === T
            @test all(isfinite, K̇)
            @test rel(K̇, F(K * V', p) * (hv .* V)) ≤ tolerance(T)
        end
    end
end

@testset "the S-field vanishes at rank one, $T" for T in (Float64, Float32)
    (; p, w) = cached_problem(T, 17, 40)
    hx, hv = p.arakawa.hx, p.arakawa.hv
    for seed in SEEDS
        X, S, V, K, L = factors(T, 17, 40, 1, seed)
        F = dense(X * S * V', p)
        Ṡ = sfield(X, S, V, w)
        @test eltype(Ṡ) === T
        @test norm(Ṡ) ≤ 4096 * eps(T) * hx * hv * norm(X) * norm(F) * norm(V)
        @test rel(kfield(K, V, w), dense(K * V', p) * (hv .* V)) ≤ tolerance(T)
        @test rel(lfield(X, L, w), dense(X * L', p)' * (hx .* X)) ≤ tolerance(T)
    end
end

@testset "the potential of factored data, $T" for T in (Float64, Float32)
    tol = tolerance(T)
    for (nx, nv, r) in SIZES, seed in SEEDS

        (; p, w) = cached_problem(T, nx, nv)
        X, S, V, K, L = factors(T, nx, nv, r, seed)

        dense(K * V', p)
        ϕ = potential(K, V, w)
        @test eltype(ϕ) === T
        @test rel(ϕ, p.ϕ) ≤ tol

        dense(X * L', p)
        @test rel(potential(X, L, w), p.ϕ) ≤ tol

        dense(X * S * V', p)
        ϕ = potential(X, S, V, w)
        @test eltype(ϕ) === T
        @test rel(ϕ, p.ϕ) ≤ tol
    end
end

@testset "the fields at a given potential, $T" for T in (Float64, Float32)
    tol = tolerance(T)
    for (nx, nv, r) in SIZES, seed in SEEDS

        (; p, w) = cached_problem(T, nx, nv)
        hx, hv = p.arakawa.hx, p.arakawa.hv
        X, S, V, K, L = factors(T, nx, nv, r, seed)
        ϕ = draw(Xoshiro(100 + seed), T, nx)

        K̇ = kfield(K, V, w, ϕ)
        L̇ = lfield(X, L, w, ϕ)
        Ṡ = sfield(X, S, V, w, ϕ)
        @test eltype(K̇) === eltype(L̇) === eltype(Ṡ) === T
        @test rel(K̇, dense_at(K * V', ϕ, p) * (hv .* V)) ≤ tol
        @test rel(L̇, dense_at(X * L', ϕ, p)' * (hx .* X)) ≤ tol
        F = dense_at(X * S * V', ϕ, p)
        Ṡref = (hx * hv) .* (X' * F * V)
        if r == 1
            @test norm(Ṡ .- Ṡref) ≤ tol * hx * hv * norm(X) * norm(F) * norm(V)
        else
            @test rel(Ṡ, Ṡref) ≤ tol
        end
    end
end

@testset "the field without ϕ is the field at its own potential, $T" for T in (Float64, Float32)
    (; w) = cached_problem(T, 16, 24)
    for seed in SEEDS
        X, S, V, K, L = factors(T, 16, 24, 4, seed)
        @test rel(kfield(K, V, w), kfield(K, V, w, potential(K, V, w))) ≤ 8 * eps(T)
        @test rel(lfield(X, L, w), lfield(X, L, w, potential(X, L, w))) ≤ 8 * eps(T)
        @test rel(sfield(X, S, V, w), sfield(X, S, V, w, potential(X, S, V, w))) ≤
              8 * eps(T)
    end
end

@testset "the full-rank identity, $T" for T in (Float64, Float32)
    for (nx, nv) in ((8, 12), (8, 8), (3, 5)), seed in SEEDS

        (; p, w) = cached_problem(T, nx, nv)
        rng = Xoshiro(seed)
        X = orth(draw(rng, T, nx, nx), p.arakawa.hx)
        V = orth(draw(rng, T, nv, nx), p.arakawa.hv)
        S = draw(rng, T, nx, nx)
        @test rel(dlr(X, S, V, w), dense(X * S * V', p)) ≤ tolerance(T)
    end
end

@testset "the energy rate of the DLR field, $T" for T in (Float64, Float32)
    (; p, w) = cached_problem(T, 16, 24)
    hx, hv = p.arakawa.hx, p.arakawa.hv
    ip(a, b) = hx * hv * sum(a .* b)
    for seed in SEEDS, modes in (true, false)

        rng = Xoshiro(seed)
        X = orth(draw(rng, T, 16, 4), hx)
        Vr = draw(rng, T, 24, 4)
        if modes
            Vr[:, 1] .= one(T)
            Vr[:, 2] .= collect(p.v) .^ 2
        end
        V = orth(Vr, hv)
        S = draw(rng, T, 4, 4)
        f = X * S * V'
        h = p.G * (hv .* vec(sum(f; dims = 2))) .+ p.kinetic'
        PF = dlr(X, S, V, w)
        rate = abs(ip(h, PF)) / sqrt(ip(h, h) * ip(PF, PF))
        if modes
            @test rate ≤ tolerance(T)
        else
            @test rate ≥ 1e-3
        end
    end
end

# nv = 4 is the smallest grid with a velocity stencil among the unknowns
const BOUNDED_SIZES = ((3, 4, 2), (16, 24, 4), (32, 64, 6), (17, 40, 1))

# a subtype of `VelocityClosure` that is neither closure, which the constructors refuse
struct OtherClosure <: VM.VelocityClosure end

@testset "the bounded fields equal the dense bounded field, $T" for T in (Float64, Float32)
    # the end rows of V and L are drawn too, so a field that read them would differ
    tol = tolerance(T)
    for (nx, nv, r) in BOUNDED_SIZES, seed in SEEDS, frozen in (false, true)
        (; p, w) = cached_problem(T, nx, nv, BoundedVelocityClosure())
        hx, hv = p.arakawa.hx, p.arakawa.hv
        X, S, V, K, L = factors(T, nx, nv, r, seed)
        ϕ = draw(Xoshiro(100 + seed), T, nx)
        Fb(f) = frozen ? dense_bounded_at(f, ϕ, p) : dense_bounded(f, p)

        K̇ = frozen ? kfield(K, V, w, ϕ) : kfield(K, V, w)
        L̇ = frozen ? lfield(X, L, w, ϕ) : lfield(X, L, w)
        Ṡ = frozen ? sfield(X, S, V, w, ϕ) : sfield(X, S, V, w)
        @test eltype(K̇) === eltype(L̇) === eltype(Ṡ) === T
        @test rel(K̇, Fb(K * V') * (hv .* V)) ≤ tol
        @test rel(L̇, Fb(X * L')' * (hx .* X)) ≤ tol
        @test all(==(0), L̇[[1, nv], :])
        F = Fb(X * S * V')
        Ṡref = (hx * hv) .* (X' * F * V)
        if r == 1
            @test norm(Ṡ .- Ṡref) ≤ tol * hx * hv * norm(X) * norm(F) * norm(V)
        else
            @test rel(Ṡ, Ṡref) ≤ tol
        end

        if !frozen
            ϕK = potential(K, V, w)
            @test eltype(ϕK) === T
            @test rel(ϕK, bounded_potential(K * V', p)) ≤ tol
            @test rel(potential(X, S, V, w), bounded_potential(X * S * V', p)) ≤ tol
        end
    end
end

@testset "the bounded DLR field: full rank and energy, $T" for T in (Float64, Float32)
    # V has zero end rows and is orthonormal in hv Σ, so that P(f) is the orthogonal projector of
    # the tangent space in the inner product over the unknowns
    function cut_orth(rng, p, nv, r; modes = false)
        Vr = draw(rng, T, nv, r)
        if modes
            Vr[:, 1] .= one(T)
            Vr[:, 2] .= collect(p.v) .^ 2
        end
        Vr[[1, nv], :] .= 0
        return orth(Vr, p.arakawa.hv)
    end

    for (nx, nv) in ((8, 12), (8, 10), (3, 5)), seed in SEEDS

        (; p, w) = cached_problem(T, nx, nv, BoundedVelocityClosure())
        rng = Xoshiro(seed)
        X = orth(draw(rng, T, nx, nx), p.arakawa.hx)
        V = cut_orth(rng, p, nv, nx)
        S = draw(rng, T, nx, nx)
        PF = dlr(X, S, V, w)
        @test eltype(PF) === T
        @test rel(PF, dense_bounded(X * S * V', p)) ≤ tolerance(T)
    end

    (; p, w) = cached_problem(T, 16, 24, BoundedVelocityClosure())
    hx, hv = p.arakawa.hx, p.arakawa.hv
    ip(a, b) = hx * hv * sum((a .* b)[:, 2:(end - 1)])
    for seed in SEEDS, modes in (true, false)

        rng = Xoshiro(seed)
        X = orth(draw(rng, T, 16, 4), hx)
        V = cut_orth(rng, p, 24, 4; modes)
        S = draw(rng, T, 4, 4)
        f = X * S * V'
        Ph = cut(bounded_potential(f, p) .+ p.kinetic')
        PF = dlr(X, S, V, w)
        @test eltype(PF) === T
        rate = abs(ip(Ph, PF)) / sqrt(ip(Ph, Ph) * ip(PF, PF))
        if modes
            @test rate ≤ tolerance(T)
        else
            @test rate ≥ 1e-3
        end
    end
end

# the K-field formed through the full-order right-hand side, as a control that forms f
function dense_kfield!(K̇, K, V, p)
    f = K * V'
    ḟ = similar(f)
    VM._grid_1d1v_rhs!(vec(ḟ), zero(eltype(f)), vec(f), p)
    mul!(K̇, ḟ, V)
    K̇ .*= p.arakawa.hv
    return K̇
end

@testset "allocations of the fields, $T" for T in (Float64, Float32)
    # `--check-bounds=yes` changes the compiled code that the bound measures, so the measurement
    # does not run rather than being weakened; it is skipped where a run forces
    # `--check-bounds=yes`, and under coverage instrumentation, as the allocation tests of the
    # other test files are
    if Base.JLOptions().check_bounds != 1 && Base.JLOptions().code_coverage == 0
        for (nx, nv) in ((64, 128), (512, 1024)), r in (4, 8)

            xd = (zero(T), T(4π))
            dist = GridDistribution(zeros(T, nx, nv), xd, (T(-6), T(6)))
            model = VlasovPoisson(dist, Potential(FFTWBasis(xd, nx)))
            a = Arakawa(nx, nv, step(dist.x), step(dist.v))
            w = LowRankFields1D1V(a, model.work, dist.v)
            X, S, V, K, L = factors(T, nx, nv, r, 1)
            ϕ = draw(Xoshiro(2), T, nx)
            # the bound admits three vectors of length nx (ϕ, ρ and ϕ̃), one of length nv (k̃), two
            # of length r and five r × r matrices, and 2048 bytes of array headers, far below the
            # dense control; a warm call takes all of them from the workspace and allocates
            # nothing ("the warm fields allocate nothing and agree with the reference"). One more
            # nx × r array breaks the bound at (512, 1024), one more nv × r at (64, 128).
            bound = (3nx + nv + 2r + 5r^2) * sizeof(T) + 2048

            @test min_allocated(_kfield!, similar(K), K, V, w) ≤ bound
            @test min_allocated(_lfield!, similar(L), X, L, w) ≤ bound
            @test min_allocated(_sfield!, similar(S), X, S, V, w) ≤ bound
            @test min_allocated(_kfield!, similar(K), K, V, w, ϕ) ≤ bound
            @test min_allocated(_lfield!, similar(L), X, L, w, ϕ) ≤ bound
            @test min_allocated(_sfield!, similar(S), X, S, V, w, ϕ) ≤ bound
            @test min_allocated(_potential!, similar(ϕ), K, V, w) ≤ bound
            @test min_allocated(_potential!, similar(ϕ), X, S, V, w) ≤ bound

            if (nx, nv, r) == (512, 1024, 4)
                @test bound < nx * nv * sizeof(T)
                p = (arakawa = a, v = dist.v, G = model.work)
                @test min_allocated(dense_kfield!, similar(K), K, V, p) > bound
            end
        end
    end
end

@testset "the edges of the fields, $T, $(nameof(typeof(closure)))" for T in (Float64, Float32),
    closure in (PeriodicVelocityClosure(), BoundedVelocityClosure())

    nx, nv, r = 16, 24, 4
    (; w) = cached_problem(T, nx, nv, closure)
    X, S, V, K, L = factors(T, nx, nv, r, 1)
    ϕ = draw(Xoshiro(7), T, nx)
    sentinel = T(12345)
    filled(dims...) = fill(sentinel, dims...)

    # sizes that do not fit: a DimensionMismatch before any write, with the whole message
    function misfit(pattern, f!, out, args...)
        @test_throws pattern f!(out, args...)
        @test all(==(sentinel), out)
    end
    kmsg = r"^DimensionMismatch: _kfield! on a 16 × 24 grid takes K̇ and K of 16 rows and V of 24 rows, with \d+ columns each(, and ϕ of length 16)?; got K̇ of size \(\d+, \d+\), K of size \(\d+, \d+\) and V of size \(\d+, \d+\)(, and ϕ of length \d+)?$"
    lmsg = r"^DimensionMismatch: _lfield! on a 16 × 24 grid takes L̇ and L of 24 rows and X of 16 rows, with \d+ columns each(, and ϕ of length 16)?; got L̇ of size \(\d+, \d+\), X of size \(\d+, \d+\) and L of size \(\d+, \d+\)(, and ϕ of length \d+)?$"
    smsg = r"^DimensionMismatch: _sfield! on a 16 × 24 grid takes X of 16 rows, V of 24 rows, and Ṡ and S of size r × r, with r the columns of X and V(, and ϕ of length 16)?; got Ṡ of size \(\d+, \d+\), X of size \(\d+, \d+\), S of size \(\d+, \d+\) and V of size \(\d+, \d+\)(, and ϕ of length \d+)?$"
    pmsg = r"^DimensionMismatch: _potential! on a 16 × 24 grid takes ϕ of length 16, (K of 16 rows and V of 24 rows, with as many columns each|X of 16 rows, V of 24 rows and S of size r × r, with r the columns of X and V); got ϕ of length \d+, (K of size \(\d+, \d+\) and V of size \(\d+, \d+\)|X of size \(\d+, \d+\), S of size \(\d+, \d+\) and V of size \(\d+, \d+\))$"

    misfit(kmsg, _kfield!, filled(nx, r), draw(Xoshiro(1), T, nx + 1, r), V, w)
    misfit(kmsg, _kfield!, filled(nx, r), draw(Xoshiro(1), T, nx + 1, r), V, w, ϕ)
    misfit(kmsg, _kfield!, filled(nx, r), K, draw(Xoshiro(1), T, nv, r + 1), w)
    misfit(kmsg, _kfield!, filled(nx + 1, r), K, V, w)
    misfit(kmsg, _kfield!, filled(nx, r + 1), K, V, w, ϕ)
    misfit(kmsg, _kfield!, filled(nx, r), K, V, w, zeros(T, nx + 1))
    misfit(lmsg, _lfield!, filled(nv, r), X, draw(Xoshiro(1), T, nv - 1, r), w)
    misfit(lmsg, _lfield!, filled(nv, r), X, L, w, zeros(T, nx + 1))
    misfit(lmsg, _lfield!, filled(nv, r), draw(Xoshiro(1), T, nx - 1, r), L, w)
    misfit(lmsg, _lfield!, filled(nv, r), X, draw(Xoshiro(1), T, nv, r + 1), w, ϕ)
    misfit(lmsg, _lfield!, filled(nv - 1, r), X, L, w)
    misfit(lmsg, _lfield!, filled(nv, r - 1), X, L, w, ϕ)
    misfit(smsg, _sfield!, filled(r, r), X, draw(Xoshiro(1), T, r, r + 1), V, w)
    misfit(smsg, _sfield!, filled(r, r), X, draw(Xoshiro(1), T, r + 1, r), V, w, ϕ)
    misfit(smsg, _sfield!, filled(r, r), draw(Xoshiro(1), T, nx + 1, r), S, V, w)
    misfit(smsg, _sfield!, filled(r, r), X, S, draw(Xoshiro(1), T, nv, r - 1), w)
    misfit(smsg, _sfield!, filled(r, r), X, S, V, w, zeros(T, nx - 1))
    misfit(smsg, _sfield!, filled(r, r + 1), X, S, V, w)
    misfit(smsg, _sfield!, filled(r + 1, r), X, S, V, w, ϕ)
    misfit(pmsg, _potential!, filled(nx - 1), K, V, w)
    misfit(pmsg, _potential!, filled(nx), draw(Xoshiro(1), T, nx + 1, r), V, w)
    misfit(pmsg, _potential!, filled(nx), K, draw(Xoshiro(1), T, nv + 1, r), w)
    misfit(pmsg, _potential!, filled(nx), K, draw(Xoshiro(1), T, nv, r - 1), w)
    misfit(pmsg, _potential!, filled(nx - 1), X, S, V, w)
    misfit(pmsg, _potential!, filled(nx), draw(Xoshiro(1), T, nx - 1, r), S, V, w)
    misfit(pmsg, _potential!, filled(nx), X, draw(Xoshiro(1), T, r, r + 1), V, w)
    misfit(pmsg, _potential!, filled(nx), X, S, draw(Xoshiro(1), T, nv + 1, r), w)
    misfit(pmsg, _potential!, filled(nx), X, S, draw(Xoshiro(1), T, nv, r + 1), w)

    # an output that shares memory with an input: an ArgumentError before any write
    # the whole message of the guard, which names the output and the input that it shares
    # memory with
    function aliased(f!, out, input, args...)
        pattern = Regex("^ArgumentError: $(nameof(f!)): the output $out shares memory " *
                        "with the input $input\$")
        @test_throws pattern f!(args...)
    end
    Kc, Lc, Sc = copy(K), copy(L), copy(S)
    aliased(_kfield!, "K̇", "K", Kc, Kc, V, w)
    aliased(_kfield!, "K̇", "K", Kc, Kc, V, w, ϕ)
    aliased(_lfield!, "L̇", "L", Lc, X, Lc, w)
    aliased(_lfield!, "L̇", "L", Lc, X, Lc, w, ϕ)
    aliased(_sfield!, "Ṡ", "S", Sc, X, Sc, V, w)
    aliased(_sfield!, "Ṡ", "S", Sc, X, Sc, V, w, ϕ)
    @test (Kc, Lc, Sc) == (K, L, S)
    # outputs that share memory with the factors of the other direction, at a square grid
    # where the sizes fit
    w3 = cached_problem(T, 3, 3, closure).w
    A3 = draw(Xoshiro(3), T, 3, 3)
    B3 = draw(Xoshiro(4), T, 3, 3)
    C3 = draw(Xoshiro(5), T, 3, 3)
    aliased(_kfield!, "K̇", "V", A3, B3, A3, w3)
    aliased(_lfield!, "L̇", "X", A3, A3, B3, w3)
    aliased(_sfield!, "Ṡ", "X", A3, A3, B3, C3, w3)
    aliased(_sfield!, "Ṡ", "V", A3, B3, C3, A3, w3)
    # an output that shares memory with the given ϕ, or the potential with a factor, through a
    # `Matrix` reshaped from the `Vector` where the lengths fit
    ϕ1 = draw(Xoshiro(8), T, nx)
    V1 = draw(Xoshiro(9), T, nv, 1)
    aliased(_kfield!, "K̇", "ϕ", reshape(ϕ1, nx, 1), draw(Xoshiro(10), T, nx, 1), V1, w, ϕ1)
    aliased(_sfield!, "Ṡ", "ϕ", reshape(ϕ1, r, r), X, S, V, w, ϕ1)
    aliased(_potential!, "ϕ", "K", ϕ1, reshape(ϕ1, nx, 1), V1, w)
    aliased(_potential!, "ϕ", "X", ϕ1, reshape(ϕ1, nx, 1), ones(T, 1, 1), V1, w)
    aliased(_potential!, "ϕ", "S", ϕ1, draw(Xoshiro(10), T, nx, r), reshape(ϕ1, r, r), V, w)
    ϕ3 = draw(Xoshiro(13), T, 3)
    aliased(_lfield!, "L̇", "ϕ", reshape(ϕ3, 3, 1), draw(Xoshiro(14), T, 3, 1),
        draw(Xoshiro(15), T, 3, 1), w3, ϕ3)
    @test ϕ1 == draw(Xoshiro(8), T, nx)
    @test ϕ3 == draw(Xoshiro(13), T, 3)

    # rank zero: the empty output, and a zero potential
    X0, S0, V0, K0, L0 = factors(T, nx, nv, 0, 1)
    @test size(written(_kfield!, similar(K0), K0, V0, w)) == (nx, 0)
    @test size(written(_lfield!, similar(L0), X0, L0, w)) == (nv, 0)
    @test size(written(_sfield!, similar(S0), X0, S0, V0, w)) == (0, 0)
    @test size(written(_kfield!, similar(K0), K0, V0, w, ϕ)) == (nx, 0)
    @test size(written(_lfield!, similar(L0), X0, L0, w, ϕ)) == (nv, 0)
    @test size(written(_sfield!, similar(S0), X0, S0, V0, w, ϕ)) == (0, 0)
    @test written(_potential!, filled(nx), K0, V0, w) == zeros(T, nx)
    @test written(_potential!, filled(nx), X0, S0, V0, w) == zeros(T, nx)

    # zero factors: an exactly zero field and potential, also at a given ϕ
    Z = zero
    @test all(==(0), written(_kfield!, filled(nx, r), Z(K), Z(V), w))
    @test all(==(0), written(_lfield!, filled(nv, r), Z(X), Z(L), w))
    @test all(==(0), written(_sfield!, filled(r, r), Z(X), Z(S), Z(V), w))
    @test all(==(0), written(_kfield!, filled(nx, r), Z(K), Z(V), w, ϕ))
    @test all(==(0), written(_lfield!, filled(nv, r), Z(X), Z(L), w, ϕ))
    @test all(==(0), written(_sfield!, filled(r, r), Z(X), Z(S), Z(V), w, ϕ))
    @test all(==(0), written(_potential!, filled(nx), Z(K), Z(V), w))
    @test all(==(0), written(_potential!, filled(nx), Z(X), Z(S), Z(V), w))

    # a non-finite entry propagates, without an error
    for bad in (T(NaN), T(Inf))
        Kb, Lb, Sb = copy(K), copy(L), copy(S)
        Kb[3, 2] = Lb[5, 1] = Sb[2, 3] = bad
        @test any(!isfinite, written(_kfield!, similar(K), Kb, V, w))
        @test any(!isfinite, written(_kfield!, similar(K), Kb, V, w, ϕ))
        @test any(!isfinite, written(_lfield!, similar(L), X, Lb, w))
        @test any(!isfinite, written(_lfield!, similar(L), X, Lb, w, ϕ))
        @test any(!isfinite, written(_sfield!, similar(S), X, Sb, V, w))
        @test any(!isfinite, written(_sfield!, similar(S), X, Sb, V, w, ϕ))
        @test any(!isfinite, written(_potential!, similar(ϕ), Kb, V, w))
        @test any(!isfinite, written(_potential!, similar(ϕ), X, Sb, V, w))
    end

    # another element type has no method
    U = T === Float32 ? Float64 : Float32
    @test_throws r"^MethodError: no method matching _kfield!\(" _kfield!(
        U.(K), U.(K), U.(V), w)
end

@testset "the workspace" begin
    for T in (Float64, Float32)
        nx, nv, r = 16, 24, 4
        xd = (zero(T), T(4π))
        dist = GridDistribution(zeros(T, nx, nv), xd, (T(-6), T(6)))
        dist.values .= (1 .+ T(0.3) .* cos.(dist.x ./ 2)) .* exp.(-dist.v' .^ 2 ./ 2) .+
                       T(0.2) .* sin.(dist.x) .* dist.v' .* exp.(-(dist.v' .- 1) .^ 2)
        G = VlasovPoisson(dist, Potential(FFTWBasis(xd, nx))).work
        d = LowRankDistribution(dist, r)

        w1 = LowRankFields1D1V(Arakawa(nx, nv, step(dist.x), step(dist.v)), G, dist.v)
        w2 = LowRankFields1D1V(GridFactorSpace(dist), G)
        w3 = LowRankFields1D1V(d, G)
        @test w1.kinetic == collect(dist.v) .^ 2 ./ 2
        @test eltype(w1.kinetic) === T
        X, S, V = d.X, d.S, d.V
        fields(w) = (kfield(X * S, V, w), lfield(X, V * S', w), sfield(X, S, V, w))
        @test fields(w1) == fields(w2) == fields(w3)
        @test all(norm.(fields(w1)) .> 0)

        a = Arakawa(nx, nv, step(dist.x), step(dist.v))
        gmsg(sz) = Regex("^DimensionMismatch: LowRankFields1D1V on a 16 × 24 grid takes G of " *
                         "size \\(16, 16\\); got \\($(sz[1]), $(sz[2])\\)\$")
        @test_throws gmsg((17, 17)) LowRankFields1D1V(a, zeros(T, nx + 1, nx + 1), dist.v)
        @test_throws gmsg((16, 17)) LowRankFields1D1V(a, zeros(T, nx, nx + 1), dist.v)
        @test_throws r"^DimensionMismatch: LowRankFields1D1V on a 16 × 24 grid takes 24 velocity nodes; got 25$" LowRankFields1D1V(
            a, G, range(T(-6), T(6); length = nv + 1))
    end
end

@testset "the bounded workspace, $T" for T in (Float64, Float32)
    nx, nv, r = 16, 24, 4
    xd = (zero(T), T(4π))
    dist = GridDistribution(zeros(T, nx, nv), xd, (T(-6), T(6)))
    dist.values .= (1 .+ T(0.3) .* cos.(dist.x ./ 2)) .* exp.(-dist.v' .^ 2 ./ 2) .+
                   T(0.2) .* sin.(dist.x) .* dist.v' .* exp.(-(dist.v' .- 1) .^ 2)
    G = VlasovPoisson(dist, Potential(FFTWBasis(xd, nx))).work
    d = LowRankDistribution(dist, r)
    a = Arakawa(nx, nv, step(dist.x), step(dist.v))
    space = GridFactorSpace(dist)
    bounded = BoundedVelocityClosure()
    periodic = PeriodicVelocityClosure()

    # factors whose end rows of V are O(1), where the two closures differ by O(1): the end rows
    # of the fitted V are at round-off, as f is at ±6, and the fields need no orthonormal V
    X, S, V = d.X, d.S, copy(d.V)
    V[1, :] .= T.(1:r) ./ r
    V[nv, :] .= -T.(r:-1:1) ./ (2r)
    fields(w) = (kfield(X * S, V, w), lfield(X, V * S', w), sfield(X, S, V, w),
        potential(X, S, V, w))

    w1 = LowRankFields1D1V(a, G, dist.v; closure = bounded)
    w2 = LowRankFields1D1V(space, G; closure = bounded)
    w3 = LowRankFields1D1V(d, G; closure = bounded)
    @test w1.closure === w2.closure === w3.closure === bounded
    @test eltype(w1.kinetic) === T
    fw1 = fields(w1)
    @test all(arr -> eltype(arr) === T, fw1)
    @test fw1 == fields(w2) == fields(w3)

    p1 = LowRankFields1D1V(a, G, dist.v)
    p2 = LowRankFields1D1V(space, G)
    p3 = LowRankFields1D1V(d, G)
    @test p1.closure === p2.closure === p3.closure === periodic
    @test fields(p1) == fields(p2) == fields(p3) ==
          fields(LowRankFields1D1V(a, G, dist.v; closure = periodic))
    # each of the four fields differs between the closures far beyond round-off
    @test all(norm.(fields(p1) .- fields(w1)) .> 1000 * eps(T) .* norm.(fields(p1)))

    # the guard's own message, which names the constructor
    tmsg = r"^TypeError: in LowRankFields1D1V, in keyword closure, expected VlasovMethods\.VelocityClosure, got a value of type Symbol$"
    @test_throws tmsg LowRankFields1D1V(a, G, dist.v; closure = :bounded)
    @test_throws tmsg LowRankFields1D1V(space, G; closure = :bounded)
    omsg = r"^TypeError: in LowRankFields1D1V, in keyword closure, expected Union\{.*\}, got a value of type .*OtherClosure$"
    @test_throws omsg LowRankFields1D1V(a, G, dist.v; closure = OtherClosure())
    @test_throws omsg LowRankFields1D1V(space, G; closure = OtherClosure())
    @test_throws omsg LowRankFields1D1V(d, G; closure = OtherClosure())
end

@testset "allocations of the bounded fields, $T" for T in (Float64, Float32)
    # skipped where a run forces `--check-bounds=yes`, and under coverage instrumentation, as
    # the allocation testset of the periodic fields is
    if Base.JLOptions().check_bounds != 1 && Base.JLOptions().code_coverage == 0
        for (nx, nv) in ((64, 128), (512, 1024)), r in (4, 8)

            xd = (zero(T), T(4π))
            dist = GridDistribution(zeros(T, nx, nv), xd, (T(-6), T(6)))
            model = VlasovPoisson(dist, Potential(FFTWBasis(xd, nx)))
            a = Arakawa(nx, nv, step(dist.x), step(dist.v))
            w = LowRankFields1D1V(a, model.work, dist.v; closure = BoundedVelocityClosure())
            X, S, V, K, L = factors(T, nx, nv, r, 1)
            ϕ = draw(Xoshiro(2), T, nx)
            # an nx × nv array breaks the bound at (512, 1024)
            bound = 32 * (nx + nv) * r * sizeof(T) + 16384

            @test min_allocated(_kfield!, similar(K), K, V, w) ≤ bound
            @test min_allocated(_lfield!, similar(L), X, L, w) ≤ bound
            @test min_allocated(_sfield!, similar(S), X, S, V, w) ≤ bound
            @test min_allocated(_kfield!, similar(K), K, V, w, ϕ) ≤ bound
            @test min_allocated(_lfield!, similar(L), X, L, w, ϕ) ≤ bound
            @test min_allocated(_sfield!, similar(S), X, S, V, w, ϕ) ≤ bound
            @test min_allocated(_potential!, similar(ϕ), K, V, w) ≤ bound
            @test min_allocated(_potential!, similar(ϕ), X, S, V, w) ≤ bound
            (nx, nv, r) == (512, 1024, 4) && @test bound < nx * nv * sizeof(T)
        end
    end
end

# The workspaces of the zero-byte evaluation. Each result is compared with the allocating
# reference fields `reference_kfield!` and its twins of
# `test/helpers/reference_lowrank_path.jl`, by `agree`: the two compile apart, so FMA contraction
# and the order of a sum may differ by a few ulp, and `8 * eps(T)` in norm admits that. Each
# allocation check runs through a barrier of `test/helpers/allocation_barriers.jl` of the call's
# arity, which calls once to warm and takes the minimum of five warm readings via `min_allocated`.
# Coverage instrumentation changes the compiled code, so the byte counts are skipped under it, as
# in the other test files.

# the cubic spline workspace of fixture A of `test/lowrank/spline_parity.jl`, 16 × 29 cells of
# [0, 4π) × [-7.5, 7.5], with the x-mesh `xmesh`
function spline_workspace(T; xmesh = UniformMesh)
    xb = PeriodicBSplineBasis(xmesh(16, zero(T) .. T(4π)), 3)
    vb = BSplineBasis(UniformMesh(29, T(-7.5) .. T(7.5)), 3, Free())
    return SplineLowRankFields1D1V(SplineFactorSpace(xb, vb))
end

# the grid workspaces of the two closures on 16 × 24 nodes, nx ≠ nv and hx ≠ hv, and the spline
# workspace
function workspaces(T)
    return (
        cached_problem(T, 16, 24).w, cached_problem(T, 16, 24, BoundedVelocityClosure()).w,
        spline_workspace(T))
end

dims(w::LowRankFields1D1V) = (w.arakawa.nx, w.arakawa.nv)
dims(w::SplineLowRankFields1D1V) = size(w.space)

# the K-, L- and S-field, their references and an output of the right size, with the arguments
# that precede the workspace
function field_calls(X, S, V, K, L)
    return ((_kfield!, reference_kfield!, similar(K), (K, V)),
        (_lfield!, reference_lfield!, similar(L), (X, L)),
        (_sfield!, reference_sfield!, similar(S), (X, S, V)))
end

# the barrier of the arity of the call
barrier(f, a, b, c, d) = _alloc4(f, a, b, c, d)
barrier(f, a, b, c, d, e) = _alloc5(f, a, b, c, d, e)
barrier(f, a, b, c, d, e, g) = _alloc6(f, a, b, c, d, e, g)
barrier(f, a, b, c, d, e, g, h) = _alloc_save(f, a, b, c, d, e, g, h)
barrier(f, a, b, c, d, e, g, h, k) = _alloc8(f, a, b, c, d, e, g, h, k)

counted() = Base.JLOptions().code_coverage == 0

# a NaN wherever the reference has one, and the other entries in agreement with it
function agree_finite(a, b)
    size(a) == size(b) && isnan.(a) == isnan.(b) || return false
    keep = .!isnan.(a)
    return agree(a[keep], b[keep])
end

@testset "the warm fields allocate nothing and agree with the reference, $T" for T in (Float64,
    Float32)
    @info "the zero-byte assertions of the low-rank fields run with check_bounds = " *
          "$(Base.JLOptions().check_bounds)"
    r = 4
    for w in workspaces(T)
        nx, nv = dims(w)
        X, S, V, K, L = factors(T, nx, nv, r, 1)
        ϕ = draw(Xoshiro(2), T, nx)
        for (f!, ref!, out, args) in field_calls(X, S, V, K, L), extra in ((), (ϕ,))

            expected = ref!(similar(out), args..., w, extra...)
            first = f!(similar(out), args..., w, extra...)
            @test eltype(first) === T
            @test agree(first, expected)
            # the barrier calls repeatedly into one output: the final result must be the field,
            # not the sum of calls
            second = similar(out)
            bytes = barrier(f!, second, args..., w, extra...)
            counted() && @test bytes == 0
            @test agree(second, expected)
        end
    end
end

# Where a result cancels far below its terms, `agree` would compare a few ulp of the terms with a
# result far below them. `within_terms` compares to 8 eps(T) of the size of the terms, `terms`.
# The grid fields contract through BLAS `mul!` in a different summation and factor order than
# their scalar references, so random draws that cancel below their terms differ by a few ulp of
# `terms` at every rank and are compared by `within_terms`.
function within_terms(a, b, terms)
    return size(a) == size(b) && norm(a .- b) ≤ 8 * eps(eltype(a)) * terms
end

# the size of the terms of the L-field, |factor| hx |X|² |L| max |h|, of the S-field,
# |factor| hx hv |X|² |S| |V|² max |h|, and of the K-field, |factor| hv |K| |V|² max |h|, with
# max |h| the sum of the largest |ϕ| and |kinetic|
function lterms(X, L, w, ϕ, kinetic)
    (; factor, hx) = w.arakawa
    return abs(factor) * hx * norm(X)^2 * norm(L) *
           (maximum(abs, ϕ) + maximum(abs, kinetic))
end
function sterms(X, S, V, w, ϕ, kinetic)
    return lterms(X, S, w, ϕ, kinetic) * w.arakawa.hv * norm(V)^2
end
function kterms(K, V, w, ϕ, kinetic = zero(eltype(ϕ)))
    return abs(w.arakawa.factor) * w.arakawa.hv * norm(K) * norm(V)^2 *
           (maximum(abs, ϕ) + maximum(abs, kinetic))
end

# the comparisons of the reassociated grid fields with their references, at every rank
function agree_bounded_kfield(result, expected, K, V, w, ϕ)
    return within_terms(result, expected, kterms(K, V, w, ϕ, w.kinetic))
end
function agree_bounded_lfield(result, expected, X, L, w, ϕ)
    return within_terms(result, expected, lterms(X, L, w, ϕ, w.kinetic))
end
function agree_kfield_potential(result, expected, K, V, w, ϕ)
    return within_terms(result, expected, kterms(K, V, w, ϕ))
end

# every array of the scratch of the grid workspace `w` at NaN, as a new array of unspecified
# contents may be: a field that reads an entry of its scratch before it writes it returns NaN
function poison!(w::LowRankFields1D1V{T}) where {T}
    foreach(a -> fill!(a, T(NaN)), values(w.scratch.vectors))
    foreach(a -> fill!(a, T(NaN)), values(w.scratch.matrices))
    return w
end

@testset "the bounded grid fields agree with the reference, $T" for T in (Float64, Float32)
    # ranks 0, 1 and r > 1 on a grid with nx ≠ nv; on nv = 3, the smallest grid that the bounded
    # workspace accepts, whose one unknown j = 2 has only end rows as neighbours, so that every
    # bounded field is zero; on nx = nv, where a scratch vector of length nv and one of length nx
    # under one key are one array; and on nv = 4, the smallest grid with a field that is not zero,
    # up to r = nv, where the nv × r copy of V or L and an r × r Gram matrix under one key are one
    # array
    for (nx, nv, ranks) in ((16, 24, (0, 1, 2, 3)), (5, 3, (0, 1, 2, 3)),
            (12, 12, (0, 1, 2, 3)), (7, 4, (0, 1, 2, 3, 4))),
        r in ranks, seed in SEEDS
        w = cached_problem(T, nx, nv, BoundedVelocityClosure()).w
        X, S, V, K, L = factors(T, nx, nv, r, seed)
        given = draw(Xoshiro(100 + seed), T, nx)
        for (f!, ref!, out, args) in field_calls(X, S, V, K, L), extra in ((), (given,))

            # a warm call, and the call on a scratch at NaN
            f!(similar(out), args..., w, extra...)
            result = f!(similar(out), args..., poison!(w), extra...)
            expected = ref!(similar(out), args..., w, extra...)
            @test eltype(result) === T
            if f! === _kfield!
                ϕ = isempty(extra) ? potential(K, V, w) : given
                @test agree_bounded_kfield(result, expected, K, V, w, ϕ)
            elseif f! === _lfield!
                ϕ = isempty(extra) ? potential(X, L, w) : given
                @test agree_bounded_lfield(result, expected, X, L, w, ϕ)
            else
                ϕ = isempty(extra) ? potential(X, S, V, w) : given
                @test within_terms(result, expected, sterms(X, S, V, w, ϕ, w.kinetic))
            end
        end
    end
end

@testset "the bounded grid fields read no end row of V and L, $T" for T in (Float64, Float32)
    nx, nv, r = 16, 24, 4
    w = cached_problem(T, nx, nv, BoundedVelocityClosure()).w
    for seed in SEEDS, extra in ((), (draw(Xoshiro(100 + seed), T, nx),))

        X, S, V, K, L = factors(T, nx, nv, r, seed)
        # rows 1 and nv of V and L at NaN, and then at 1e3
        results = map((T(NaN), T(1e3))) do value
            Ve, Le = copy(V), copy(L)
            Ve[[1, nv], :] .= value
            Le[[1, nv], :] .= value
            return map(field_calls(X, S, Ve, K, Le)) do (f!, ref!, out, args)
                result = f!(similar(out), args..., w, extra...)
                @test eltype(result) === T
                @test all(isfinite, result)
                expected = ref!(similar(out), args..., w, extra...)
                if f! === _kfield!
                    ϕ = isempty(extra) ? potential(K, V, w) : extra[1]
                    @test agree_bounded_kfield(result, expected, K, V, w, ϕ)
                elseif f! === _lfield!
                    ϕ = isempty(extra) ? potential(X, L, w) : extra[1]
                    @test agree_bounded_lfield(result, expected, X, L, w, ϕ)
                else
                    ϕ = isempty(extra) ? potential(X, S, V, w) : extra[1]
                    @test within_terms(result, expected, sterms(X, S, V, w, ϕ, w.kinetic))
                end
                return result
            end
        end
        @test results[1] == results[2]
        # the L-field, second of the calls, at both values
        @test iszero(results[1][2][[1, nv], :])
        @test iszero(results[2][2][[1, nv], :])
    end
end

@testset "the potential-only fields agree with their references, $T" for T in (Float64, Float32)
    nx, nv = 16, 24
    w = cached_problem(T, nx, nv).w
    # the K-twin is compared by `agree_kfield_potential`, the L- and S-twins by `within_terms`
    zero_kinetic = zeros(T, nv)
    for r in (0, 1, 2, 4), seed in SEEDS

        X, S, V, K, L = factors(T, nx, nv, r, seed)
        ϕ = draw(Xoshiro(100 + seed), T, nx)
        for (f!, ref!, out, args, same) in (
            (_kfield_potential!, reference_kfield_potential!, similar(K), (K, V),
            (a, b) -> agree_kfield_potential(a, b, K, V, w, ϕ)),
            (_lfield_potential!, reference_lfield_potential!, similar(L), (X, L),
            (a, b) -> within_terms(a, b, lterms(X, L, w, ϕ, zero_kinetic))),
            (_sfield_potential!, reference_sfield_potential!, similar(S), (X, S, V),
            (a, b) -> within_terms(a, b, sterms(X, S, V, w, ϕ, zero_kinetic))))
            expected = ref!(similar(out), args..., w, ϕ)
            result = written(f!, similar(out), args..., w, ϕ)
            @test eltype(result) === T
            @test same(result, expected)
            # the barrier calls repeatedly into one output: the final result must be the field,
            # also on a scratch at NaN
            second = similar(out)
            bytes = barrier(f!, second, args..., poison!(w), ϕ)
            counted() && @test bytes == 0
            @test same(second, expected)
        end
    end

    # the bounded closure: each twin's own ArgumentError, before any write
    wb = cached_problem(T, nx, nv, BoundedVelocityClosure()).w
    X, S, V, K, L = factors(T, nx, nv, 4, 1)
    ϕ = draw(Xoshiro(2), T, nx)
    sentinel = T(12345)
    for (f!, out, args) in ((_kfield_potential!, fill(sentinel, nx, 4), (K, V)),
        (_lfield_potential!, fill(sentinel, nv, 4), (X, L)),
        (_sfield_potential!, fill(sentinel, 4, 4), (X, S, V)))
        pattern = Regex("^ArgumentError: $(nameof(f!)) requires PeriodicVelocityClosure; " *
                        "got .*BoundedVelocityClosure\$")
        @test_throws pattern f!(out, args..., wb, ϕ)
        @test all(==(sentinel), out)
    end
end

@testset "the reassociated fields on draws of rank 2 that cancel, $T" for T in (Float64, Float32)
    # draws, of a scan over the seeds 1:300, on which the potential-only K-field and the bounded
    # L-field at ϕ = 0 are below a hundredth of their terms, so that the order of the products
    # shows beyond `agree`
    nx, nv, r = 16, 24, 2
    w = cached_problem(T, nx, nv).w
    for seed in (8, 22, 164)
        X, S, V, K, L = factors(T, nx, nv, r, seed)
        ϕ = draw(Xoshiro(100 + seed), T, nx)
        expected = reference_kfield_potential!(similar(K), K, V, w, ϕ)
        result = written(_kfield_potential!, similar(K), K, V, w, ϕ)
        @test eltype(result) === T
        @test norm(expected) ≤ kterms(K, V, w, ϕ) / 100
        @test agree_kfield_potential(result, expected, K, V, w, ϕ)
    end
    wb = cached_problem(T, nx, nv, BoundedVelocityClosure()).w
    X, S, V, K, L = factors(T, nx, nv, r, 126)
    ϕ = zeros(T, nx)
    expected = reference_lfield!(similar(L), X, L, wb, ϕ)
    result = written(_lfield!, similar(L), X, L, wb, ϕ)
    @test eltype(result) === T
    @test norm(expected) ≤ lterms(X, L, wb, ϕ, wb.kinetic) / 100
    @test agree_bounded_lfield(result, expected, X, L, wb, ϕ)
end

@testset "the contract of the fields on their workspaces, $T" for T in (Float64, Float32)
    U = T === Float32 ? Float64 : Float32
    r = 4
    for w in workspaces(T)
        nx, nv = dims(w)
        X, S, V, K, L = factors(T, nx, nv, r, 1)
        ϕ = draw(Xoshiro(2), T, nx)
        for extra in ((), (ϕ,))
            # rank zero: the empty output, with no byte once warm
            X0, S0, V0, K0, L0 = factors(T, nx, nv, 0, 1)
            for (f!, _, out, args) in field_calls(X0, S0, V0, K0, L0)
                @test size(f!(out, args..., w, extra...)) == size(out)
                counted() && @test barrier(f!, out, args..., w, extra...) == 0
            end

            # one NaN in the state factor of each field, and the state factor scaled by 3e8 and
            # by 3e-8, which are not powers of 2
            for (f!, ref!, out, args) in field_calls(X, S, V, K, L)
                state = f! === _kfield! ? 1 : 2
                for change in (A -> (B = copy(A); B[2, 1] = T(NaN); B), A -> T(3e8) .* A,
                    A -> T(3e-8) .* A)
                    changed = Base.setindex(args, change(args[state]), state)
                    a = f!(similar(out), changed..., w, extra...)
                    @test agree_finite(a, ref!(similar(out), changed..., w, extra...))
                end
            end

            # an output that is the state factor: the ArgumentError of the guard, before any
            # write
            names = Dict(_kfield! => ("K̇", "K"), _lfield! => ("L̇", "L"), _sfield! =>
                ("Ṡ", "S"))
            for (f!, _, out, args) in field_calls(X, S, V, K, L)
                state = f! === _kfield! ? 1 : 2
                outname, input = names[f!]
                pattern = Regex("^ArgumentError: $(nameof(f!)): the output $outname shares " *
                                "memory with the input $input\$")
                aliased = copy(args[state])
                calledwith = Base.setindex(args, aliased, state)
                @test_throws pattern f!(aliased, calledwith..., w, extra...)
                @test aliased == args[state]
            end

            # factors of another element type: no method, because the field methods take the
            # `Matrix{T}` of the workspace's T
            for (f!, _, out, args) in field_calls(X, S, V, K, L)
                nomethod = Regex("^MethodError: no method matching " *
                                 "(VlasovMethods\\.)?$(nameof(f!))\\(")
                @test_throws nomethod f!(U.(out), map(a -> U.(a), args)..., w, extra...)
            end
        end
    end
end

@testset "calls that alternate between ranks allocate nothing on the third" begin
    T = Float64
    n_samples = 5
    for make_w in (
        () -> problem(T, 16, 24, PeriodicVelocityClosure()).w, () -> spline_workspace(T))
        ws = [make_w() for _ in 1:(n_samples + 1)]
        nx, nv = dims(ws[1])
        ϕ = draw(Xoshiro(2), T, nx)
        calls = [(similar(K), K, V)
                 for (_, _, V, K, _) in (factors(T, nx, nv, r, r) for r in (12, 23, 12))]
        for w in ws
            for (out, K, V) in calls[1:2]
                _kfield!(out, K, V, w, ϕ)
            end
        end
        out3, K3, V3 = calls[3]
        idx = Ref(0)
        bytes = min_allocated(n_samples,
            (out, K, V, ws_vec, i, ϕ) -> _kfield!(out, K, V, ws_vec[i[] += 1], ϕ),
            out3, K3, V3, ws, idx, ϕ)
        counted() && @test bytes == 0
        w = ws[end]
        for (out, K, V) in calls
            @test agree(_kfield!(out, K, V, w, ϕ), reference_kfield!(
                similar(K), K, V, w, ϕ))
        end
    end
end

@testset "the spline fields on a non-uniform periodic x-mesh agree with the reference" begin
    # The PoissonSolvers solve of a periodic basis on a non-uniform mesh allocates in its sparse
    # Cholesky factor, so no byte count is asserted here.
    T = Float64
    w = spline_workspace(T; xmesh = GradedMesh)
    @test !(w.space.xbasis.mesh isa UniformMesh)
    nx, nv = dims(w)
    _, _, V, K, _ = factors(T, nx, nv, 4, 3)
    ϕ = draw(Xoshiro(4), T, nx)
    @test agree(_kfield!(similar(K), K, V, w), reference_kfield!(similar(K), K, V, w))
    @test agree(_kfield!(similar(K), K, V, w, ϕ), reference_kfield!(similar(K), K, V, w, ϕ))
end

@testset "the blocks of the fields, $T" for T in (Float64, Float32)
    for w in (cached_problem(T, 16, 24).w, spline_workspace(T))
        nx, nv = dims(w)
        ϕ = draw(Xoshiro(2), T, nx)
        # the ranges of the parity step: the last 16 of 23 columns, the last 6 of 12, and a
        # 7 × 16 block of the S-field
        for (r, cols, rows) in ((23, 8:23, 1:7), (12, 7:12, 1:7))
            X, S, V, K, L = factors(T, nx, nv, r, r)
            for (f!, ref!, args, field) in (
                (_kfield!, reference_kfield!, (K, V), K),
                (_lfield!, reference_lfield!, (X, L), L),
                (_kfield_potential!, reference_kfield_potential!, (K, V), K),
                (_lfield_potential!, reference_lfield_potential!, (X, L), L))
                whole = ref!(similar(field), args..., w, ϕ)
                out = Matrix{T}(undef, size(field, 1), length(cols))
                @test f!(out, args..., w, ϕ, cols) === out
                @test eltype(out) === T
                @test agree(out, whole[:, cols])
                if w isa LowRankFields1D1V
                    @test agree(
                        f!(similar(out), args..., poison!(w), ϕ, cols), whole[:, cols])
                end
                counted() && @test barrier(f!, out, args..., w, ϕ, cols) == 0
            end
            for (f!, ref!) in ((_sfield!, reference_sfield!),
                (_sfield_potential!, reference_sfield_potential!))
                whole = ref!(similar(S), X, S, V, w, ϕ)
                out = Matrix{T}(undef, length(rows), length(cols))
                @test f!(out, X, S, V, w, ϕ, rows, cols) === out
                @test agree(out, whole[rows, cols])
                if w isa LowRankFields1D1V
                    @test agree(
                        f!(similar(out), X, S, V, poison!(w), ϕ, rows, cols),
                        whole[rows, cols])
                end
                counted() && @test barrier(f!, out, X, S, V, w, ϕ, rows, cols) == 0
            end
        end

        # the edges: an empty range, a range past r, an output of another size
        r = 12
        X, S, V, K, L = factors(T, nx, nv, r, 1)
        sentinel = T(12345)
        @test size(_kfield!(zeros(T, nx, 0), K, V, w, ϕ, 1:0)) == (nx, 0)
        @test size(_lfield!(zeros(T, nv, 0), X, L, w, ϕ, 5:4)) == (nv, 0)
        @test size(_sfield!(zeros(T, 0, 3), X, S, V, w, ϕ, 1:0, 1:3)) == (0, 3)
        @test size(_sfield_potential!(zeros(T, 3, 0), X, S, V, w, ϕ, 1:3, 4:3)) == (3, 0)
        # an empty range is no range of columns, wherever it starts
        @test size(_kfield!(zeros(T, nx, 0), K, V, w, ϕ, 0:-1)) == (nx, 0)
        @test size(_sfield!(zeros(T, 0, 2), X, S, V, w, ϕ, 20:19, 1:2)) == (0, 2)
        counted() && @test barrier(_kfield!, zeros(T, nx, 0), K, V, w, ϕ, 1:0) == 0
        for cols in (10:13, 0:3)
            out = fill(sentinel, nx, length(cols))
            @test_throws Regex("^ArgumentError: _kfield!: the columns $cols lie outside 1:12\$") _kfield!(
                out, K, V, w, ϕ, cols)
            @test all(==(sentinel), out)
            out = fill(sentinel, nv, length(cols))
            @test_throws Regex("^ArgumentError: _lfield_potential!: the columns $cols lie " *
                               "outside 1:12\$") _lfield_potential!(out, X, L, w, ϕ, cols)
            @test all(==(sentinel), out)
            out = fill(sentinel, 2, length(cols))
            @test_throws Regex("^ArgumentError: _sfield!: the columns $cols lie outside " *
                               "1:12\$") _sfield!(out, X, S, V, w, ϕ, 1:2, cols)
            @test all(==(sentinel), out)
            out = fill(sentinel, length(cols), 2)
            @test_throws Regex("^ArgumentError: _sfield!: the rows $cols lie outside " *
                               "1:12\$") _sfield!(out, X, S, V, w, ϕ, cols, 1:2)
            @test all(==(sentinel), out)
        end
        out = fill(sentinel, nx, 5)
        @test_throws r"^DimensionMismatch: _kfield! writes a block of size \(16, 4\); got an output of size \(16, 5\)$" _kfield!(
            out, K, V, w, ϕ, 1:4)
        @test all(==(sentinel), out)
        out = fill(sentinel, 4, 4)
        @test_throws r"^DimensionMismatch: _sfield_potential! writes a block of size \(3, 4\); got an output of size \(4, 4\)$" _sfield_potential!(
            out, X, S, V, w, ϕ, 1:3, 1:4)
        @test all(==(sentinel), out)
        # an output that is an input of the block
        K0, S0 = copy(K), copy(S)
        @test_throws r"^ArgumentError: _kfield!: the output K̇ shares memory with the input K$" _kfield!(
            K, K, V, w, ϕ, 1:r)
        @test K == K0
        @test_throws r"^ArgumentError: _sfield_potential!: the output Ṡ shares memory with the input S$" _sfield_potential!(
            S, X, S, V, w, ϕ, 1:r, 1:r)
        @test S == S0
    end

    # the bounded grid closure has no blocks, as it has no potential-only fields
    w = cached_problem(T, 16, 24, BoundedVelocityClosure()).w
    X, S, V, K, L = factors(T, 16, 24, 4, 1)
    ϕ = draw(Xoshiro(2), T, 16)
    bmsg(name) = Regex("^ArgumentError: $name of a block requires PeriodicVelocityClosure; " *
                       "got .*BoundedVelocityClosure\$")
    @test_throws bmsg("_kfield!") _kfield!(zeros(T, 16, 2), K, V, w, ϕ, 1:2)
    @test_throws bmsg("_lfield!") _lfield!(zeros(T, 24, 2), X, L, w, ϕ, 1:2)
    @test_throws bmsg("_sfield!") _sfield!(zeros(T, 2, 2), X, S, V, w, ϕ, 1:2, 1:2)
    @test_throws bmsg("_kfield_potential!") _kfield_potential!(
        zeros(T, 16, 2), K, V, w, ϕ, 1:2)
    @test_throws bmsg("_lfield_potential!") _lfield_potential!(
        zeros(T, 24, 2), X, L, w, ϕ, 1:2)
    @test_throws bmsg("_sfield_potential!") _sfield_potential!(
        zeros(T, 2, 2), X, S, V, w, ϕ, 1:2, 1:2)
end

@testset "shifted-matrix and row-scaling helpers, $T" for T in (Float64, Float32)
    rng = Xoshiro(42)
    for (n, r) in ((1, 3), (7, 4), (7, 0))
        Y = draw(rng, T, n, r)
        u = draw(rng, T, n)
        for s in (-1, 0, 1)
            buf = fill(T(NaN), n, r)
            Ys = VM._shifted_matrix!(buf, Y, s)
            expected = Y[mod1.((1:n) .+ s, n), :]
            @test Ys == expected
            if s == 0
                @test Ys === Y
            else
                @test Ys === buf
            end
        end
        Z = fill(T(NaN), n, r)
        @test VM._scale_rows!(Z, Y, u) === Z
        @test Z == u .* Y
        out0 = draw(rng, T, n, r)
        out = copy(out0)
        @test VM._add_scaled_rows!(out, u, Y) === out
        @test isapprox(out, out0 .+ u .* Y; rtol = 8 * eps(T))
    end
end

@testset "the in-place inner products, $T" for T in (Float64, Float32)
    # a grid whose steps differ by a factor of 5, and the spline space of the fixture
    grid = GridFactorSpace(range(zero(T); step = T(0.1), length = 16),
        range(T(-6); step = T(0.5), length = 24))
    @test step(grid.v) / step(grid.x) ≈ 5
    for space in (grid, spline_workspace(T).space)
        nx, nv = size(space)
        for (inner!, inner, n) in ((VM._inner_x!, VM.inner_x, nx), (
            VM._inner_v!, VM.inner_v, nv))
            A, B = draw(Xoshiro(5), T, n, 3), draw(Xoshiro(6), T, n, 4)
            C, W = Matrix{T}(undef, 3, 4), Matrix{T}(undef, n, 4)
            @test inner!(C, space, A, B, W) === C
            @test eltype(C) === T
            @test agree(C, inner(space, A, B))
            counted() && @test barrier(inner!, C, space, A, B, W) == 0
            @test agree(C, inner(space, A, B))
            # a factor of another number of rows, each of the two
            Bad = draw(Xoshiro(7), T, n + 1, 4)
            @test_throws Regex("^DimensionMismatch: a factor of $(n + 1) rows on the") inner!(
                C, space, A, Bad, Matrix{T}(undef, n + 1, 4))
            @test_throws Regex("^DimensionMismatch: a factor of $(n + 1) rows on the") inner!(
                Matrix{T}(undef, 4, 4), space, Bad, B, W)
        end
    end
end

@testset "the buffer store of the workspaces, $T" for T in (Float64, Float32)
    for w in (cached_problem(T, 16, 24).w, spline_workspace(T))
        nx, nv = dims(w)
        # two keys at one size, one key at two sizes, and the vector and pivot forms
        a34 = VM._buffer!(w, :a, 3, 4)
        b34 = VM._buffer!(w, :b, 3, 4)
        a43 = VM._buffer!(w, :a, 4, 3)
        a5, b5, a6 = VM._buffer!(w, :a, 5), VM._buffer!(w, :b, 5), VM._buffer!(w, :a, 6)
        a12 = VM._buffer!(w, :a, 12)
        p5, q5, p6 = VM._pivots!(w, :a, 5), VM._pivots!(w, :b, 5), VM._pivots!(w, :a, 6)
        arrays = (a34, b34, a43, a5, b5, a6, a12, p5, q5, p6)
        @test all(!Base.mightalias(x, y) for (i, x) in enumerate(arrays)
        for (j, y) in enumerate(arrays) if i < j)
        @test (typeof(a34), size(a34), size(a43)) == (Matrix{T}, (3, 4), (4, 3))
        @test (typeof(a5), size(a5), size(a6)) == (Vector{T}, (5,), (6,))
        @test (typeof(p5), size(p6)) == (Vector{Int}, (6,))

        # the same key and size give the same array, without a byte, after a request of
        # another size
        @test VM._buffer!(w, :a, 3, 4) === a34
        @test VM._buffer!(w, :a, 5) === a5
        @test VM._pivots!(w, :a, 5) === p5
        counted() &&
            @test min_allocated(w -> (VM._buffer!(w, :a, 4, 3); VM._buffer!(w, :a, 3, 4)),
                w) == 0
        counted() && @test _alloc_efield(VM._buffer!, w, :a, 5) == 0
        counted() && @test _alloc_efield(VM._pivots!, w, :a, 5) == 0

        # a field evaluation between two requests leaves a buffer as it was, also under the
        # names that the scratch of the fields uses
        r = 4
        named = [VM._buffer!(w, key, r, r) for key in (:M0, :Mk, :B, :D1)]
        nvec = [VM._buffer!(w, key, n) for (key, n) in ((:ϕ, nx), (:ρ, nx), (:b, nx))]
        foreach(x -> fill!(x, T(7)), (a34, named..., nvec...))
        X, S, V, K, L = factors(T, nx, nv, r, 1)
        _kfield!(similar(K), K, V, w)
        _lfield!(similar(L), X, L, w)
        _sfield!(similar(S), X, S, V, w)
        @test all(x -> all(==(T(7)), x), (a34, named..., nvec...))
        @test VM._buffer!(w, :a, 3, 4) === a34
    end
end
