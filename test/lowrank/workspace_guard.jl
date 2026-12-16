using LinearAlgebra: norm
using PoissonSolvers: FFTWBasis, Potential
using SimpleSplines: BSplineBasis, Free, GeneralMesh, PeriodicBSplineBasis, UniformMesh,
                     (..)
using Test
using VlasovMethods
using VlasovMethods: LowRankFields1D1V, SplineLowRankFields1D1V

const VM = VlasovMethods
const PRECISIONS = (Float64, Float32)

maxwellian(v) = exp(-v^2 / 2) / sqrt(oftype(v, 2π))

function caught(f)
    try
        f()
        return nothing
    catch e
        return e
    end
end

shown(e) = e === nothing ? "" : sprint(showerror, e)

function copy_state(Y::LowRankDistribution)
    LowRankDistribution(Y.space, copy(Y.X), copy(Y.S), copy(Y.V); nfixed = Y.nfixed)
end

function copy_state(Y::LowRankParityDistribution)
    LowRankParityDistribution(copy(Y.f0), copy_state(Y.plus), copy_state(Y.minus))
end

snapshot(Y::LowRankDistribution) = (copy(Y.X), copy(Y.S), copy(Y.V), Y.nfixed)
function snapshot(Y::LowRankParityDistribution)
    (copy(Y.f0), snapshot(Y.plus), snapshot(Y.minus))
end

function unchanged(Y::LowRankDistribution, s)
    isequal(Y.X, s[1]) && isequal(Y.S, s[2]) && isequal(Y.V, s[3]) && Y.nfixed == s[4]
end

function unchanged(Y::LowRankParityDistribution, s)
    isequal(Y.f0, s[1]) && unchanged(Y.plus, s[2]) && unchanged(Y.minus, s[3])
end

dense(Y::LowRankDistribution) = Y.X * Y.S * Y.V'
function dense(Y::LowRankParityDistribution)
    Y.plus.X * Y.plus.S * Y.plus.V' +
    Y.minus.X * Y.minus.S * Y.minus.V'
end

function eltypes_are(Y::LowRankDistribution, ::Type{T}) where {T}
    eltype(Y) === T && eltype(Y.X) === T && eltype(Y.S) === T && eltype(Y.V) === T
end

function eltypes_are(Y::LowRankParityDistribution, ::Type{T}) where {T}
    eltype(Y) === T && eltype(Y.f0) === T &&
        eltypes_are(Y.plus, T) && eltypes_are(Y.minus, T)
end

function grid_fixture(::Type{T}; nx = 8, nv = 16, xmax = T(4π),
        vd = (T(-6), T(6)), r = 4, closure = PeriodicVelocityClosure()) where {T}
    xd = (zero(T), T(xmax))
    dist = GridDistribution(zeros(T, nx, nv), xd, (T(vd[1]), T(vd[2])))
    dist.values .= [(1 + T(0.2) * cos(x / 2)) * maxwellian(v) * (1 + T(0.3) * v)
                    for x in dist.x, v in dist.v]
    model = VlasovPoisson(dist, Potential(FFTWBasis(xd, nx)))
    space = GridFactorSpace(dist)
    w = LowRankFields1D1V(space, model.work; closure)
    Y = LowRankDistribution(dist, r)
    Ypar = (vd[1] == -vd[2] && closure isa PeriodicVelocityClosure) ?
           LowRankParityDistribution(dist, (r, r)) : nothing
    return (; dist, space, w, Y, Ypar, G = model.work)
end

function spline_bases(::Type{T}; nxc = 8, nvc = 13, xmax = T(4π),
        vd = (T(-6), T(6)), xdeg = 3, vdeg = 3) where {T}
    xb = PeriodicBSplineBasis(UniformMesh(nxc, zero(T) .. T(xmax)), xdeg)
    vb = BSplineBasis(UniformMesh(nvc, T(vd[1]) .. T(vd[2])), vdeg, Free())
    return xb, vb
end

function spline_fixture(::Type{T}; nxc = 8, nvc = 13, xmax = T(4π),
        vd = (T(-6), T(6)), r = 4, xdeg = 3, vdeg = 3) where {T}
    xb, vb = spline_bases(T; nxc, nvc, xmax, vd, xdeg, vdeg)
    space = SplineFactorSpace(xb, vb)
    nx, nv = size(space)
    u = range(T(-1), T(1); length = nv)
    F = [exp(-8 * vj^2) *
         (1 + T(0.3) * cos(T(2π) * i / nx) + T(0.2) * vj * sin(T(2π) * i / nx))
         for i in 1:nx, vj in u]
    dist = TensorSplineDistribution(xb, vb, F)
    w = SplineLowRankFields1D1V(space)
    Y = LowRankDistribution(space, F, r)
    Ypar = (vd[1] == -vd[2]) ? LowRankParityDistribution(dist, (r, r)) : nothing
    return (; dist, space, w, Y, Ypar, xb, vb)
end

function all_lr_methods()
    return (
        ("BUG", BUG()),
        ("BUG", AugmentedBUG()),
        ("BUG", AugmentedBUG(1e-6; rmin = 1, rmax = 4)),
        ("BUG", MidpointBUG()),
        ("ProjectorSplitting", ProjectorSplitting(:lie)),
        ("ProjectorSplitting", ProjectorSplitting(:strang)),
        ("ImplicitMidpointSubsteps",
            ProjectorSplitting(:lie; substeps = ImplicitMidpointSubsteps())),
        ("ImplicitMidpointSubsteps",
            ProjectorSplitting(:strang; substeps = ImplicitMidpointSubsteps()))
    )
end

function allocations(f::F, args::Vararg{Any, N}) where {F, N}
    f(args...)
    return @allocated f(args...)
end

# Minimal custom field exercising ProjectorSplitting RK4's _lowrank_* extension seam
struct CustomLinearField{T}
    α::T
end

function VM._lowrank_kfield!(K̇, K, V, F::CustomLinearField, t)
    K̇ .= F.α .* K
    return K̇
end
function VM._lowrank_sfield!(Ṡ, X, S, V, F::CustomLinearField, t)
    Ṡ .= F.α .* S
    return Ṡ
end
function VM._lowrank_lfield!(L̇, X, L, F::CustomLinearField, t)
    L̇ .= F.α .* L
    return L̇
end
function VM._lowrank_lfield!(L̇, X, L, F::CustomLinearField, t, ϕ)
    L̇ .= F.α .* L
    return L̇
end
VM._lowrank_potential(X, S, V, ::CustomLinearField, t) = nothing
VM._lowrank_potential(X, L, ::CustomLinearField, t) = nothing

@testset "spline workspace: distinct equal space succeeds, $T" for T in PRECISIONS
    fx = spline_fixture(T)
    xb2, vb2 = spline_bases(T)
    space2 = SplineFactorSpace(xb2, vb2)
    @test space2 !== fx.space
    w2 = SplineLowRankFields1D1V(space2)
    τ = T(1e-4)

    for (_, method) in all_lr_methods()
        Y = copy_state(fx.Y)
        f0 = dense(Y)
        @test lowrank_step!(Y, method, w2, zero(T), τ) === Y
        @test eltypes_are(Y, T)
        @test norm(dense(Y) - f0) > 0
    end

    # LowRankParityDistribution(dist, ...) builds its own SplineFactorSpace internally
    w_dist = SplineLowRankFields1D1V(SplineFactorSpace(fx.dist))
    @test w_dist.space !== fx.Ypar.plus.space
    Ypar = copy_state(fx.Ypar)
    f0_par = dense(Ypar)
    @test lowrank_step!(Ypar, LowRankParitySplitting((4, 4)), w_dist, zero(T), τ) === Ypar
    @test eltypes_are(Ypar, T)
    @test norm(dense(Ypar) - f0_par) > 0

    int = LowRankIntegrator(copy_state(fx.Y), BUG(), w2, (zero(T), T(2e-4)), τ)
    @test int.field === w2

    # Distinct equal GeneralMesh spaces also succeed
    bp = collect(range(zero(T), T(4π); length = 9))
    bp[3] += T(0.05)
    xg1 = PeriodicBSplineBasis(GeneralMesh(bp), 3)
    xg2 = PeriodicBSplineBasis(GeneralMesh(copy(bp)), 3)
    sg1, sg2 = SplineFactorSpace(xg1, fx.vb), SplineFactorSpace(xg2, fx.vb)
    @test sg1 !== sg2
    Yg = LowRankDistribution(sg1, fx.dist.coefficients, 4)
    wg = SplineLowRankFields1D1V(sg2)
    @test lowrank_step!(copy_state(Yg), BUG(), wg, zero(T), τ) isa LowRankDistribution
    @test lowrank_step!(copy_state(Yg), ProjectorSplitting(:lie), wg, zero(T), τ) isa
          LowRankDistribution
end

@testset "spline workspace: mismatched x-domain, v-domain, mesh, and degree refused, $T" for T in PRECISIONS
    fx = spline_fixture(T)
    τ = T(1e-4)

    # Same size (8, 16), different x-domain [0, 2π)
    w_xdom = SplineLowRankFields1D1V(SplineFactorSpace(spline_bases(T; xmax = T(2π))...))
    # Same size (8, 16), different v-domain [-10, 10]
    w_vdom = SplineLowRankFields1D1V(SplineFactorSpace(spline_bases(T;
        vd = (T(-10), T(10)))...))
    # Same size (8, 16), warped GeneralMesh vs UniformMesh in x
    bpx = collect(range(zero(T), T(4π); length = 9))
    bpx[4] += T(0.07)
    w_xmesh = SplineLowRankFields1D1V(SplineFactorSpace(
        PeriodicBSplineBasis(GeneralMesh(bpx), 3), fx.vb))
    # Same size (8, 16), warped GeneralMesh vs UniformMesh in v
    bpv = collect(range(T(-6), T(6); length = 14))
    bpv[5] += T(0.07)
    w_vmesh = SplineLowRankFields1D1V(SplineFactorSpace(
        fx.xb, BSplineBasis(GeneralMesh(bpv), 3, Free())))
    # Same size (8, 16), different x spline degree (2 vs 3)
    w_xdeg = SplineLowRankFields1D1V(SplineFactorSpace(spline_bases(T; xdeg = 2)...))

    cases = (
        ("x basis", w_xdom),
        ("v basis", w_vdom),
        ("x basis", w_xmesh),
        ("v basis", w_vmesh),
        ("x basis", w_xdeg)
    )

    for (axis_phrase, w_bad) in cases
        @test size(w_bad.space) == size(fx.space)
        for (ctx, method) in all_lr_methods()
            Y = copy_state(fx.Y)
            before = snapshot(Y)
            e = caught(() -> lowrank_step!(Y, method, w_bad, zero(T), τ))
            @test e isa ArgumentError
            @test occursin(
                Regex("^ArgumentError: $ctx takes a SplineLowRankFields1D1V " *
                      "built on the state's spline space; the field's $axis_phrase"),
                shown(e))
            @test unchanged(Y, before)
        end

        Ypar = copy_state(fx.Ypar)
        before_par = snapshot(Ypar)
        e_par = caught(() -> lowrank_step!(
            Ypar, LowRankParitySplitting((4, 4)), w_bad, zero(T), τ))
        @test e_par isa ArgumentError
        @test occursin(
            Regex("^ArgumentError: LowRankParitySplitting takes a " *
                  "SplineLowRankFields1D1V built on the state's spline space; " *
                  "the field's $axis_phrase"),
            shown(e_par))
        @test unchanged(Ypar, before_par)

        e_int = caught(() -> LowRankIntegrator(
            copy_state(fx.Y), BUG(), w_bad, (zero(T), T(2e-4)), τ))
        @test e_int isa ArgumentError
        @test occursin(
            Regex("^ArgumentError: LowRankIntegrator takes a " *
                  "SplineLowRankFields1D1V built on the state's spline space; " *
                  "the field's $axis_phrase"),
            shown(e_int))
    end
end

@testset "grid workspace: struct fields, valid workspaces and zero allocations, $T" for T in PRECISIONS
    @test fieldnames(LowRankFields1D1V) ==
          (:arakawa, :G, :kinetic, :closure, :scratch, :buffers)
    fx = grid_fixture(T)
    fx_b = grid_fixture(T; closure = BoundedVelocityClosure())
    τ = T(1e-3)

    for (_, method) in all_lr_methods()
        Y = copy_state(fx.Y)
        f0 = dense(Y)
        @test lowrank_step!(Y, method, fx.w, zero(T), τ) === Y
        @test eltypes_are(Y, T)
        @test norm(dense(Y) - f0) > 0
    end

    Ypar = copy_state(fx.Ypar)
    f0_par = dense(Ypar)
    @test lowrank_step!(Ypar, LowRankParitySplitting((4, 4)), fx.w, zero(T), τ) === Ypar
    @test eltypes_are(Ypar, T)
    @test norm(dense(Ypar) - f0_par) > 0

    # BoundedVelocityClosure works on BUG and ProjectorSplitting RK4 and LowRankIntegrator
    for method in (BUG(), AugmentedBUG(), MidpointBUG(),
        ProjectorSplitting(:lie), ProjectorSplitting(:strang))
        Y = copy_state(fx_b.Y)
        f0 = dense(Y)
        @test lowrank_step!(Y, method, fx_b.w, zero(T), τ) === Y
        @test eltypes_are(Y, T)
        @test norm(dense(Y) - f0) > 0
    end
    @test LowRankIntegrator(copy_state(fx_b.Y), BUG(), fx_b.w, (zero(T), T(2e-3)), τ).field ===
          fx_b.w

    # Zero heap allocations for _check_field_workspace (with allocating control)
    if Base.JLOptions().code_coverage == 0
        @test allocations(collect, 1:4) > 0
        @test allocations(VM._check_field_workspace, fx.space, fx.w, "BUG") == 0
        @test allocations(VM._check_field_workspace, fx_b.space, fx_b.w, "BUG") == 0
        sfx = spline_fixture(T)
        @test allocations(VM._check_field_workspace, sfx.space, sfx.w, "BUG") == 0
        @test allocations(VM._check_field_workspace, fx.space, CustomLinearField(one(T)),
            "ProjectorSplitting") == 0
    end
end

@testset "grid workspace: mismatched size, spacing, and shifted velocity refused, $T" for T in PRECISIONS
    fx = grid_fixture(T)
    fx_b = grid_fixture(T; closure = BoundedVelocityClosure())
    τ = T(1e-3)

    w_nx = grid_fixture(T; nx = 10, nv = 16).w
    w_nv = grid_fixture(T; nx = 8, nv = 18).w
    w_hx = grid_fixture(T; xmax = T(2π)).w
    w_hv = grid_fixture(T; vd = (T(-10), T(10))).w
    # Shifted velocity domain: same nx, nv, hx, hv, different kinetic
    w_shift = grid_fixture(T; vd = (T(-5), T(7))).w
    @test (w_shift.arakawa.nx, w_shift.arakawa.nv) == size(fx.space)
    @test w_shift.arakawa.hx == step(fx.space.x) && w_shift.arakawa.hv == step(fx.space.v)

    cases = (
        ("of grid size", w_nx),
        ("of grid size", w_nv),
        ("with grid spacings", w_hx),
        ("with grid spacings", w_hv),
        ("matching the velocity grid", w_shift)
    )

    for (phrase, w_bad) in cases
        for (ctx, method) in all_lr_methods()
            Y = copy_state(fx.Y)
            before = snapshot(Y)
            e = caught(() -> lowrank_step!(Y, method, w_bad, zero(T), τ))
            @test e isa ArgumentError
            @test occursin(Regex("^ArgumentError: $ctx takes a LowRankFields1D1V $phrase"),
                shown(e))
            @test unchanged(Y, before)
        end

        Ypar = copy_state(fx.Ypar)
        before_par = snapshot(Ypar)
        e_par = caught(() -> lowrank_step!(
            Ypar, LowRankParitySplitting((4, 4)), w_bad, zero(T), τ))
        @test e_par isa ArgumentError
        @test occursin(
            Regex("^ArgumentError: LowRankParitySplitting takes a " *
                  "LowRankFields1D1V $phrase"),
            shown(e_par))
        @test unchanged(Ypar, before_par)

        e_int = caught(() -> LowRankIntegrator(
            copy_state(fx.Y), BUG(), w_bad, (zero(T), T(2e-3)), τ))
        @test e_int isa ArgumentError
        @test occursin(
            Regex("^ArgumentError: LowRankIntegrator takes a " *
                  "LowRankFields1D1V $phrase"),
            shown(e_int))
    end

    # BoundedVelocityClosure shifted velocity domain refused on BUG, ProjectorSplitting RK4, LowRankIntegrator
    w_shift_b = grid_fixture(T; vd = (T(-5), T(7)), closure = BoundedVelocityClosure()).w
    for (ctx, method) in (("BUG", BUG()), ("ProjectorSplitting", ProjectorSplitting(:lie)),
        ("ProjectorSplitting", ProjectorSplitting(:strang)))
        Y = copy_state(fx_b.Y)
        before = snapshot(Y)
        e = caught(() -> lowrank_step!(Y, method, w_shift_b, zero(T), τ))
        @test e isa ArgumentError
        @test occursin(
            Regex("^ArgumentError: $ctx takes a LowRankFields1D1V matching the " *
                  "velocity grid"),
            shown(e))
        @test unchanged(Y, before)
    end
    e_int_b = caught(() -> LowRankIntegrator(
        copy_state(fx_b.Y), BUG(), w_shift_b, (zero(T), T(2e-3)), τ))
    @test e_int_b isa ArgumentError
    @test occursin(
        r"^ArgumentError: LowRankIntegrator takes a LowRankFields1D1V matching the velocity grid",
        shown(e_int_b))

    # Endpoint kinetic mismatch on periodic vs bounded closure
    w_per_bad1 = LowRankFields1D1V(fx.space, fx.G)
    w_per_bad1.kinetic[1] = zero(T)
    @test_throws r"^ArgumentError: BUG takes a LowRankFields1D1V matching the velocity grid" VM._check_field_workspace(
        fx.space, w_per_bad1, "BUG")
    w_per_badn = LowRankFields1D1V(fx.space, fx.G)
    w_per_badn.kinetic[end] = zero(T)
    @test_throws r"^ArgumentError: BUG takes a LowRankFields1D1V matching the velocity grid" VM._check_field_workspace(
        fx.space, w_per_badn, "BUG")
end

@testset "grid workspace: round-off accepted, beyond the tolerance refused, $T" for T in PRECISIONS
    # The state's grid is a range (GridDistribution); the field takes the same grid as a
    # LinRange through the three-argument constructor, which differs by round-off only.
    hx_d = hv_d = k_d = false
    for nx in (8, 12), nv in (9, 16, 17),
        a in T.((0, -0.3, 0.1)),
        L in T.((3.3, 2π)),
        vd in (T.((-6, 6)), T.((-7.3, 7.3)), T.((-4.1, 8.2)), T.((-2.3, 9.1)))
        dist = GridDistribution(zeros(T, nx, nv), (a, a + L), vd)
        space = GridFactorSpace(dist)
        G = VlasovPoisson(dist, Potential(FFTWBasis((a, a + L), nx))).work
        xl, vl = LinRange(a, a + L, nx + 1), LinRange(vd..., nv)
        for closure in (PeriodicVelocityClosure(), BoundedVelocityClosure())
            w = LowRankFields1D1V(VM.Arakawa(nx, nv, step(xl), step(vl)), G, vl; closure)
            hx_d |= w.arakawa.hx != step(space.x)
            hv_d |= w.arakawa.hv != step(space.v)
            k_d |= w.kinetic != LowRankFields1D1V(space, G; closure).kinetic
            @test caught(() -> VM._check_field_workspace(space, w, "BUG")) === nothing
        end
    end
    # the grids above exercise each tolerance: some spacing and kinetic energy differ
    @test hx_d && hv_d && k_d

    # one such field steps a state
    fx = grid_fixture(T)
    nx, nv = size(fx.space)
    xl = LinRange(first(fx.space.x), first(fx.space.x) + nx * step(fx.space.x), nx + 1)
    vl = LinRange(first(fx.space.v), last(fx.space.v), nv)
    w = LowRankFields1D1V(VM.Arakawa(nx, nv, step(xl), step(vl)), fx.G, vl)
    Y = copy_state(fx.Y)
    f0 = dense(Y)
    @test caught(() -> lowrank_step!(Y, BUG(), w, zero(T), T(1e-3))) === nothing
    @test norm(dense(Y) - f0) > 0

    # inside the tolerance is accepted, above the measured round-off: 2 eps(T) relative per
    # spacing, 6 eps(T) max(v²)/2 per kinetic energy
    hx, hv = step(fx.space.x), step(fx.space.v)
    m = max(first(fx.space.v)^2, last(fx.space.v)^2) / 2
    for w_ok in (
        LowRankFields1D1V(VM.Arakawa(nx, nv, hx * (1 + 2eps(T)), hv), fx.G, fx.space.v),
        LowRankFields1D1V(VM.Arakawa(nx, nv, hx, hv * (1 - 2eps(T))), fx.G, fx.space.v),
        LowRankFields1D1V(fx.space, fx.G),
        LowRankFields1D1V(fx.space, fx.G; closure = BoundedVelocityClosure())
    )
        w_ok.kinetic[3] += 6 * eps(T) * m
        @test caught(() -> VM._check_field_workspace(fx.space, w_ok, "BUG")) === nothing
    end

    # twice the tolerance is refused: 4 eps(T) relative per spacing, 8 eps(T) max(v²)/2 per
    # kinetic energy
    for (phrase, w_bad) in (
        ("with grid spacings",
        LowRankFields1D1V(VM.Arakawa(nx, nv, hx * (1 + 8eps(T)), hv), fx.G, fx.space.v)),
        ("with grid spacings",
        LowRankFields1D1V(VM.Arakawa(nx, nv, hx, hv * (1 - 8eps(T))), fx.G, fx.space.v)),
        ("matching the velocity grid", LowRankFields1D1V(fx.space, fx.G)),
        ("matching the velocity grid",
        LowRankFields1D1V(fx.space, fx.G; closure = BoundedVelocityClosure()))
    )
        if phrase == "matching the velocity grid"
            w_bad.kinetic[3] += 16 * eps(T) * m
        end
        e = caught(() -> VM._check_field_workspace(fx.space, w_bad, "BUG"))
        @test occursin(Regex("^ArgumentError: BUG takes a LowRankFields1D1V $phrase"), shown(e))
    end

    # near the overflow of v²: on v ∈ [−2s, 2s], s = 2^(e ÷ 2) with e the exponent of
    # floatmax(T), max(v²) overflows; a bounded field of the same grid is accepted, and one of
    # the grid shifted by s, whose kinetic energy holds an Inf, is refused
    s = ldexp(one(T), exponent(floatmax(T)) ÷ 2)
    @test isinf((2s)^2)
    big = GridFactorSpace(GridDistribution(zeros(T, nx, 5), (zero(T), T(4π)), (-2s, 2s)))
    shifted = GridFactorSpace(GridDistribution(zeros(T, nx, 5), (zero(T), T(4π)), (-s, 3s)))
    closure = BoundedVelocityClosure()
    w_same = LowRankFields1D1V(big, fx.G; closure)
    w_shift = LowRankFields1D1V(shifted, fx.G; closure)
    @test any(isinf, w_shift.kinetic)
    @test caught(() -> VM._check_field_workspace(big, w_same, "BUG")) === nothing
    e = caught(() -> VM._check_field_workspace(big, w_shift, "BUG"))
    @test occursin(
        r"^ArgumentError: BUG takes a LowRankFields1D1V matching the velocity grid",
        shown(e))
end

@testset "cross-precision workspace refused, $T" for T in PRECISIONS
    other = T === Float64 ? Float32 : Float64
    gfx = grid_fixture(T)
    gw_other = grid_fixture(other).w
    sfx = spline_fixture(T)
    sw_other = spline_fixture(other).w
    τ = T(1e-4)

    for (fx, w_other) in ((gfx, gw_other), (sfx, sw_other))
        for (ctx, method) in all_lr_methods()
            Y = copy_state(fx.Y)
            before = snapshot(Y)
            e = caught(() -> lowrank_step!(Y, method, w_other, zero(T), τ))
            @test e isa ArgumentError
            @test occursin(
                Regex("^ArgumentError: $ctx takes a field of the element type " *
                      "$T of the state; got $other\$"),
                shown(e))
            @test unchanged(Y, before)
        end

        Ypar = copy_state(fx.Ypar)
        before_par = snapshot(Ypar)
        e_par = caught(() -> lowrank_step!(
            Ypar, LowRankParitySplitting((4, 4)), w_other, zero(T), τ))
        @test e_par isa ArgumentError
        @test occursin(
            Regex("^ArgumentError: LowRankParitySplitting takes a field of the " *
                  "element type $T of the state; got $other\$"),
            shown(e_par))
        @test unchanged(Ypar, before_par)

        e_int = caught(() -> LowRankIntegrator(
            copy_state(fx.Y), BUG(), w_other, (zero(T), T(2e-4)), τ))
        @test e_int isa ArgumentError
        @test occursin(
            Regex("^ArgumentError: LowRankIntegrator takes a field of the " *
                  "element type $T of the state; got $other\$"),
            shown(e_int))
    end
end

@testset "cross-kind workspace refused, $T" for T in PRECISIONS
    other = T === Float64 ? Float32 : Float64
    gfx = grid_fixture(T)
    sfx = spline_fixture(T)
    @test size(gfx.space) == size(sfx.space)
    gw_other = grid_fixture(other).w
    sw_other = spline_fixture(other).w
    τ = T(1e-4)

    for (fx, w_wrong, wname, sname) in (
        (gfx, sfx.w, "SplineLowRankFields1D1V", "GridFactorSpace"),
        (sfx, gfx.w, "LowRankFields1D1V", "SplineFactorSpace"),
        (gfx, sw_other, "SplineLowRankFields1D1V", "GridFactorSpace"),
        (sfx, gw_other, "LowRankFields1D1V", "SplineFactorSpace")
    )
        for (ctx, method) in all_lr_methods()
            Y = copy_state(fx.Y)
            before = snapshot(Y)
            e = caught(() -> lowrank_step!(Y, method, w_wrong, zero(T), τ))
            @test e isa ArgumentError
            @test occursin(
                Regex("^ArgumentError: $ctx takes a field of the state's factor " *
                      "space; got a $wname on a state of a $sname\$"),
                shown(e))
            @test unchanged(Y, before)
        end

        Ypar = copy_state(fx.Ypar)
        before_par = snapshot(Ypar)
        e_par = caught(() -> lowrank_step!(
            Ypar, LowRankParitySplitting((4, 4)), w_wrong, zero(T), τ))
        @test e_par isa ArgumentError
        @test occursin(
            Regex("^ArgumentError: LowRankParitySplitting takes a field of the " *
                  "state's factor space; got a $wname on a state of a $sname\$"),
            shown(e_par))
        @test unchanged(Ypar, before_par)

        e_int = caught(() -> LowRankIntegrator(
            copy_state(fx.Y), BUG(), w_wrong, (zero(T), T(2e-4)), τ))
        @test e_int isa ArgumentError
        @test occursin(
            Regex("^ArgumentError: LowRankIntegrator takes a field of the " *
                  "state's factor space; got a $wname on a state of a $sname\$"),
            shown(e_int))
    end
end

@testset "check order: workspace guard precedes τ = 0, τ = NaN, and rank bounds, $T" for T in PRECISIONS
    gfx = grid_fixture(T)
    gw_bad = grid_fixture(T; vd = (T(-5), T(7))).w
    sfx = spline_fixture(T)
    sw_bad = SplineLowRankFields1D1V(SplineFactorSpace(spline_bases(T; xmax = T(2π))...))

    for (fx, w_bad, phrase) in (
        (gfx, gw_bad, "takes a LowRankFields1D1V matching the velocity grid"),
        (sfx, sw_bad, "takes a SplineLowRankFields1D1V built on the state's spline space")
    )
        for τ_bad in (zero(T), T(NaN), T(Inf), -T(Inf))
            for (ctx, method) in all_lr_methods()
                Y = copy_state(fx.Y)
                before = snapshot(Y)
                e = caught(() -> lowrank_step!(Y, method, w_bad, zero(T), τ_bad))
                @test e isa ArgumentError
                @test occursin(Regex("^ArgumentError: $ctx $phrase"), shown(e))
                @test unchanged(Y, before)
            end

            Ypar = copy_state(fx.Ypar)
            before_par = snapshot(Ypar)
            e_par = caught(() -> lowrank_step!(
                Ypar, LowRankParitySplitting((4, 4)), w_bad, zero(T), τ_bad))
            @test e_par isa ArgumentError
            @test occursin(Regex("^ArgumentError: LowRankParitySplitting $phrase"),
                shown(e_par))
            @test unchanged(Ypar, before_par)
        end

        # BUG rank-bounds check also comes after workspace guard
        Y2 = LowRankDistribution(fx.space, fx.Y.X[:, 1:2], fx.Y.S[1:2, 1:2], fx.Y.V[:, 1:2])
        before2 = snapshot(Y2)
        e_rb = caught(() -> lowrank_step!(
            Y2, AugmentedBUG(1e-6; rmin = 3, rmax = 4), w_bad, zero(T), T(1e-4)))
        @test e_rb isa ArgumentError
        @test occursin(Regex("^ArgumentError: BUG $phrase"), shown(e_rb))
        @test unchanged(Y2, before2)

        # LowRankIntegrator checks workspace before tstep/tspan
        e_int = caught(() -> LowRankIntegrator(
            copy_state(fx.Y), BUG(), w_bad, (one(T), zero(T)), -one(T)))
        @test e_int isa ArgumentError
        @test occursin(Regex("^ArgumentError: LowRankIntegrator $phrase"), shown(e_int))
    end
end

@testset "custom _lowrank_* field seam preserved on ProjectorSplitting RK4, $T" for T in PRECISIONS
    field = CustomLinearField(T(0.5))
    τ = T(1e-2)
    for fx in (grid_fixture(T), spline_fixture(T))
        for c in (:lie, :strang)
            Y = copy_state(fx.Y)
            f0 = dense(Y)
            @test lowrank_step!(Y, ProjectorSplitting(c), field, zero(T), τ) === Y
            @test eltypes_are(Y, T)
            @test norm(dense(Y) - f0) > 0

            # ImplicitMidpointSubsteps still refuses custom fields
            Ym = copy_state(fx.Y)
            before = snapshot(Ym)
            em = caught(() -> lowrank_step!(
                Ym, ProjectorSplitting(c; substeps = ImplicitMidpointSubsteps()),
                field, zero(T), τ))
            @test em isa ArgumentError
            @test occursin(
                r"^ArgumentError: ImplicitMidpointSubsteps takes a field of type LowRankFields1D1V or SplineLowRankFields1D1V",
                shown(em))
            @test unchanged(Ym, before)
        end

        int = LowRankIntegrator(
            copy_state(fx.Y), ProjectorSplitting(:lie), field, (zero(T), T(2e-2)), τ)
        @test int.field === field
    end
end
