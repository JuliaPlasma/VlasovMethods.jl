# Probe: how far round-off in the start moves the result of the low-rank steps that the tests of
# `test/lowrank/` compare with their reference path. It prints the measured differences behind the
# bounds of these comparisons. The fixtures are those of the test files, whose definitions the
# script evaluates without their testsets; the methods, ranks and steps repeat the testsets.
#
# Per case and precision, in eps(T) relative to the Frobenius norm:
#   - `reference`: the state of the step against the state of the reference path;
#   - `state`: the largest change of the state X S Vᵀ, over the seeds 1:20, when every entry of X
#     and S of the start is multiplied by 1 ± eps(T), and by 1 + u eps(T) with u uniform on
#     [−1, 1]. V stays, because its parity and its fixed columns are exact;
#   - `factors`: the smallest and the largest change of the factors over the same runs, `Inf` where
#     the ranks differ;
#   - `orth`: the deviation from orthonormality that the test file bounds.
# Three more tables follow: the change of the fields that `check_parity_blocks` compares, under the
# same change of their arguments; the columns above for one weighted truncation of
# `spline_parity.jl`, under the same change of its argument K; and the change of the states of
# `bug.jl` under an S-step over 1.0001 τ, which each testset with a reference must catch.
# Run, from the repository root, for all files or for those named after it:
#   julia --startup-file=no --project=. -e 'using TestEnv; TestEnv.activate();
#       include("scripts/lowrank_reference_roundoff.jl")' [bug parity projector_splitting ...]
using LinearAlgebra: norm
using Printf
using Random: Xoshiro
using VlasovMethods

const SEEDS = 1:20
const FILES = ("parity", "bug", "spline_bug", "spline_parity", "projector_splitting")

# a module with the definitions of test/lowrank/<name>.jl; its testsets, and the loops that hold
# testsets, are left out
function definitions(name)
    file = joinpath(@__DIR__, "..", "test", "lowrank", name * ".jl")
    M = Module(Symbol(name))
    for ex in Meta.parseall(read(file, String); filename = file).args
        if Meta.isexpr(ex, :macrocall) && ex.args[1] === Symbol("@testset")
            continue
        elseif Meta.isexpr(ex, :for)
            continue
        elseif Meta.isexpr(ex, :call) && ex.args[1] === :include
            Base.include(M, joinpath(dirname(file), ex.args[2]))
        else
            Core.eval(M, ex)
        end
    end
    return M
end

rel(a, b) = norm(a .- b) / norm(b)
signs(rng, A::Matrix{T}) where {T} = A .* (1 .+ eps(T) .* rand(rng, (-1, 1), size(A)))
function uniform(rng, A::Matrix{T}) where {T}
    A .* (1 .+ eps(T) .* T.(2 .* rand(rng, size(A)...) .- 1))
end

# a copy of a state with p applied to X and S
function changed(p, Y::LowRankDistribution)
    return LowRankDistribution(
        Y.space, p(copy(Y.X)), p(copy(Y.S)), copy(Y.V); nfixed = Y.nfixed)
end
function changed(p, Y)
    return LowRankParityDistribution(copy(Y.f0), changed(p, Y.plus), changed(p, Y.minus))
end

parts(Y::LowRankDistribution) = (Y.X, Y.S, Y.V)
parts(Y) = (parts(Y.plus)..., parts(Y.minus)...)
function factor_change(a, b)
    map(size, parts(a)) == map(size, parts(b)) || return Inf
    return maximum(map(rel, parts(a), parts(b)))
end

# the state after n steps of length τ from Y, with p applied to the start
function stepped(c, p = identity)
    Y = changed(p, c.Y)
    for s in 1:(c.n)
        lowrank_step!(Y, c.method, c.field, (s - 1) * c.τ, c.τ)
    end
    return Y
end

# the state after the steps of c from a start that p changes with the random numbers of seed k
function perturbed(c, p, k)
    rng = Xoshiro(k)
    return stepped(c, A -> p(rng, A))
end

# Each case holds the label, the start Y, the method, the field, the number n of steps and τ.
function parity_cases(M, T)
    weighted(; kw...) = LowRankParitySplitting((6, 6); truncation = :weighted, kw...)
    τ = T(0.05)
    fx, g = M.fixture(T), M.fixture(T; vmax = 7.3)
    v = g.Y.plus.space.v
    lin = GridFactorSpace(g.Y.plus.space.x, LinRange(first(v), last(v), length(v)))
    case(label, Y, method, field, n) = (; label, Y, method, field, n, τ)
    gmres(truncation) = LowRankParitySplitting((6, 6); truncation, stage2_solver = :gmres)
    return [case("unweighted, gmres", fx.Y, gmres(:unweighted), fx.field, 3),
        case("weighted, gmres", fx.Y, gmres(:weighted), fx.field, 3),
        case("weight width 2", fx.Y, weighted(; weight_sigma = 2), fx.field, 3),
        case("velocity grid, range", g.Y, weighted(), g.field, 1),
        case("velocity grid, LinRange", M.copy_parity(g.Y, lin), weighted(), g.field, 1),
        case("moving rank", fx.Y,
            LowRankParitySplitting((6, 6); minrank = (3, 2), tol = (1e-3, 1e-3)), fx.field, 3)]
end

function bug_cases(M, T)
    τ = T(0.05)
    cases = []
    for (nx, nv, r) in ((64, 64, 64), (16, 64, 4))
        fx = r == 4 ? M.fixture(T, nx, nv; r, f₀ = M.rank_four(T)) : M.fixture(T, nx, nv; r)
        for (name, method) in ("BUG" => BUG(), "AugmentedBUG" => AugmentedBUG(),
            "AugmentedBUG(1e-6)" => AugmentedBUG(1e-6; rmin = 2, rmax = r + 2),
            "MidpointBUG" => MidpointBUG())
            label = "$nx × $nv, r = $r, $name"
            push!(cases, (; label, fx.Y, method, field = fx.w, n = 3, τ))
        end
    end
    fx = M.fixture(T, 64, 64; r = 64)
    push!(cases, (;
        label = "warm arrays, BUG", fx.Y, method = BUG(), field = fx.w, n = 2, τ))
    fx = M.fixture(T, 32, 64; r = 32)
    push!(cases,
        (; label = "padded core, AugmentedBUG", fx.Y,
            method = AugmentedBUG(), field = fx.w,
            n = 1, τ))
    return cases
end

function spline_bug_cases(M, T)
    fx = M.fixture(T, 16, 13; r = 4)
    methods = (
        "BUG" => BUG(), "AugmentedBUG" => AugmentedBUG(), "MidpointBUG" => MidpointBUG(),
        "projector splitting, lie" => ProjectorSplitting(:lie),
        "projector splitting, strang" => ProjectorSplitting(:strang))
    return [(; label, fx.Y, method, field = fx.w, n = 3, τ = T(1e-3))
            for (label, method) in methods]
end

function spline_parity_cases(M, T)
    method(truncation, solver; kw...) = LowRankParitySplitting((6, 6); truncation,
        stage2_solver = solver, kw...)
    start(P, F) = LowRankParityDistribution(M.distribution(P, F), (6, 6))
    P, P3 = M.fixture_A(T), M.fixture_A3(T)
    Y, Y3 = start(P, M.rich(P)), start(P3, M.ped_odd(P3))
    cases = []
    for truncation in (:unweighted, :weighted), solver in (:fixedpoint, :gmres)

        push!(cases,
            (; label = "$truncation, $solver", Y, method = method(truncation, solver),
                field = P.w, n = 3, τ = T(1e-3)))
    end
    for truncation in (:unweighted, :weighted)
        push!(cases,
            (; label = "stiff, $truncation, gmres", Y = Y3,
                method = method(truncation, :gmres), field = P3.w, n = 1, τ = T(0.2)))
    end
    push!(cases,
        (; label = "weight width 2", Y,
            method = method(:weighted, :fixedpoint; weight_sigma = 2), field = P.w, n = 3,
            τ = T(1e-3)))
    return cases
end

function projector_splitting_cases(M, T)
    P = M.cached_problem(T, 16, 32)
    return [(; label = "r = $r, $c, $n steps", Y = M.state(P, M.landau_f0(P, 0.5), r),
                method = ProjectorSplitting(c), field = P.w, n, τ = T(0.01))
            for r in (16, 4) for c in (:lie, :strang) for n in (2, 3)]
end

const CASES = Dict("parity" => parity_cases, "bug" => bug_cases,
    "spline_bug" => spline_bug_cases, "spline_parity" => spline_parity_cases,
    "projector_splitting" => projector_splitting_cases)

# the state X S Vᵀ, for a parity state with its background
state_of(Y::LowRankDistribution) = Y.X * Y.S * Y.V'
state_of(Y) = parity_merge(Y.f0, state_of(Y.plus), state_of(Y.minus))

# the deviation from orthonormality, by the function of the test file
function orthonormality(M, name, Y)
    name == "parity" && return max(M.orthonormality(Y.plus), M.orthonormality(Y.minus))
    if name == "spline_parity"
        (; Mx, Mv) = Y.plus.space
        return M.orthonormality(Y, (; d = (; Mx = Matrix(Mx), Mv = Matrix(Mv))))
    end
    name == "projector_splitting" &&
        return M.orthonormality(Y, M.cached_problem(eltype(Y), 16, 32))
    return M.orthonormality(Y)
end

function step_table(M, name)
    @printf("\n%s.jl\n%-36s %-8s %10s %10s %10s %10s %8s\n",
        name, "case", "T", "reference", "state", "factors", "", "orth")
    for T in (Float64, Float32)
        cases = CASES[name](M, T)
        bases = map(stepped, cases)
        refs = M.with_reference_path(() -> map(stepped, cases))
        for (c, Y, Y_ref) in zip(cases, bases, refs)
            f = state_of(Y)
            runs = [perturbed(c, p, k) for p in (signs, uniform) for k in SEEDS]
            factors = map(Z -> factor_change(Z, Y), runs)
            @printf("%-36s %-8s %10.3g %10.3g %10.3g %10.3g %8.3g\n", c.label, T,
                rel(state_of(Y_ref), f)/eps(T), maximum(Z -> rel(state_of(Z), f), runs)/eps(T),
                minimum(factors)/eps(T), maximum(factors)/eps(T),
                orthonormality(M, name, Y)/eps(T))
        end
    end
end

# the fields that `check_parity_blocks` compares, under a change of their arguments
function block_table(M, name)
    println("\ncheck_parity_blocks of $name.jl: largest change of each field")
    for T in (Float64, Float32)
        Y, field = if name == "parity"
            fx = M.fixture(T; nx = 24, nv = 32, rank = (4, 3))
            fx.Y, fx.field
        else
            P = M.fixture_A(T)
            LowRankParityDistribution(M.distribution(P, M.rich(P)), (4, 3)), P.w
        end
        b = M.parity_blocks(Y, field)
        fminus(plus) = VlasovMethods._fminus_block!(field, b.f0, plus, b.V)
        calls = ("f⁻ block" => (p -> fminus(changed(p, Y.plus))),
            "K" => (p -> b.k[1](p(b.K))), "K, ϕ" => (p -> b.k[2](p(b.K))),
            "L" => (p -> b.l[1](p(b.L))), "L, ϕ" => (p -> b.l[2](p(b.L))),
            "S" => (p -> b.s[1](p(b.S))), "S, ϕ" => (p -> b.s[2](p(b.W))))
        for (label, call) in calls
            # a copy, because the closures return an array of the field
            base = copy(call(identity))
            change = maximum(rel(call(A -> p(Xoshiro(k), A)), base)
            for p in (signs, uniform) for k in SEEDS)
            @printf("%-10s %-8s %10.3g\n", label, T, change/eps(T))
        end
    end
end

# the product X S Vᵀ and the factors of one weighted truncation of `spline_parity.jl`, on its two
# velocity sides of one size, under a change of K
function truncation_table(M)
    @printf("\nweighted truncation of spline_parity.jl\n%-36s %-8s %10s %10s %10s %10s %8s\n",
        "case", "T", "reference", "product", "factors", "", "orth")
    method = LowRankParitySplitting((6, 6); truncation = :weighted)
    for T in (Float64, Float32)
        P = M.fixture_A(T)
        Y = LowRankParityDistribution(M.distribution(P, M.rich(P)), (6, 6))
        cut = (; tol = T(1e-8), minrank = 2, rank = 6)
        for parity in (+1, -1), (side, space) in ("7.5" => P.space, "8" => M.wider_space(P))

            p = parity > 0 ? Y.plus : Y.minus
            K = p.X * p.S
            truncated(K) = VlasovMethods._truncate_parity_part(
                space, K, p.V, parity, method, P.w; cut...)[1:3]
            t = truncated(K)
            t_ref = M.reference_truncate_parity_part(space, K, p.V, parity, method; cut...)
            product((X, S, V)) = X * S * V'
            runs = [truncated(q(Xoshiro(k), K)) for q in (signs, uniform) for k in SEEDS]
            factors = [map(size, r) == map(size, t) ? maximum(map(rel, r, t)) : Inf
                       for r in runs]
            @printf("%-36s %-8s %10.3g %10.3g %10.3g %10.3g %8.3g\n",
                "parity $parity, |v| ≤ $side", T, rel(product(t_ref), product(t))/eps(T),
                maximum(r -> rel(product(r), product(t)), runs)/eps(T),
                minimum(factors)/eps(T), maximum(factors)/eps(T),
                M.orthonormality(t[1], t[3], space)/eps(T))
        end
    end
end

# the change of the states of `bug.jl` when `_sstep` runs over 1.0001 τ
function sstep_table(M)
    source = read(joinpath(@__DIR__, "..", "src", "lowrank", "bug.jl"), String)
    first_char = first(findfirst("function _sstep(", source))
    text = source[first_char:last(findnext("\nend\n", source, first_char))]
    longer = replace(text, "τ, _rk4_stages!(ws, Sn)" => "eltype(X)(1.0001) * τ, _rk4_stages!(ws, Sn)")
    longer == text && error("`_sstep` no longer passes τ to `_rk4!` as this script expects")
    cases = [(T, c) for T in (Float64, Float32) for c in bug_cases(M, T)]
    states = map(((T, c),) -> state_of(stepped(c)), cases)
    include_string(VlasovMethods, longer)
    moved = try
        Base.invokelatest(map, ((T, c),) -> state_of(stepped(c)), cases)
    finally
        include_string(VlasovMethods, text)
    end
    println("\nbug.jl: change of the state under an S-step over 1.0001 τ")
    for ((T, c), f, g) in zip(cases, states, moved)
        @printf("%-36s %-8s %10.3g\n", c.label, T, rel(g, f)/eps(T))
    end
end

function tables(name)
    M = definitions(name)
    Base.invokelatest(step_table, M, name)
    name in ("parity", "spline_parity") && Base.invokelatest(block_table, M, name)
    name == "spline_parity" && Base.invokelatest(truncation_table, M)
    name == "bug" && Base.invokelatest(sstep_table, M)
    return nothing
end

foreach(tables, isempty(ARGS) ? FILES : ARGS)
