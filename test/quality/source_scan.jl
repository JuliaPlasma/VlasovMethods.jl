# Static checks of the source text of `src/`.

using Test
using VlasovMethods

# The calls `FixedForcing(…)`, `M.FixedForcing(…)` and their parametric spellings
# `FixedForcing{R}(…)` in the parsed expression `ex`, and those of them with a floating-point
# literal as an argument. A literal is a Float64 or a Float32 whatever the element type of the
# state, so the forcing of a GMRES solve is built from the element type instead, as
# `FixedForcing(T(1e-3))`. This keeps the type of the forcing that of the state; the value does
# not depend on it, because the Newton solve of GeometricSolvers converts the forcing to the real
# type of the state. The scan sees a literal argument only: an expression such as `1e-3 * a` or
# `Float64(1e-3)`, a name bound to a literal, an alias of `FixedForcing` and the default forcing
# of `GMRES()` pass it. Docstrings parse as strings, so the value that a docstring states is no
# call.
function forcing_calls(ex, calls = Expr[], literal = Expr[])
    if ex isa Expr
        if ex.head === :call && !isempty(ex.args)
            f = ex.args[1]
            f isa Expr && f.head === :curly && (f = f.args[1])
            if f === :FixedForcing ||
               (f isa Expr && f.head === :. && f.args[end] == QuoteNode(:FixedForcing))
                push!(calls, ex)
                any(
                    a -> a isa AbstractFloat ||
                         (a isa Expr && a.head === :kw && a.args[2] isa AbstractFloat),
                    ex.args[2:end]) && push!(literal, ex)
            end
        end
        foreach(a -> forcing_calls(a, calls, literal), ex.args)
    end
    return calls, literal
end

@testset "source scan: no FixedForcing of a floating-point literal in src" begin
    # the scan sees a literal, also behind a parametric head, and a literal converted to the
    # element type is none
    @test length(forcing_calls(Meta.parse("GeometricSolvers.FixedForcing(1e-3)"))[2]) == 1
    @test length(forcing_calls(Meta.parse("FixedForcing(1f-3)"))[2]) == 1
    @test length(forcing_calls(Meta.parse("GeometricSolvers.FixedForcing{Float64}(1e-3)"))[2]) ==
          1
    @test length(forcing_calls(Meta.parse("FixedForcing{Float32}(1f-3)"))[2]) == 1
    @test isempty(forcing_calls(Meta.parse("GeometricSolvers.FixedForcing(T(1e-3))"))[2])
    @test isempty(forcing_calls(Meta.parse("FixedForcing(64eps(T))"))[2])

    calls, literal = Expr[], Expr[]
    for (dir, _, names) in walkdir(pkgdir(VlasovMethods, "src"))
        for name in filter(endswith(".jl"), names)
            path = joinpath(dir, name)
            forcing_calls(Meta.parseall(read(path, String); filename = path), calls, literal)
        end
    end
    # the 7 Newton–GMRES solves of the parity steps and of GalerkinMidpoint, at least
    @test length(calls) ≥ 7
    @test isempty(literal)
end
