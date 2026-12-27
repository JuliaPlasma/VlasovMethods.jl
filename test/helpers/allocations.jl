# Shared multi-sample allocation barrier. Included by test files that assert allocation bounds
# and by shared helpers under `test/helpers/`; listed in no `runtests.jl`.

function min_allocated(n::Int, f::F, args...; kw...) where {F}
    n ≥ 1 || throw(ArgumentError("min_allocated requires n ≥ 1, got $n"))
    f(args...; kw...)
    bytes = typemax(Int)
    for _ in 1:n
        bytes = min(bytes, @allocated f(args...; kw...))
    end
    return bytes
end
min_allocated(f::F, args...; kw...) where {F} = min_allocated(5, f, args...; kw...)
