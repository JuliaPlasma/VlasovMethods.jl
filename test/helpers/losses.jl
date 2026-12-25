# Reference sums for the field `losses` of the coadjoint states. It is included by the test files
# of the coadjoint states and is listed in no `runtests.jl`.

# Shares of a profile `f(x..., v...)` that a constructor clips and that lie outside its lattice,
# summed in Float64 over the positions `xs`, one vector per axis, and the velocities `vs` with one
# more period on each side. `weight(x...)` is the quadrature weight of a position.
function reference_losses(f, xs::Tuple, vs::Tuple; weight = (x...) -> 1)
    wide = map(vs) do v
        period = length(v) * abs(v[2] - v[1])
        [v .- period; v; v .+ period]
    end
    plus = minus = outside = 0.0
    for m in CartesianIndices(length.(wide))
        v = map(getindex, wide, Tuple(m))
        within = all(length.(vs) .< Tuple(m) .<= 2 .* length.(vs))
        for x in Iterators.product(xs...)
            y = Float64(weight(x...)) * Float64(f(x..., v...))
            if within
                plus += max(y, 0.0)
                minus += max(-y, 0.0)
            else
                outside += max(y, 0.0)
            end
        end
    end
    share(lost) = iszero(lost) ? 0.0 : lost / (plus + lost)
    return (; mass = plus, clipped = share(minus), outside = share(outside))
end

# The loss of a product whose factors have the losses `parts`
joint_loss(parts...) = 1 - prod(1 .- parts)

# The value of `build()` and the messages of the warnings that it logs
function with_warnings(build)
    logs, state = Test.collect_test_logs(build)
    return state, [string(l.message) for l in logs if l.level == Base.CoreLogging.Warn]
end

# Whether `state` holds the losses `(rank, clipped, outside)` to the rounding of the sums
function holds_losses(state, rank, clipped, outside)
    T = eltype(state)
    losses = state.losses
    losses isa @NamedTuple{rank::T, clipped::T, outside::T} || return false
    return all(abs.(values(losses) .- (rank, clipped, outside)) .<= 512 * eps(T))
end

const NO_LOSSES = (; rank = 0.0, clipped = 0.0, outside = 0.0)
