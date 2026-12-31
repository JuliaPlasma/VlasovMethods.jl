# The errors of the flow-map method against its stored numbers, from small sizes on, to t = 30, beside
# the numerical flow iteration and particles with a splitting of the same order, and meshes that are
# evolved.
#
#   julia --threads=4 --project=scripts scripts/flow_map_sizes.jl --part landau [--results-dir dir] \
#       [--runs-dir dir]
#
# The parts `landau`, `two_stream` and `bump_on_tail` are processes of their own, and each writes the rows
# of one problem, `flow_map_sizes_<part>.tsv`, to `--results-dir`. The part `readings` runs nothing: it
# reads these three tables there and writes `flow_map_sizes_{numbers,factors,invariants,robustness}.tsv`.
# The committed tables are in `docs/src/scripts/flow_map/`. The settings are constants of this file; the
# problems, the reference and the errors are those of `flow_map_runs.jl`.

include(joinpath(@__DIR__, "flow_map_runs.jl"))

import FFTW

# ---- the settings ----

# The methods with modes have these numbers of modes K.
const SIZES = (2, 3, 4, 6, 8, 12, 16)

# A path is a sequence of sizes with all other settings fixed by a rule. `part` divides the number of
# velocities of the label rule. The full history has three paths, because its points are not stored.
const PATHS = ((name = "h=0.25", h = 0.25, substeps = 1, part = 1),
    (name = "h=0.5", h = 0.5, substeps = 1, part = 1),
    (name = "h=1, 2 substeps", h = 1.0, substeps = 2, part = 1),
    (name = "h=0.25, a quarter of the labels", h = 0.25, substeps = 1, part = 4))
const HISTORY_VELOCITIES = 512

# A path of a mesh has nv = ratio * nx, and at most half the points of the reference.
const PLACES = (8, 12, 16, 24, 32, 48, 64, 96, 128, 192, 256)
const RATIOS = (4, 8, 16, 32)
const MOST_POINTS = 2^18
const MESH_STEP = 0.25

# The history that is projected on the space of the potentials: 4 of its steps are the shortest window.
const PROJECTED = (nx = 256, nv = 2048, dt = 1 / 16, K = 48)

const LEVELS = (0.1, 0.03, 0.01)
const MEASURES = (:f, :charge)

# A change of the energy, relative to its start, or of the momentum, per unit of mass and thermal velocity,
# of at most this size counts as round-off, which grows slowly by itself. It only helps a run: a larger
# change is judged by its course in time and by the change with a longer window, and never by its size
# alone. The momentum of the runs in `flow_map_runs.jl` changes by less than 1e-13.
const ROUND_OFF = 1e-10

# The shortest time that says something on a drift: two periods of the plasma oscillation, 2π each.
const LEAST_SPAN = 4pi

function mode_rows(p; sizes = SIZES, paths = PATHS, velocities = label_velocities)
    return [(; name = "K=$K", path = path.name, K, path.h, path.substeps, nx = 4K,
                nv = velocities(p, K) ÷ path.part, shift = 0, path.part)
            for path in paths for K in sizes]
end

function mesh_rows(; places = PLACES, ratios = RATIOS)
    return [(; name = "$nx × $(r * nx)", path = "nv = $r nx", nx, nv = r * nx)
            for r in ratios for nx in places if r * nx^2 <= MOST_POINTS]
end

# ---- the methods of order 4 beside the flow map ----

"""
    full_history(p, K, nx, nv, (drifts, kicks), t; T = Float64)

The numerical flow iteration of `numerical_flow_iteration` for a composition of any number of drifts and
kicks in a step. Each kick takes the density at its own time, from the way back through the kicks before
it.
"""
function full_history(p, K, nx, nv, step, t; T = Float64)
    n, L, k₁ = step_count(t, sum(step[2])), T(period(p)), T(p.k)
    # assigned once, so that the threaded loop captures them with their types
    drifts, kicks = T.(step[1]), T.(step[2])
    a, b = T.(p.cut)
    x = vec([L * T(i - 1 // 2) / nx for i in 1:nx, _ in 1:nv])
    v = vec([a + (b - a) * T(j - 1 // 2) / nv for _ in 1:nx, j in 1:nv])
    H = KickHistory{T}(k₁, drifts, kicks, zeros(T, 2K, length(kicks), n))
    w = zero(x)
    for m in 1:n, i in eachindex(kicks)

        Threads.@threads for q in eachindex(x)
            y, u = x[q] - drifts[i] * v[q], v[q]
            for j in (i - 1):-1:1
                u -= kicks[j] * force_at(view(H.force, :, j, m), k₁, y)
                y -= drifts[j] * u
            end
            y, u = trace_back(H, m - 1, y, u)
            w[q] = p.f₀(mod(y, L), u)
        end
        H.force[:, i, m] .= force_coefficients(
            density(x, w, k₁, K) .* (L * (b - a) / (nx * nv)), k₁)
    end
    return H
end

# The labels after `n` steps of the composition in the force of `K` Fourier modes of their own density.
function composed_particles(x, v, w, k₁, K, (drifts, kicks), n)
    x, v = copy(x), copy(v)
    for _ in 1:n
        for i in eachindex(kicks)
            x .+= drifts[i] .* v
            kick!(v, x, force_coefficients(density(x, w, k₁, K), k₁), k₁, kicks[i])
        end
        x .+= drifts[end] .* v
    end
    return x, v
end

# ---- a mesh that is evolved ----

function cubic_spline(u)
    u = abs(u)
    return u < 1 ? (4 - 6 * u^2 + 3 * u^3) / 6 : u < 2 ? (2 - u)^3 / 6 : zero(u)
end

# The factor of the Fourier mode θ of values on `n` periodic nodes when their interpolant moves by `a`
# cells: by cubic splines, or by the Fourier series itself. The highest mode of an even `n` is real.
function shift_factor(interpolation, θ, a, nyquist)
    interpolation === :fourier && return nyquist ? complex(cos(θ * a)) : cis(-θ * a)
    interpolation === :splines || throw(ArgumentError(
        "shift_factor: the interpolation is :splines or :fourier, got $interpolation"))
    m = floor(-a)
    r = -a - m
    return sum(cubic_spline(l + r) * cis(-θ * (l - m)) for l in -2:1) * 3 / (2 + cos(θ))
end

function shift_factors(interpolation, n, a::AbstractVector{T}) where {T}
    return Complex{T}[shift_factor(
                          interpolation, 2T(pi) * i / n, s, iseven(n) && i == n ÷ 2)
                      for i in 0:(n ÷ 2), s in a]
end

# The matrix from the values on `n` periodic nodes to those of the interpolant at the places `u`, in cells.
function interpolation_matrix(interpolation, n, u)
    return permutedims(irfft(conj.(shift_factors(interpolation, n, .-float.(u))), n, 1))
end

"""
    evolved_mesh(p, interpolation, nx, nv, dt, t; T = Float64, from = nothing)

A semi-Lagrangian method on `nx × nv` values of f, periodic in x and on the velocity span of the labels:
Suzuki's composition of drifts and kicks with the step `dt` over the time `t`, each a shift of an
interpolant in one direction, with the field of all modes below the highest one of the mesh. The values are
its whole state. They start from f₀, or from those of the result `from` of an earlier run.

The result has the values `f` and the largest changes since f₀, those of the earlier run included: of the
`mass` and the `energy` relative to their start, and of the total `momentum`. `start` and `changes` hold the
three totals of f₀ and their largest absolute changes, for a run that goes on from here.
"""
function evolved_mesh(p, interpolation, nx, nv, dt, t; T = Float64, from = nothing)
    n, k₁, L, K = step_count(t, dt), T(p.k), T(period(p)), (nx - 1) ÷ 2
    (a, b), dt = T.(p.cut), T(dt)
    Δx, Δv = L / nx, (b - a) / nv
    x, v = T[Δx * (i - 1) for i in 1:nx], T[a + Δv * (j - 1) for j in 1:nv]
    drifts, kicks = suzuki_step(T, dt)
    drift = [shift_factors(interpolation, nx, d .* v ./ Δx) for d in drifts]
    f = from === nothing ? p.f₀.(x, v') : T.(from.f)
    function field()
        r = rfft(vec(sum(f; dims = 2))) .* (Δv * 2 / nx)
        return force_coefficients([real.(r[2:(K + 1)]); .-imag.(r[2:(K + 1)])], k₁)
    end
    totals() = (sum(f) * Δx * Δv, sum(f * v) * Δx * Δv,
        (sum(f * v .^ 2) * Δx * Δv + L / 2 * sum(abs2, field())) / 2)
    start = from === nothing ? totals() : T.(from.start)
    changes = from === nothing ? zeros(T, 3) : T.(from.changes)
    for _ in 1:n
        for i in eachindex(kicks)
            f .= irfft(rfft(f, 1) .* drift[i], nx, 1)
            s = kicks[i] .* force_at.(Ref(field()), k₁, x) ./ Δv
            f .= irfft(rfft(f, 2) .* permutedims(shift_factors(interpolation, nv, s)), nv, 2)
        end
        f .= irfft(rfft(f, 1) .* drift[end], nx, 1)
        changes .= max.(changes, abs.(totals() .- start))
    end
    return (; f, start, changes, mass = changes[1] / start[1], momentum = changes[2],
        energy = changes[3] / start[3])
end

# The interpolant of the values `f` at the error points, which are shifted grids. It is zero outside the
# velocity span of the mesh.
function mesh_values(p, interpolation, f, points)
    nx, nv = size(f)
    a, b = p.cut
    values = zeros(size(points))
    for k in axes(points, 3)
        x, v = first.(points[:, 1, k]), last.(points[1, :, k])
        inside = findall(u -> a <= u <= b, v)
        X = interpolation_matrix(interpolation, nx, x .* (nx / period(p)))
        V = interpolation_matrix(interpolation, nv, (v[inside] .- a) .* (nv / (b - a)))
        values[:, inside, k] .= X * f * transpose(V)
    end
    return values
end

# ---- the space of the potentials ----

"""
    projected_history(p, charge, dt, K, h, substeps)

The kicks of the potential that is, in each window of the length `h`, the L² projection in time on the
polynomials of degree 1 of the first `K` modes of the potential of `charge`, the density coefficients at
the times 0, dt, 2dt, …. The integrals are Boole's rule on 4 steps at a time. This potential is a member of
the space in which the flow map with `K`, `h` and `substeps` looks for its own.
"""
function projected_history(p, charge::Matrix{T}, dt, K, h, substeps) where {T}
    q, M = step_count(h, dt), size(charge, 1) ÷ 2
    q % 4 == 0 || throw(ArgumentError(
        "projected_history: a window has a multiple of 4 steps, got $q"))
    N = step_count((size(charge, 2) - 1) * dt, h)
    b = zeros(T, q + 1)
    for i in 1:4:q
        b[i:(i + 4)] .+= T[7, 32, 12, 32, 7] .* (4 / T(90q))
    end
    s = T[2 * i / q - 1 for i in 0:q]
    ℓ = suzuki(substeps)[3]
    force = zeros(T, 2K, length(ℓ), N)
    for n in 1:N
        ρ = charge[[1:K; (M + 1):(M + K)], ((n - 1) * q + 1):(n * q + 1)]
        mean, slope = ρ * b, 3 .* (ρ * (b .* s))
        for i in eachindex(ℓ)
            force[:, i, n] .= force_coefficients(mean .+ T(ℓ[i]) .* slope, T(p.k))
        end
    end
    return KickHistory{T}(T(p.k), suzuki_step(T, h, substeps)..., force)
end

# ---- the rows of a problem ----

# The relative error of the density of labels in the modes 1 to K against all modes of the reference.
function particle_charge_error(x, w, k₁, K, ρ)
    own, M = zero(ρ), length(ρ) ÷ 2
    own[[1:K; (M + 1):(M + K)]] .= density(x, w, k₁, K)
    return relative(own, ρ)
end

finite_status(e) = all(isfinite, values(e)) ? "converged" : "not finite"

# The records of `run()`, each with the load at its start and the seconds of compilation in it.
function measured(run; read_load = () -> Sys.loadavg()[1])
    load = read_load()
    done = @timed run()
    return [(; r..., load, compile_seconds = done.compile_time) for r in done.value]
end

function history_records(p, row, T, times, at, f)
    step = suzuki_step(Float64, row.h, row.substeps)
    seconds = @elapsed H = full_history(p, row.K, row.nx, HISTORY_VELOCITIES, step, T)
    return map(times) do t
        n = step_count(t, row.h)
        e = errors(history_values(H, n, p, at), f[t], p)
        kicks = n * length(step[2])
        record = (; row = row.name, row.path, method = "full history", row.K, row.h, t,
            status = finite_status(e), e..., numbers = 2 * row.K * kicks, kicks)
        # the time is that of the whole run
        t == T ? (; record..., seconds) : record
    end
end

function particle_records(p, row, times, charge_at; name = row.path, n = nothing)
    d = row_labels(p, row)
    x, v, w = positions(d), velocities(d), weights(d)
    h = n === nothing ? row.h : last(times) / n
    step = suzuki_step(Float64, h, row.substeps)
    seconds, last_time = 0.0, 0.0
    return map(times) do t
        seconds += @elapsed (x, v) = composed_particles(
            x, v, w, p.k, row.K, step, step_count(t - last_time, h))
        last_time = t
        e = (; charge = particle_charge_error(x, w, p.k, row.K, charge_at(t)),
            label_charge = label_charge_error(x, w, p.k, row.K, charge_at(t)))
        (; row = row.name, path = name, method = "particles", row.K, h, t,
            status = finite_status(e), e..., numbers = 2 * length(x),
            label_numbers = 2 * length(x), labels = length(x),
            kicks_of_labels = step_count(t, h) * length(step[2]), seconds)
    end
end

function mesh_records(p, interpolation, row, times, at, f)
    state, seconds, last_time = nothing, 0.0, 0.0
    return map(times) do t
        seconds += @elapsed state = evolved_mesh(
            p, interpolation, row.nx, row.nv, MESH_STEP, t - last_time; from = state)
        last_time = t
        e = errors(mesh_values(p, interpolation, state.f, at), f[t], p)
        (; row = row.name, row.path, method = "mesh, $interpolation", h = MESH_STEP, t,
            status = finite_status(e), e..., numbers = row.nx * row.nv,
            state.energy, state.mass, state.momentum, seconds)
    end
end

function projection_records(p, row, charge, dt, times, at, f)
    H = projected_history(p, charge, dt, row.K, row.h, row.substeps)
    return map(times) do t
        n = step_count(t, row.h)
        (; row = row.name, row.path, method = "projected potential", row.K, row.h, t,
            status = "converged", errors(history_values(H, n, p, at), f[t], p)...,
            numbers = 4 * row.K * n)
    end
end

"""
    course(change, times, field)

The course in time of `change`, the change of an invariant at the `times`, after the growth of an
instability. `field[n]` is the field energy in the mean over the window from `times[n]` to `times[n + 1]`,
and the growth ends with the first window that has half of its largest value. The time from there on is
cut into three equal blocks. `steps` are the two changes of the mean from block to block, and `swings`
half the span of the values in each block. Both are `NaN` where this time is shorter than `LEAST_SPAN`;
all three are `NaN` where `field` is empty or contains `NaN`.
"""
function course(change, times, field)
    first_window = isempty(field) ? nothing : findfirst(>=(maximum(field) / 2), field)
    first_window === nothing &&
        return (; grown = NaN, steps = (NaN, NaN), swings = (NaN, NaN, NaN))
    first_point = first_window + 1
    late = change[first_point:end]
    last(times) - times[first_point] >= LEAST_SPAN ||
        return (; grown = times[first_point], steps = (NaN, NaN), swings = (NaN, NaN, NaN))
    blocks = [late[((q - 1) * length(late) ÷ 3 + 1):(q * length(late) ÷ 3)] for q in 1:3]
    means = [sum(b) / length(b) for b in blocks]
    return (;
        grown = times[first_point], steps = (means[2] - means[1], means[3] - means[2]),
        swings = Tuple((maximum(b) - minimum(b)) / 2 for b in blocks))
end

# The courses of the energy, relative to its start, of the momentum and of the field energy of a run, as
# columns of its last row. The field energy of a window stands at its end, and the first one also at the start.
function course_columns(sol)
    # σ₁² + σ₂² is the mean of ∫ φₓ² dx over a window, twice the field energy
    field = vec(sum(abs2, sol.charge_singular_values; dims = 1)) ./ 2
    t = sol.potential.times
    energy = course(sol.energy ./ sol.energy[1] .- 1, t, field)
    momentum = course(sol.momentum .- sol.momentum[1], t, field)
    own = course([field[1]; field], t, field)
    columns(name, c) = (; (Symbol(name, "_step_", i) => s for (i, s) in pairs(c.steps))...,
        (Symbol(name, "_swing_", i) => s for (i, s) in pairs(c.swings))...)
    return (; energy.grown, columns("energy", energy)..., columns("momentum", momentum)...,
        columns("field", own)...)
end

"""
    size_part(p; T, times, settings…)

All rows of one problem. The keywords are the settings of the study; the tests pass smaller ones.
"""
function size_part(
        p; T = FINAL_TIME, times = TIMES, rows = mode_rows(p), meshes = mesh_rows(),
        points = POINTS, fine = REFERENCE, coarse = COARSE_REFERENCE, projected = PROJECTED)
    at = error_points(p, points)
    reference = splitting_reference(p, fine, T)
    f = Dict(t => history_values(reference.history, step_count(t, fine.dt), p, at)
    for t in times)
    charge_at(t) = reference.charge[:, step_count(t, fine.dt) + 1]
    other = splitting_reference(p, coarse, T)
    records = NamedTuple[(; row = "coarse reference", path = "-", method = "splitting", t,
                             status = "converged",
                             errors(
                                 history_values(other.history, step_count(t, coarse.dt), p, at),
                                 f[t], p)...) for t in times]
    source = splitting_reference(p, projected, T).charge
    for row in rows
        # this name is none of `DUAL_ROWS`, so no row pays for a dual residual
        named = (; row..., name = "$(row.name), $(row.path)")
        new = measured() do
            own, sol = flow_map_records(p, named, T, times, at, f, charge_at(T))
            sol === nothing ? own :
            [own[1:(end - 1)]..., (; own[end]..., course_columns(sol)...)]
        end
        # a run that stopped keeps the count of its size
        append!(records,
            [(; numbers = 4 * row.K * step_count(r.t, row.h),
                 r..., row = row.name, row.path,
                 label_numbers = 2 * r.labels) for r in new])
        append!(records, measured(() -> particle_records(p, row, times, charge_at)))
        if row.part == 1
            append!(records, measured(() -> history_records(p, row, T, times, at, f)))
            append!(records, projection_records(p, row, source, projected.dt, times, at, f))
        end
        if (row.K, row.path) == (12, "h=0.25") && haskey(new[end], :kicks_of_labels)
            n = new[end].kicks_of_labels ÷ (5 * row.substeps)
            append!(records,
                measured(() -> particle_records(
                    p, row, (T,), charge_at; name = "equal evaluations", n)))
        end
    end
    for interpolation in (:splines, :fourier), row in meshes

        append!(records, measured(() -> mesh_records(p, interpolation, row, times, at, f)))
    end
    return records
end

# The part at a small size, so that the rows of the study hold no compilation.
function warm_up(p)
    rows = mode_rows(p; sizes = (12,), velocities = (_, _) -> 256)
    small = (nx = 32, nv = 128, dt = 0.25, K = 12)
    size_part(
        p; T = 3.0, times = (1.0, 2.0, 3.0), rows, meshes = mesh_rows(; places = (8,)),
        points = (nx = 8, nv = 64, shifts = 2), fine = small, coarse = small,
        projected = (; small..., dt = 1 / 16))
    return nothing
end

# ---- the readings of the rows ----

# The rows of a table as dictionaries of strings.
function read_rows(path)
    columns, rows... = split.(filter(!startswith('#'), readlines(path)), '\t')
    return [Dict(zip(columns, row)) for row in rows]
end
number(row, column) = something(tryparse(Float64, get(row, column, "-")), Inf)
whole(row, column) = something(tryparse(Int, get(row, column, "-")), Inf)

# Particles have no f.
measures_of(method) = method == "particles" ? (:charge,) : MEASURES

"""
    sizes_of(rows, times)

The sizes of one path of one method, in the order of their stored numbers at the last time. `f` and
`charge` are the largest errors over the times, `Inf` where one is missing and `NaN` where one is.
`energy` and `momentum` hold the largest change and its course at the last time.
"""
function sizes_of(rows, times)
    names = unique(row["row"] for row in rows)
    sizes = map(names) do name
        own = filter(row -> row["row"] == name, rows)
        by_time = Dict(number(row, "t") => row for row in own)
        at(t) = get(by_time, t, Dict{String, String}())
        final = at(last(times))
        largest(column) = maximum(number(at(t), column) for t in times)
        function invariant(q)
            (; size = largest(q),
                steps = Tuple(number(final, "$(q)_step_$i") for i in 1:2),
                swings = Tuple(number(final, "$(q)_swing_$i") for i in 1:3))
        end
        (; name, size = parse(Int, match(r"\d+", name).match),
            numbers = whole(final, "numbers"),
            label_numbers = whole(final, "label_numbers"), f = largest("f"),
            charge = largest("charge"), grown = get(final, "grown", "-"),
            energy = invariant("energy"), momentum = invariant("momentum"),
            field = invariant("field"),
            converged = all(t -> get(at(t), "status", "") == "converged", times))
    end
    return sort!(sizes; by = s -> s.numbers)
end

# The first index from which on every entry holds, or `nothing`.
function holds_from(ok)
    i = findlast(!, ok)
    i === nothing && return firstindex(ok)
    return i == lastindex(ok) ? nothing : i + 1
end

"""
    reading(sizes, measure, level, reference_error)

The first size from which on each size converged and has an error that is, with the error of the reference,
at most `level`. `status` is `reached` for two or more such sizes, `last size only` for one, `not reached`
for none, and `unresolved` where the error of the reference is above a third of the level. `above` is the
next smaller size of the path, which does not have this property, so the smallest count of the method on this
path lies above `above` and is at most `numbers`. The sum of the two errors is rounded to 12 digits, so that
decimals whose sum is the level are within it.
"""
function reading(sizes, measure, level, reference_error)
    largest = last(sizes).numbers
    nothing_found(status) = (;
        status, size = "-", above = largest, numbers = "-", label_numbers = "-")
    3 * reference_error <= level || return (; nothing_found("unresolved")..., above = "-")
    within(s) = round(s[measure] + reference_error; sigdigits = 12) <= level
    i = holds_from([s.converged && within(s) for s in sizes])
    i === nothing && return nothing_found("not reached")
    s = sizes[i]
    return (; status = i == length(sizes) ? "last size only" : "reached", size = s.name,
        above = i == 1 ? 0 : sizes[i - 1].numbers, s.numbers,
        label_numbers = isfinite(s.label_numbers) ? s.label_numbers : "-")
end

# Whether the mean moves by more than the largest swing, and steadily: both steps have one sign, and none is
# more than twice the other.
function moves_steadily((; steps, swings))
    abs(sum(steps)) > maximum(swings) &&
        1 / 2 <= steps[2] / steps[1] <= 2
end

"""
    drift_answer((; size, steps, swings), field, round_off)

Whether the change of an invariant drifts in time after the growth of an instability. `size` is its largest
value, `steps` and `swings` are those of `course`, also in `field`, the course of the field energy.

  - `bounded`: the change is at most `round_off`; or its mean moves from the first to the last block by at
    most the largest swing, or has stopped, with a last step of at most a quarter of the first. The swing of
    the last block is also at most twice that of the first.
  - `drift`: the mean moves steadily and by more than the largest swing, and the field energy does not. An
    oscillation about as slow as the run has this answer too.
  - `undecided`: anything else. The time after the growth is too short, or the state still changes steadily,
    or the mean moves faster or slower and has not stopped, or the swing grows.
"""
function drift_answer((; size, steps, swings), field, round_off)
    size <= round_off && return "bounded"
    all(isfinite, (size, steps..., swings...)) || return "undecided"
    if moves_steadily((; steps, swings))
        return moves_steadily(field) ? "undecided" : "drift"
    elseif abs(sum(steps)) > maximum(swings)
        abs(steps[2]) <= abs(steps[1]) / 4 || return "undecided"
    end
    return swings[3] <= 2 * swings[1] ? "bounded" : "undecided"
end

"""
    window_answer(size, longer, round_off)

Whether the window controls the largest change `size` of an invariant. `longer` is that of the same size with
the next longer window, `nothing` where the path has none, and `Inf` where that run did not converge.

  - `-`: there is no longer window.
  - `controlled`: the change is at most `round_off`, or at most half of `longer`.
  - `not controlled`: it is more than twice `longer`.
  - `undecided`: anything between, where an error that does not depend on the window can be the larger one,
    or a run that stopped, whose `size` is not finite.
"""
function window_answer(size, longer, round_off)
    longer === nothing && return "-"
    isfinite(size) || return "undecided"
    (size <= round_off || size <= longer / 2 < Inf) && return "controlled"
    return size > 2 * longer ? "not controlled" : "undecided"
end

# The four answers on the invariants of one size, with those of `coarser`, the sizes with a longer window.
function invariant_answers(s, coarser, mass)
    i = findfirst(c -> c.name == s.name, coarser)
    longer(q) = i === nothing ? nothing : coarser[i].converged ? coarser[i][q].size : Inf
    return (; energy_drift = drift_answer(s.energy, s.field, ROUND_OFF),
        energy_window = window_answer(s.energy.size, longer(:energy), ROUND_OFF),
        momentum_drift = drift_answer(s.momentum, s.field, ROUND_OFF * mass),
        momentum_window = window_answer(s.momentum.size, longer(:momentum), ROUND_OFF *
                                                                            mass))
end

"""
    robustness(sizes, measures, reference_errors; coarser = nothing, mass = 1)

The four observations on one path, each as the name of the first size from which on it holds, or `none`:
each window converged; twice the size has smaller errors of f and of the charge, or the error was at most
three times that of the reference; no error is above 1, that of f = 0 and of a uniform charge; and for a run
with the reports of the flow map, no answer on the energy and the momentum is `not controlled`. `coarser` are
the same sizes with a longer window. `robust` is the largest of the four. `drift` and `undecided` name the
sizes with such an answer. They fail nothing: a slow bounded oscillation can have the answer `drift` too.
"""
function robustness(sizes, measures, reference_errors; coarser = nothing, mass = 1)
    n = length(sizes)
    double(i) = findfirst(s -> s.size == 2 * sizes[i].size, sizes)
    falls(i, j) = all(measures) do m
        sizes[j][m] < sizes[i][m] || sizes[i][m] <= 3 * reference_errors[m]
    end
    refined = [double(i) === nothing || falls(i, double(i)) for i in 1:n]
    # a size without its double says nothing, so the last pair has to be among the sizes
    falling = holds_from(refined)
    pair = findlast(i -> double(i) !== nothing, 1:n)
    (pair === nothing || falling === nothing || falling > pair) && (falling = nothing)
    bounded = holds_from([all(m -> s[m] <= 1, measures) for s in sizes])
    found = (; converged = holds_from([s.converged for s in sizes]), falling, bounded)
    named = (;)
    if coarser !== nothing
        answers = [values(invariant_answers(s, coarser, mass)) for s in sizes]
        found = (;
            found..., invariants = holds_from(["not controlled" ∉ a for a in answers]))
        function names_with(answer)
            names = [s.name for (s, a) in zip(sizes, answers) if answer in a]
            return isempty(names) ? "none" : join(names, ", ")
        end
        named = (; drift = names_with("drift"), undecided = names_with("undecided"))
    end
    robust = any(isnothing, values(found)) ? nothing : maximum(values(found))
    text(i) = i === nothing ? "none" : sizes[i].name
    return (; map(text, (; found..., robust))..., named...)
end

# The rows of one method on one path.
on_path(rows, method, path) = filter(r -> r["method"] == method && r["path"] == path, rows)

function method_paths(rows)
    return unique((r["method"], r["path"])
    for r in rows
    if r["method"] ∉ ("splitting", "projected potential") &&
        r["path"] != "equal evaluations")
end

function reference_errors(rows, times)
    own = filter(r -> r["method"] == "splitting" && number(r, "t") in times, rows)
    return (; f = maximum(number.(own, "f")), charge = maximum(number.(own, "charge")))
end

# The path with the smallest `count` in the readings `found` of one level, and with the smaller `other`
# count of two equal ones. Where no path reaches the level, the row says what the paths have instead.
function smallest(found, count, other)
    for status in ("reached", "last size only")
        own = filter(r -> r.status == status, found)
        isempty(own) || return argmin(r -> (r[count], r[other]), own)
    end
    first(found).status == "unresolved" && return first(found)
    return argmax(r -> r.above, found)
end

# The stored numbers for each level: one row for each path, and for each method the path with the
# smallest count of the potentials or values, and that with the smallest count of the labels.
function number_rows(problem, rows, times)
    δ = reference_errors(rows, times)
    records = NamedTuple[]
    for measure in MEASURES, level in LEVELS, method in unique(first.(method_paths(rows)))
        measure in measures_of(method) || continue
        found = map(last.(filter(p -> p[1] == method, method_paths(rows)))) do path
            sizes = sizes_of(on_path(rows, method, path), times)
            (; problem, measure, level, method, path,
                reading(sizes, measure, level, δ[measure])...)
        end
        append!(records, found)
        push!(records, (; smallest(found, :numbers, :label_numbers)..., path = "smallest"))
        method == "flow map" && push!(records,
            (; smallest(found, :label_numbers, :numbers)...,
                path = "smallest count of the labels"))
    end
    return records
end

# The error of each run of the flow map over that of the best known member of its space of potentials with
# the same map: the projected potential, or a run with at most as many modes and the same windows, here or
# in `earlier`, the rows of `flow_map_runs.jl`. The best member has at most this error, so the factor of
# the run over the best approximation is at least the factor of the table.
function factor_rows(problem, rows, earlier, times)
    members = [filter(r -> r["method"] in ("flow map", "projected potential"), rows);
               [merge(r, Dict("path" => "earlier: $(r["row"])"))
                for r in earlier if r["method"] == "flow map"]]
    records = NamedTuple[]
    for run in filter(r -> r["method"] == "flow map", rows), measure in MEASURES

        t = number(run, "t")
        t in times || continue
        same = filter(
            m -> number(m, "t") == t && number(m, "h") == number(run, "h") &&
                 number(m, "K") <= number(run, "K") &&
                 isfinite(number(m, String(measure))),
            members)
        isfinite(number(run, String(measure))) || continue
        best = argmin(m -> number(m, String(measure)), same)
        projected = only(filter(
            m -> m["method"] == "projected potential" &&
                 number(m, "K") == number(run, "K"),
            same))
        bound = number(best, String(measure))
        push!(records,
            (; problem, measure, path = run["path"], row = run["row"], t,
                error = number(run, String(measure)),
                projected = number(projected, String(measure)), bound,
                bound_from = "$(best["method"]), K=$(best["K"]), $(best["path"])",
                factor = number(run, String(measure)) / bound))
    end
    return records
end

# The path of the flow map with the next longer window. A quarter of the labels has no path with a longer
# window of its own, so it is compared with all labels.
const LONGER = Dict("h=0.25" => "h=0.5", "h=0.25, a quarter of the labels" => "h=0.5",
    "h=0.5" => "h=1, 2 substeps")

# The sizes of the flow map on the path with the next longer window, none where there is no such path.
function coarser_sizes(rows, path, times)
    sizes_of(
        on_path(rows, "flow map", get(LONGER, path, "none")), times)
end

# The largest changes of the energy and the momentum of each run of the flow map, and the answers on them.
function invariant_rows(problem, p, rows, times)
    return [(; problem, path, row = s.name, s.grown, energy = s.energy.size,
                momentum = s.momentum.size, invariant_answers(s, coarser, period(p))...)
            for (method, path) in method_paths(rows) if method == "flow map"
            for coarser in (coarser_sizes(rows, path, times),)
            for s in sizes_of(on_path(rows, method, path), times)]
end

function robustness_rows(problem, p, rows, times)
    δ = reference_errors(rows, times)
    records = NamedTuple[]
    for (method, path) in method_paths(rows)
        sizes = sizes_of(on_path(rows, method, path), times)
        coarser = method == "flow map" ? coarser_sizes(rows, path, times) : nothing
        push!(records,
            (; problem, method, path,
                robustness(sizes, measures_of(method), δ; coarser, mass = period(p))...))
    end
    for method in unique(r.method for r in records)
        own = filter(r -> r.method == method, records)
        count_of = count(r -> r.robust != "none", own)
        push!(records, (;
            problem, method, path = "all", robust = "$count_of of $(length(own)) paths"))
    end
    return records
end

const EARLIER = joinpath(@__DIR__, "..", "docs", "src", "scripts", "flow_map")

# The four readings of the row tables in `dir`.
function readings(dir; problems = PROBLEMS, times = TIMES, earlier = EARLIER)
    tables = [(String(name), p, read_rows(joinpath(dir, "flow_map_sizes_$name.tsv")))
              for (name, p) in pairs(problems)]
    return (;
        numbers = reduce(vcat, number_rows(name, rows, times)
        for (name, _, rows) in tables),
        factors = reduce(vcat,
            factor_rows(name, rows, read_rows(joinpath(earlier, "flow_map_$name.tsv")), times)
            for (name, _, rows) in tables),
        invariants = reduce(vcat, invariant_rows(name, p, rows, times)
        for (name, p, rows) in tables),
        robustness = reduce(vcat, robustness_rows(name, p, rows, times)
        for (name, p, rows) in tables))
end

# The first line of a table names the machine after the commit.
machine() = "$(Sys.CPU_THREADS) threads of $(Sys.CPU_NAME)"

function sizes_main(args; read_commit = commit)
    o = parse_arguments(args; part = "readings")
    known = Dict("readings" => nothing, (String(name) => p
    for (name, p) in pairs(PROBLEMS))...)
    p = choose(known, "part", o.part)
    # the checkout can move while a part runs, so the commit is read first
    revision = read_commit() * ", " * machine()
    BLAS.set_num_threads(1)
    FFTW.set_num_threads(Threads.nthreads())
    if p === nothing
        for (name, rows) in pairs(readings(o.results_dir))
            println("wrote ", write_table("sizes_$name", rows, revision))
        end
    else
        warm_up(p)
        println("wrote ", write_table("sizes_$(o.part)", size_part(p), revision))
    end
    return nothing
end

abspath(PROGRAM_FILE) == @__FILE__() && sizes_main(ARGS)
