# Errors against stored numbers

`scripts/flow_map_sizes.jl` runs [the flow-map method](../manual/flowmap.md) from small sizes on to
``t = 30`` and measures its errors against its stored numbers. Beside it stand the numerical flow
iteration and particles, both with a splitting of the same order 4, and meshes that are evolved. The
methods keep different things, so this page states the conditions of each comparison. The tables hold
for these three problems, sizes and times only.

```
julia --threads=4 --project=scripts scripts/flow_map_sizes.jl --part landau --results-dir <dir>
julia --threads=4 --project=scripts scripts/flow_map_sizes.jl --part readings --results-dir <dir>
```

The parts `landau`, `two_stream` and `bump_on_tail` are runs of their own, and each writes the rows of one
problem. The part `readings` runs no method. It reads the three tables of rows in the directory and writes
the tables of this page. The files are in `docs/src/scripts/flow_map/`.

## How this page relates to the flow-map runs

[The flow-map runs](flow_map.md) has the same problems, the same reference and the same error points. Its
row `condition` compares one error with a limit that was fixed before its runs, three times the error of a
compressed history. Those answers stay there as the record of that rule. They are no part of this page.
Here no error and no ratio of errors decides anything: the page gives the stored numbers for three levels
of the error, and whether each method behaves regularly on neighbouring sizes. The rows with 8, 12 and 16
modes and windows of 0.25 have the same settings and the same errors on both pages. The full history and
the particles of the other page take Strang steps of order 2.

## The sizes

A **path** is a sequence of sizes whose other settings follow a fixed rule. All settings were fixed before
the first run, and none was changed after it.

| method | size | paths | stored numbers |
|:--|:--|:--|:--|
| `flow map` | ``K`` = 2, 3, 4, 6, 8, 12, 16 modes | windows of 0.25, of 0.5, and of 1 with 2 substeps; windows of 0.25 with a quarter of the labels | potentials: ``4K`` for each window; labels: 2 for each label |
| `full history` | the same ``K`` | the first three | ``2K`` for each kick |
| `particles` | the same ``K`` | all four | 2 for each particle |
| `mesh, splines`, `mesh, fourier` | ``n_x`` = 8, 12, 16, 24, …, 256 places | ``n_v / n_x`` = 4, 8, 16, 32 | ``n_x n_v`` |

- **Two counts.** The potentials of the flow map are its result: with the formula of ``f_0`` they give
  ``f`` at any point. The labels are what a run needs to go on. The two counts are never added here. The
  weight of a label follows from its first position, so it is not counted.
- **Labels.** There are ``4K`` places and the smallest multiple of 256 velocities with
  ``k_{\max} T \Delta v \le 0.7``, or a quarter of these velocities.
- **Order.** Each method takes Suzuki's composition of order 4, with 5 kicks in a window or in a substep.
  The meshes take steps of 0.25. The full history evaluates ``f_0`` on ``4K \times 512`` points at each
  kick.
- **Meshes.** The values of ``f`` on the mesh are the whole state. Each drift and each kick shifts an
  interpolant in one direction: cubic splines, or the Fourier series of the values. The mesh is periodic
  on the velocity span of the labels. It has at most ``2^{18}`` points, half of those of the reference.
  The reference is a mesh with the Fourier series too, so the splines are the independent method of the
  two, and a Fourier mesh with many points is close to the reference by construction.

## Which size reaches an error

The error of a size is the largest one at ``t`` = 10, 20 and 30. A path **reaches** a level from the first
size on from which each size converged and has an error that is, with the error of the reference, at most the
level. A single size that is below the level by chance does not count.

- `numbers` is the count of that size, and `above` that of the next smaller size that was run, which does
  not have the property, or 0 where the first size of the path has it. The smallest count on this path lies
  between the two. No value is interpolated.
- `last size only` marks a path on which only its largest size is within the level.
- `not reached` marks a path without such a size. `above` is then the largest count that was run.
- `unresolved` marks a level below three times the error of the reference.
- `smallest` is the path of a method with the smallest `numbers`, and `smallest count of the labels` that of
  the flow map with the smallest `label_numbers`. Both are chosen after the runs, from 3 or 4 paths of each
  method. Where no path reaches the level, the row holds a path with `last size only`, or else the largest
  count that was run.

`f` is the relative ``\ell^2`` error of ``f``, and `charge` that of ``\int f \, dv - 1``. For particles,
which have no ``f``, `charge` is the error of their density in ``K`` modes against all modes of the
reference.

```@setup sizes
using Markdown, VlasovMethods

function rows_of(name)
    path = joinpath(pkgdir(VlasovMethods), "docs", "src", "scripts", "flow_map",
        "flow_map_sizes_$name.tsv")
    columns, rows... = split.(filter(!startswith('#'), readlines(path)), '\t')
    return [Dict(zip(columns, row)) for row in rows]
end
function table(name, columns; rows = r -> true)
    text(cells) = "| " * join(cells, " | ") * " |\n"
    return Markdown.parse(text("`" .* columns .* "`") * text(fill(":--", length(columns))) *
                          join(text([replace(r[c], "_" => "\\_") for c in columns])
                               for r in rows_of(name) if rows(r)))
end
levels(problem) = table("numbers",
    ["measure", "level", "method", "path", "status", "size", "above", "numbers", "label_numbers"];
    rows = r -> r["problem"] == problem && startswith(r["path"], "smallest"))
# the three levels of the chosen rows beside each other, one line for each value of the columns `keys`
function beside(keys, chosen)
    rows = filter(chosen, rows_of("numbers"))
    function cell(r)
        r["status"] == "unresolved" && return "unresolved"
        r["status"] == "not reached" && return "not reached, $(r["above"])"
        return "$(r["above"]) … $(r["numbers"])" *
               (r["method"] == "flow map" ? " ($(r["label_numbers"]))" : "") *
               (r["status"] == "reached" ? "" : ", last size only")
    end
    lines = map(unique([r[k] for k in keys] for r in rows)) do key
        own = filter(r -> [r[k] for k in keys] == key, rows)
        "| " * join([replace.(key, "_" => "\\_"); cell.(own)], " | ") * " |\n"
    end
    return Markdown.parse("| " * join(["`" .* keys .* "`"; "10 %"; "3 %"; "1 %"], " | ") * " |\n|" *
                          ":--|"^(length(keys) + 3) * "\n" * join(lines))
end
summary_of_levels() = beside(["problem", "measure", "method", "path"], r -> startswith(r["path"], "smallest"))
paths(problem) = beside(["measure", "method", "path"],
    r -> r["problem"] == problem && !startswith(r["path"], "smallest"))
factors(problem) = table("factors",
    ["measure", "row", "t", "error", "projected", "bound", "factor"];
    rows = r -> r["problem"] == problem && r["path"] == "h=0.25")
robust() = table("robustness",
    ["problem", "method", "path", "converged", "falling", "bounded", "invariants", "robust", "drift",
        "undecided"])
invariants(problem) = table("invariants",
    ["path", "row", "grown", "energy", "energy_drift", "energy_window", "momentum", "momentum_drift",
        "momentum_window"];
    rows = r -> r["problem"] == problem)
costs(problem) = table(problem,
    ["method", "path", "row", "numbers", "label_numbers", "f", "charge", "seconds", "load"];
    rows = r -> r["t"] == "30.0" && r["method"] != "projected potential" &&
                r["path"] in ("h=0.25", "equal evaluations", "nv = 16 nx"))
nothing
```

### Strong Landau damping

```@example sizes
levels("landau") # hide
```

### Two streams

```@example sizes
levels("two_stream") # hide
```

### Bump on the tail

```@example sizes
levels("bump_on_tail") # hide
```

## Reading of the tables

A cell holds `above … numbers`, with the count of the labels of a flow map in brackets, or the largest count run.

```@example sizes
summary_of_levels() # hide
```

- **Levels without a size.** For two streams, 1 % in ``f`` is `unresolved`, because the error of the reference
  is 6.9e-3. No mesh up to its largest size reaches 3 % in ``f`` or 1 % in the charge for two streams, or 1 %
  in ``f`` for the bump on the tail, and no mesh with splines 1 % in ``f`` for Landau damping. No particles
  reach 1 % in the charge, and they reach 3 % for the bump on the tail only. For the flow map, 1 % in the
  charge for two streams is `last size only`, on the path with windows of 1.
- **Robustness of the flow map.** For Landau damping, `robust` is `K=2` with windows of 0.25, `K=8` with 0.5,
  and `K=3` with 1 and with a quarter of the labels. For the two other problems it is `K=2` on each path.
- **Energy.** Its largest relative changes with windows of 0.25, 0.5 and 1, and with a quarter of the labels, are
  8.7e-6, 1.3e-4, 9.1e-4 and 8.7e-6 for Landau damping, 1.3e-7, 2.9e-6, 1.1e-5 and 1.1e-6 for two streams, and
  3.8e-7, 6.1e-6, 1.0e-4 and 3.9e-7 for the bump on the tail. Each row with a longer window is `controlled`.
- **Drift of the energy.** All rows of Landau damping are `bounded`. Two streams have `drift` for `K` = 6, 8, 12
  and 16 with windows of 0.5, where the largest change is 2.9e-6, and with windows of 1 and 2 substeps, where it
  is 1.1e-5. No row with windows of 0.25 has it, and five of these are `undecided`, one of them with a quarter of
  the labels. All 28 rows of the bump on the tail are `undecided`, because less than ``4\pi`` is left after the
  growth. `undecided` says neither yes nor no. `drift` means "moves steadily up to ``t = 30``", which a slow
  oscillation does too: a run to ``t = 30`` cannot tell a drift from an oscillation as slow as the run.
- **Momentum.** It changes by at most 3.6e-14. Each row is `bounded`, and `controlled` if it has a longer window.
- **Factors.** They are lower bounds of the factor over the best approximation. Over all paths, sizes and times
  they go from 1 to 5834 in ``f`` and 11620 in the charge for Landau damping, to 44.1 and 58.5 for two streams,
  and to 32.0 and 26.9 for the bump on the tail, each largest one with a quarter of the labels.

## Robustness

Each column holds the first size of a path from which on the statement holds for every larger size, or
`none`. A program computes them from the rows.

- `converged`: the solve of each window converged. A mesh, the full history and particles have no solve, and
  the statement is that their errors are finite.
- `falling`: twice the size has a smaller error of ``f`` and of the charge. An error of at most three times
  that of the reference counts as fallen.
- `bounded`: no error at ``t`` = 10, 20 and 30 is above 1, that of ``f = 0`` and of a uniform charge.
- `invariants`, for the flow map only: no answer of the next section is `not controlled`.
- `robust`: the largest of these sizes. The row `all` counts the paths that have one.
- `drift` and `undecided`: the sizes with such an answer in the next section. They fail nothing.

```@example sizes
robust() # hide
```

## The energy and the momentum

The update of all labels over a window is [symplectic](../manual/flowmap.md#The-structure) where its solve
converged. A symplectic method need not keep the energy or the momentum itself. Their changes can be large.
What counts is that they stay bounded, and that the length of the window controls them. So the tables print
the largest change, and its size fails no run. A run to ``t = 30`` shows no long-time behaviour, and the
answers here do not say more than the time that they saw. Only the answer `not controlled` fails a run.

**`drift`** is judged after the growth of an instability, because the change of an invariant depends on the
state and grows with it. `grown` is the end of the first window with half of the largest field energy of the
run. The time from there to the end is cut into three equal blocks.

- `drift`: the mean moves from the first to the last block by more than the largest swing in a block, half the
  span of its values. It moves steadily: both steps have one sign, and none is more than twice the other. The
  field energy does not move steadily in this sense.
- `bounded`: the mean moves by at most the largest swing, or its last step is at most a quarter of the first.
  The swing of the last block is at most twice that of the first.
- `undecided`: anything else. This holds where less than ``4\pi`` is left after the growth, two periods of the
  plasma oscillation, where the state still changes steadily, and where the change gets faster.

The answer `drift` means "moves steadily up to ``t = 30``". A bounded oscillation about as slow as the run has
it too, and only a longer run separates the two, so this answer fails no run. A drift over the run of less
than about twice the amplitude of the oscillation is not seen.

**`window`** compares the largest change with that of the same size with the next longer window, 0.5 for 0.25
and 1 for 0.5. It is `controlled` where it is at most half of it, and `not controlled` where it is more than
twice as large. Between the two, an error that does not depend on the window can be the larger one, and the
answer is `undecided`, as it is where the run with the longer window did not converge. Windows of 1 have no
longer window, so their answer is `-`. The path with a quarter of the labels has no longer window of its own,
so it is compared with all labels at the window 0.5. An answer `not controlled` on this path can come from the
labels and not from the window.

A change of at most ``10^{-10}``, of the energy relative to its start and of the momentum per unit of mass, is
at the level of round-off. It counts as `bounded` and, where there is a longer window, as `controlled`. This
level only helps a run.

### Strong Landau damping

```@example sizes
invariants("landau") # hide
```

### Two streams

```@example sizes
invariants("two_stream") # hide
```

### Bump on the tail

```@example sizes
invariants("bump_on_tail") # hide
```

## The error of the run and of its trial space

The best approximation of the solution by potentials with ``K`` modes and windows of the length ``h`` is
the solution of a nonlinear problem in ``4K`` unknowns for each window, and it is not computed here. The table
gives an **upper bound** of its error. `projected` is the error of one member of the trial space: the
``L^2`` projection in time of the potential of a reference run. `bound` is the smallest error of all members
that are known, which are this one and the runs with at most ``K`` modes and the same windows, here and on the
page of the flow-map runs. It is taken for each measure and each time by itself. `factor` is the error of the
run divided by `bound`, so the factor over the best approximation is **at least** `factor`. A factor of 1
says that no better member is known. The column `bound_from` of the file names the member of each bound. A
factor gives no verdict on a method. The tables show windows of 0.25 with all labels, and the file holds every
path.

### Strong Landau damping

```@example sizes
factors("landau") # hide
```

### Two streams

```@example sizes
factors("two_stream") # hide
```

### Bump on the tail

```@example sizes
factors("bump_on_tail") # hide
```

## Each path

A cell holds `above … numbers` for one level: the count of the next smaller size, and that of the first size
that reaches the level, with the count of its labels in brackets for the flow map. `not reached` stands with the
largest count that was run. The sizes are in `flow_map_sizes_numbers.tsv`.

### Strong Landau damping

```@example sizes
paths("landau") # hide
```

### Two streams

```@example sizes
paths("two_stream") # hide
```

### Bump on the tail

```@example sizes
paths("bump_on_tail") # hide
```

## Errors and times at the end

`seconds` is the time of a run to ``t = 30`` without the evaluation of its errors. Each part first runs every
method at a small size, so a row holds no compilation: `compile_seconds` in the files is what was compiled
during the row, its errors included. The first line of each file names the commit, the machine, the Julia
version and the threads. The machine is an NVIDIA DGX Spark with 10 Cortex-X925 and 10 Cortex-A725 cores
(aarch64), of which the line names one type, and each part had 4 threads of Julia 1.13.6.

**The times were measured beside other programs**, one run for each row, so a small difference between two rows
says nothing. `load` is the load average over one minute at the start of the row. Over the rows that have it, it
goes from 3.3 to 65.2 for `landau`, from 9.3 to 48.5 for `two_stream` and from 4.7 to 24.3 for `bump_on_tail`.
It is above 25 in 9, 225 and none of the 448 rows with a load in these parts, so the seconds of `two_stream` in
particular do not compare methods. No statement of this page uses the seconds. The script as it is computes the
`full history` with the same values in less time than at the commit of the tables, so the seconds of these rows
are too long. `landau` and `two_stream` ran twice from the same commit, because the load reached 94 in their
first runs. The tables are those of the second runs, and only `seconds` and `load` differ between the two.

The tables show one path of each method, windows of 0.25 and meshes with ``n_v = 16 n_x``, and the particles
with as many kicks of all labels as the run with 12 modes. The files hold every path.

### Strong Landau damping

```@example sizes
costs("landau") # hide
```

### Two streams

```@example sizes
costs("two_stream") # hide
```

### Bump on the tail

```@example sizes
costs("bump_on_tail") # hide
```

## Limits

The final time is 30, and linear Landau damping was not run. ``f_0`` is a formula in all three problems; data
on a mesh would add their own count to the flow map and to the full history. The meshes have equal steps in
``x`` and in ``v`` and no adaptation.
