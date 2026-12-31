# The flow-map runs

`scripts/flow_map_runs.jl` runs [the flow-map method](../manual/flowmap.md) to ``t = 30`` and
measures its errors, its stored numbers and its evaluations, beside other methods. The methods keep
different things, so this page states the conditions of each comparison. The tables hold for these
problems, sizes and times only.

```
julia --threads=4 --project=scripts scripts/flow_map_runs.jl --part landau
```

The parts are `order`, `structure`, `landau`, `two_stream` and `bump_on_tail`. Each one is a run of
its own and writes `flow_map_<part>.tsv` to `--results-dir`. The tables of this page are the files in
`docs/src/scripts/flow_map/`. The first line of each file names the commit, the Julia version and the
threads of its run.

[Errors against stored numbers](flow_map_sizes.md) runs the same problems from smaller sizes on. It
applies no limit to an error, and the answers of the row `condition` on this page stay as they are.

## The problems

| part | ``f_0(x, v)`` with ``M(v) = e^{-v^2/2} / \sqrt{2\pi}`` | ``L`` | cut of the labels | limit of the charge error |
|:--|:--|:--|:--|--:|
| `landau` | ``(1 + 0.5 \cos 0.5x) \, M(v)`` | ``4\pi`` | ``[-6, 6]`` | 2.38e-2 |
| `two_stream` | ``(1 + 0.05 \cos 0.5x) \, v^2 M(v)`` | ``4\pi`` | ``[-6, 6]`` | 1.14e-2 |
| `bump_on_tail` | ``(1 - 0.03 \cos 0.3x) \, (0.9 M(v) + 0.2 \, e^{-2 (v - 4.5)^2} / \sqrt{2\pi})`` | ``2\pi / 0.3`` | ``[-6, 7.5]`` | 2.82e-2 |

The limit is three times the charge error at ``t = 30`` of a compressed exact history of the
potential. That history is the smallest one with an error of ``f`` of at most 1e-2 in a separate study
of representations, which has its own reference:

| part | stored numbers | error of ``f`` | charge error |
|:--|--:|--:|--:|
| `landau` | 72 | 4.576e-3 | 7.947e-3 |
| `two_stream` | 384 | 9.176e-3 | 3.803e-3 |
| `bump_on_tail` | 660 | 7.206e-3 | 9.416e-3 |

## The settings

- **Rows of the flow-map method.** The ladder has ``K`` = 8, 12 and 16 modes, with windows of the
  length 0.25, ``4K`` places in ``x`` and the smallest multiple of 256 velocities with
  ``k_{\max} T \Delta v \le 0.7``. Each other row changes one setting of the row `K=12`: the window,
  the places, the velocities, or the grid of the labels, which becomes a lattice of as many labels with
  one of two random shifts. The window of the length 1 has 2 substeps.
- **Reference.** A splitting method of order 4 on 256 × 2048 points with the step 0.1 and 48 modes,
  for ``|v| \le 8``, or 10 for `bump_on_tail`. The row `coarse reference` is the same method on
  128 × 1024 points with the step 0.2 and 32 modes. Its difference from the reference stands for the
  error of the reference.
- **Errors.** `f` is the relative ``\ell^2`` error of ``f`` on two grids of 64 × 1024 points with random
  shifts, for ``|v| \le 6``, or 10 for `bump_on_tail`. `charge` is that of ``\int f \, dv - 1`` on the
  same points. `label_charge` is that of the density coefficients 1 to ``K`` of the labels, at the end
  of the run. A method that keeps labels only, or returns only final labels as `Gauss collocation`
  does here, has no `f` and no `charge`.
- **Condition.** A row meets it when each window converged and its charge error at ``t = 30`` plus the
  error of the reference is at most the limit. A problem is `met` when two neighbouring rows of the
  ladder meet it, `unresolved` when the error of the reference is above a third of the limit, and
  `not_met` else. The row `condition` holds the answer as its `status` and the limit as its `charge`.

The other methods have the 12 modes of the row `K=12`:

- **`full history`** is the numerical flow iteration of M. Kirchhart and R. P. Wilhelm, *The numerical
  flow iteration for the Vlasov–Poisson equation*, SIAM J. Sci. Comput. 46, A1972–A1997 (2024),
  [doi:10.1137/23M154710X](https://doi.org/10.1137/23M154710X), with Strang steps, 48 × 512 points and
  as many kicks for a value of ``f`` as the flow map. It keeps the force of each kick.
- **`particles`** are the labels of the row in the force of the same modes, with Strang steps. With
  equal kicks they have as many kicks as a path of the flow map has. With equal evaluations they have
  as many kicks of all labels as its run, each sweep of the solver included. They keep the labels.
- **`Gauss collocation`** has 2 stages, with the windows and the labels of the row.
- **`compressed`** is the potential of the row, compressed after the run to the rank ``R`` with ``M``
  modes and ``m`` clamped cubic splines in time, or with all ``2N`` time functions of the ``N`` windows
  (`splines = 0`). It keeps ``R (2M + m)`` or ``R (2M + 2N)`` numbers. The candidates have ``R`` in 1,
  2, 3, 4, 6, 8, 11, 15, 20, ``M`` from 1 to 12, and ``m`` in 12, 16, 24, 32, 48, 64, 96. A potential
  has at most the rank ``2M``, and at most the rank ``m``, or ``2N`` with all time functions, so a
  candidate with a higher ``R`` is left out, and so is one that keeps no fewer numbers than the run.
  In the order of the numbers, the rows are the first candidate with a charge error at ``t = 30`` of at
  most the limit, and the first with at most 1.5 times that of the run. The selection uses the reported
  error at that one time. It leaves out a candidate whose error on a quarter of the points is above
  twice the larger open target. `rank 1`, with all modes and time functions, is the control.

## The machine and the times

The tables come from one run of each part on an NVIDIA DGX Spark with 10 Cortex-X925 and 10
Cortex-A725 cores (aarch64), with 4 threads of Julia 1.13.5. At most two parts ran at a time, beside
other jobs. The load averages over one minute at the start of the parts were:

| `order` | `structure` | `landau` | `two_stream` | `bump_on_tail` |
|--:|--:|--:|--:|--:|
| 22.2 | 27.3 | 31.3 | 22.2 | 19.2 |

So `seconds` is a time under load, and a small difference between two rows says nothing: for `landau`
the row `K=12` took longer than the row with twice its places. It is the time of the run without the
evaluation of its errors. The first row of a method in a part, such as `K=8`, includes the compilation
of the method. `coarse reference` does not, because the reference runs before it.

```@setup runs
using Markdown, VlasovMethods

function table(part, columns; rows = r -> true)
    path = joinpath(pkgdir(VlasovMethods), "docs", "src", "scripts", "flow_map", "flow_map_$part.tsv")
    lines = split.(filter(!startswith('#'), readlines(path)), '\t')
    index = [findfirst(==(c), lines[1]) for c in columns]
    chosen = filter(l -> rows(Dict(zip(lines[1], l))), lines[2:end])
    text(cells) = "| " * join(cells, " | ") * " |\n"
    return Markdown.parse(text("`" .* columns .* "`") * text(fill(":--", length(columns))) *
                          join(text(l[index]) for l in chosen))
end
errors(part) = table(part, ["row", "t", "status", "f", "charge", "label_charge"])
costs(part) = table(part,
    ["row", "K", "labels", "h", "rank", "splines", "numbers", "per_time", "kicks", "kicks_of_labels",
        "seconds"];
    rows = r -> r["t"] == "30.0" && r["row"] != "condition")
reports(part) = table(part,
    ["row", "t", "energy", "momentum", "residual", "iterations", "singular_value", "window_number",
        "second_singular_value", "dual_residual"];
    rows = r -> r["method"] == "flow map" && r["row"] != "condition")
nothing
```

## Order and structure

`error` is the largest error of a position or a velocity of a label at ``t = 2``, for 8 modes and
32 × 256 labels, against the classical Runge–Kutta method with 1024 steps in the labels' own field.
`reference_change` is the largest change of a position in that solution at half as many steps. The
particle-in-cell method takes 5 steps in each window ``h``.

```@example runs
table("order", ["problem", "method", "h", "error", "order", "reference_change"]) # hide
```

`defect` is ``|\det J - 1|`` for the map of a characteristic, and the relative defect of
``\sum_p w_p \, dX_p \wedge dV_p`` for the update of all labels. Each claim stands beside a control, a
scheme that does not have the property.

```@example runs
table("structure", ["claim", "method", "K", "labels", "h", "windows", "defect"]) # hide
```

## The columns of the problems

Each problem has three tables.

- **The errors.** `status` says whether each window up to the time `t` converged. A compression has the
  status of its run. The splitting, the full history and the particles have no solve.
- **The costs of the whole run.** `labels` is the number of labels, or of points for `full history`, and
  `K` the number of modes, ``M`` for a compression. `numbers` is what the method stores for its result:
  ``4K`` for each window of the flow map, ``2K`` for each kick of the full history, and 2 for each
  particle. For `Gauss collocation`, `numbers` lists the same ``4K`` per window as the hypothetical cost
  of storing its degree-1 potential history; `gauss_collocation` in the script returns only the final
  labels and sweep count without retaining a potential history, so `f`, `charge`, `per_time` and `kicks`
  are left blank. The count omits the formula of ``f_0``, and the labels that a flow-map or Gauss run
  needs to go on. `per_time` is `numbers` divided by the time. `kicks` is the number of evaluations of
  the force for one value of ``f``, and `kicks_of_labels` that of each label in the run, each sweep of
  the solver included and the reports omitted.
- **The reports of the flow map**, up to the time `t`. `energy` is the largest relative change and
  `momentum` the largest change. `residual`, `iterations`, `window_number` and `second_singular_value`,
  the ratio of the two singular values of the potential of a window, are the largest values, and
  `singular_value` is the smallest one. `dual_residual` is that of the window that ends at `t`, for the
  three rows that differ in the window alone.
  [The reports of a window](../manual/flowmap.md#The-reports-of-a-window) defines them.

## Strong Landau damping

```@example runs
errors("landau") # hide
```

```@example runs
costs("landau") # hide
```

```@example runs
reports("landau") # hide
```

## Two streams

```@example runs
errors("two_stream") # hide
```

```@example runs
costs("two_stream") # hide
```

```@example runs
reports("two_stream") # hide
```

## Bump on the tail

```@example runs
errors("bump_on_tail") # hide
```

```@example runs
costs("bump_on_tail") # hide
```

```@example runs
reports("bump_on_tail") # hide
```

## Reading of the tables

Each error is one at ``t = 30``, and each change is one of the row `K=12`. Three values are in the order
`landau`, `two_stream`, `bump_on_tail`.

- **Strong Landau damping meets the condition.** The ladder has the charge errors 1.15e-2, 7.34e-3 and
  4.60e-3, the reference 1.1e-4, and the limit is 2.38e-2. The answer holds for the grid of labels: the
  two lattices with as many labels have 4.63e-2 and 4.05e-2, above the limit. The window of the length 1
  changed the error most, to 6.24e-2.
- **Two streams do not meet the condition.** The ladder has 1.72e-2, 9.77e-3 and 7.33e-3, the reference
  2.82e-3, and the limit is 1.14e-2. Of the ladder, only `K=16` meets it. `labels in x doubled` and
  `labels in v doubled` are below the limit too, at 9.99e-3 and 1.056e-2 with the error of the reference.
  `K=12` is above it only with that error, at 1.26e-2. The step to 8 modes changed the error most.
- **The bump on the tail meets the condition.** The ladder has 4.06e-3, 2.40e-3 and 1.73e-3, the
  reference 3.4e-4, and the limit is 2.82e-2. The window of length 1 changed the error most, to 9.56e-3.
- **Stored numbers per unit of time.** `K=12` keeps 192. Its compressions keep 1.9, 8.0 and 7.6 for the
  limit, without the error of the reference, and 2.4, 7.2 and 56 for 1.5 times the error of the run.
  They need the whole run first. The control `rank 1` has the charge errors 0.13, 0.18 and 0.66.
- **The full history** keeps 480 per unit of time, 14400 in all, with 600 kicks for a value of ``f``, as
  `K=12`. With Strang steps and 48 × 512 points its charge errors are 6.48e-3, 4.25e-3 and 2.16e-3.
- **The particles** keep 319488, 319488 and 221184 numbers and give no ``f``. Their label charge errors
  are 9.35e-2, 3.30e-2 and 1.10e-2 with 600 kicks, and 9.36e-2, 3.43e-2 and 1.01e-2 with the 8355, 8405
  and 8310 kicks of the run of `K=12`, whose own are 9.33e-2, 3.43e-2 and 1.01e-2.
- **The dual residual is no bound for these errors.** The largest ratios of the charge error to it are
  43, 54 and 1.1, each in the row `K=12` at ``t = 30``.
