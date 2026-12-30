- **`scripts/flow_map_sizes.jl`** measures the errors of the flow-map method against its stored numbers,
  from 2 modes on, to `t = 30` for strong Landau damping, two streams and a bump on the tail. Beside it
  stand the numerical flow iteration and particles with a splitting of order 4, and semi-Lagrangian
  meshes with cubic splines and with Fourier series. The page "Errors against stored numbers" of the
  manual gives, for each problem, the stored numbers of each method for errors of 10 %, 3 % and 1 %, with
  the potentials and the labels as two counts, and the sizes from which on each method behaves regularly.
  The files of the page hold, for each run of the flow map, the error beside an upper bound of the error
  of its trial space, and say, where the run can decide it, whether the energy and the momentum drift up
  to `t = 30` and whether the window controls their changes.
