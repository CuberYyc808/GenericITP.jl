# dev

Scripts for development; none of them is part of the package or of `Pkg.test()`. Most run on a cluster with the package
loaded from a checkout (`JULIA_LOAD_PATH="<env>:<path>/GenericITP.jl:@stdlib" julia --project=<env> dev/<script>.jl`).

**Maintained tools**

| file | what it does |
|---|---|
| `cluster_tests.sh` | submits the full test suite (`test/full`), one job per set |
| `make_example_notebook.py` | writes `examples/itp_example.ipynb` (no outputs) and `example_check.jl` |
| `example_check.jl` | the notebook's computations without the plots |
| `build_flux_dataset.py`, `find_bad_points.py`, `build_master_table.py` | build `data/separatrix_fluxes.csv` from the GSN flux runs (the first one reads the cluster run folders) |
| `flux_point.jl`, `assemble_points.jl`, `small_e.jl` | one-point flux tables from direct GSN fluxes |

**`live/`**: benchmarks and diagnostics behind the numbers in the README and the docs: `bench_case.jl` (trajectory and
waveform of one case, saved for comparison), `wf_save.jl` / `wf_compare.jl` (waveform differences by time window),
`waveform_parts.jl`, `node_parts.jl`, `table_cost.jl`, `ift_profile.jl` (where the waveform time goes), `gl_osc.jl`,
`gl_check.jl`, `kernel_check.jl`, `quad_check.jl` (checks of the numerical building blocks), `retro_limit.jl`,
`retro_pole.jl`, `case_diag*.jl` (the limits listed in the README), `window_trace.jl`, `isso_chi.jl` (the anchor window
and the polar-phase iteration).

**Investigations kept for the record.** The other scripts (`debug_*.jl`, `table2d*.jl`, `a0_*.jl`, `scan.jl`, ...) and
`norm_table/` (a precomputed norm table, abandoned for the norms evaluated along the trajectory) document earlier
versions of the model. They may not run against the current API. `RESULTS_20261119.md` is a log of one of those rounds.
