# Kerr fluxes near the separatrix (GSN)

Authors: Yucheng Yin. Computed with GeneralizedSasakiNakamura.jl (GSN, version 0.10.0, private branch).

Orbit-averaged gravitational-wave fluxes of bound timelike Kerr geodesics just outside the separatrix, on a tensor grid in
spin `a`, inclination `x`, eccentricity `e` and separatrix distance `d`. They drive the transition-to-plunge (ITP) trajectories of
GenericITP. The layout follows the LISA 0PA flux datasets: this description, a machine-readable
`separatrix_fluxes_metadata.json`, the per-point table `dataset_kerr_separatrix_gsn.dat`, and the master table
`separatrix_fluxes.csv` that the package reads.

## Files

| file | content |
|---|---|
| `dataset_kerr_separatrix_gsn.dat` | every grid point, one row per point, fluxes at infinity and the horizon kept apart, with metadata |
| `dataset_kerr_separatrix_gsn_offgrid.dat` | points off the grid (400 Sobol validation points, calibration and probe points), same columns |
| `separatrix_fluxes_missing.tsv` | grid points without a result yet (GSN errors, skipped points), with the reason |
| `separatrix_fluxes_bad.tsv` | grid points with an inconsistent GSN result, left out of the master table |
| `separatrix_fluxes.csv` | master table read by `SeparatrixFluxes` (see below); totals infinity + horizon |
| `separatrix_fluxes_metadata.json` | the same information as this file, machine readable |
| `build_summary.json` | row counts of the last build |

The two `.dat` tables and the missing list were built by `build_flux_dataset.py` (in the git history, commit c8352a4) from the per-point TOML files on the Caltech
HPC Cluster (one TOML per GSN call, which also keeps every scalar the solver returns):
`tasks/20261115_sep_flux_phase1/out_prodA`, `out_prodB` (phase 1 production) and
`tasks/20261121_itp_sepflux_ext/out/{tier1,tier2,tier3,rerun1,cal}` (2026-11-21 extension).

## Format of the `.dat` tables

Tab-separated, no header. One orbit per row:

    a  p  e  x  E_inf  E_hor  Lz_inf  Lz_hor  Q_inf  Q_hor  total_modes  cost  branch  e_grid  d  p_sep  kind  tol  GSN  batch

- `a, p, e, x`: the orbit of the GSN call (`p` semi-latus rectum, `x` = cos of the orbital inclination as in KerrGeodesics,
  `x > 0` prograde). For `kind = circ` the orbit is the unstable spherical orbit (`e = 0`, `p` = its radius).
- `E_inf ... Q_hor`: signed energy, axial angular momentum and Carter-constant fluxes per unit coordinate time, at infinity and
  at the horizon (same convention as the LISA GSN datasets; losses of the orbit are `E_inf + E_hor` etc.).
- `total_modes`: symmetry-weighted mode count of the solver; `cost`: elapsed solver time in seconds of the retained call
  (one core), not allocated core-hours.
- `branch`: `P` prograde (`x > 0`), `R` retrograde (`x < 0`), `Z` the Schwarzschild node (`a = 0`, `x = 1` only).
- `e_grid, d`: the grid coordinates. `d = p - p_sep(a, e_grid, x)` with `p_sep = KerrGeodesics.kerr_geo_separatrix(a, e_grid, x)`;
  `d = 0` is the limit point, the unstable spherical orbit at `r_u = p_sep / (1 + e_grid)` reached by the homoclinic orbit
  (`kind = circ`); `d > 0` rows have `kind = orbit`, `e = e_grid`, `p = p_sep + d`.
- `tol`: requested GSN tolerance; `GSN`: short commit of the GSN version of that row; `batch`: production batch (below).

## Grid

| direction | coordinate used for interpolation | nodes |
|---|---|---|
| `d` | `s = 1/(ln(1/d) + 5)`, `d = 0` (`s = 0`) is a node | 0, 1e-4, 3e-4, 1e-3, 3e-3, 0.01, 0.03, 0.05, 0.1, 0.15, 0.2, 0.3, 0.5, 1.0 |
| `e` | Chebyshev-Lobatto in `sqrt(e)`, two patches | [0, 0.700067]: 0, 0.000637, 0.00958, 0.043754, 0.119511, 0.241077, 0.393788, 0.545862, 0.658484, 0.700067; [0.700067, 0.9]: 0.747699, 0.847665, 0.9 |
| `a` prograde | Lobatto in `-ln(1 - a)`, two patches | [0, 0.95]: (0), 0.08649, 0.295969, 0.527633, 0.710479, 0.828036, 0.894601, 0.929283, 0.945499, 0.950213; [0.95, 0.99]: 0.966563, 0.985047, 0.99 |
| `a` retrograde | Lobatto in `sqrt(1 - a)` | (0), 0.05354, 0.199476, 0.399375, 0.605438, 0.77735, 0.894375, 0.95786, 0.983836, 0.99 |
| `x` | Radau nodes `(1 + cos(2 k pi / (2n - 1)))/2`, k = 0 ... n-1, per branch (sign flipped for retrograde); `x = 0` excluded | n = 7 for a < 0.6, n = 12 for a >= 0.6 |

`a = 0` is computed only at `x = 1` (branch `Z`); its fluxes at other `x` follow from spherical symmetry
(`E` independent of `x`, `Lz = x L`, `Q = 2 (1 - x^2) L_orbit L`). Totals: 187 `(branch, a, x)` cells of the base spin range,
plus 36 cells of the prograde high-spin patch; up to 15 `e` nodes and 14 `d` nodes per cell.

## Production

- **Phase 1** (2026-11-18/19, `batch = phase1`): 18,700 points, `e <= 0.700067`, d nodes 0 ... 0.3 (10), `a <= 0.95` prograde.
  `tol = 1e-8` for `e <= 0.4`, `1e-6` above. GSN 823ad14 (one point acb2adf). About 3,000 core-hours.
- **Extension** (2026-11-21 ..., GSN 869e816, then 9116fc3 from 2026-11-22 11:10 UTC; SWSH 1.5.0, KerrGeodesics 0.5.2):
  - `tier1`: d = 3e-4, 0.15, 0.5, 1.0 on every phase-1 cell and e node (7,480 points);
  - `tier1_repair`: 23 retrograde cells (mostly a >~ 0.9, x ~ 0-, e = 0.55-0.7) whose phase-1 d nodes scattered by 2-7e-3,
    recomputed at `tol = 1e-8` (230 points; these rows replace the phase-1 rows);
  - `tier2`: the e patch [0.700067, 0.9] on every cell, 14 d nodes (7,854 points);
  - `tier3`: the prograde spin patch a = 0.966563, 0.985047, 0.99, 12 x nodes, all 13 e nodes, 14 d nodes (6,552 points);
  - `rerun`: points that failed or hit an n cap, recomputed with 9116fc3 (a fixed larger `nmax` for cap hits);
  - `rerun_9ecae91`: GSN errors, skipped points and orphaned points recomputed with GSN 9ecae91 (2026-11-23/24), including
    30 points computed by the GSN thread with the same version (identical where both exist), plus one point computed by the
    GSN thread with 9ecae91 and `tail_levin = false`;
  - `rerun_7154833`: the points still missing or inconsistent on 2026-11-24, recomputed with GSN 7154833 (default
    `tail_levin = :auto`, trapezoid unless the grid exceeds `Nmax`; 4 threads for the slowest), job limit 9 h 50 min,
    frozen 2026-11-25 08:20 UTC. Also 10 n-cap check points with 3x `nmax` (`RN_`).
- Tolerance rule as in phase 1. Each point is one single-core GSN call (`Teukolsky_pointparticle_flux(a, p, e, x; tol)`).

## Accuracy

- GSN: at `tol = 1e-6` the flux error is 1e-6 to 1e-5 against `tol = 1e-8` (worst at a = 0.9). Reruns of 100 phase-1 nodes
  with GSN 869e816 agree with 823ad14 to <= 2.4e-5 (median 1e-9). The 2026-11-22 GSN fix (9116fc3, complex-path reflection
  amplitudes at high l) leaves normal points bit-identical; affected points failed loudly and were recomputed.
- Interpolation of the phase-1 table (nested barycentric, see below) against the 400 validation points: relative `E` error
  median 1.9e-5, 90% 1.0e-4, max 1.7e-3 (the worst in the retrograde branch, e = 0.6-0.7). The extension adds d nodes
  where the d direction was weakest and replaces the noisy retrograde cells; its interpolation will be validated against the
  off-grid probes when the production is complete.

## Interpolation (master table)

`separatrix_fluxes.csv` holds the totals (infinity + horizon) on the grid nodes, `branch,a,x,e,d,Edot,Ldot,Qdot,tol`, losses
positive; it is built from `dataset_kerr_separatrix_gsn.dat` by `build_master_table.py`, leaving out the points listed in
`separatrix_fluxes_bad.tsv` (`find_bad_points.py`; both in the git history, commit c8352a4). `src/Trajectory/SeparatrixFluxes.jl` interpolates it one direction at
a time with barycentric Lagrange interpolation, within the patch that holds the point: `d` in `s = 1/(ln(1/d) + 5)`, patches
[0, 0.3] (12 nodes, `d = 0` included) and [0.3, 1] (3 nodes); `e` in `sqrt(e)` on the deficit `1 - F/F_u` (`ln F_u` for
`F_u`), patches [0, 0.700067] and [0.700067, 0.9]; `x` on `ln E`, `L/E` and `Q`; `a` in `-ln(1 - a)` (prograde, patches
[0, 0.950213] and [0.950213, 0.99]) or `sqrt(1 - a)` (retrograde) on `ln E`, `L/E`, `Q`, with the `a = 0` node from symmetry.
Beyond `d = 1` the values are continued with a tanh blend in `ln d`.

Grid points without a usable result (still computing at the last build, GSN errors, or listed as bad) are filled and carry
`tol = filled`: interior `d` nodes along `d`; `F_u` along `e` (`ln E`, `L/E`, `Q` in `sqrt(e)`); in the high-spin prograde
patch along `a` from the patch nodes at the same `(x, e, d)`; otherwise by the `d`-shape of the line taken along `e`.

## Validation (relative `E` error of the master table, frozen 2026-11-25)

| set | points | median | 90% | max |
|---|---:|---:|---:|---:|
| 400 Sobol points (phase-1 range) | 400 | 3.3e-5 | 9.0e-5 | 6.4e-4 |
| off-grid, e = 0.7-0.9, all spins (VE) | 128 | 5.7e-4 | 1.8e-3 | 3.4e-3 |
| off-grid, prograde a = 0.95-0.99, e <= 0.9 (VA) | 64 | 2.2e-4 | 2.1e-3 | 7.1e-3 |
| off-grid, e = 0.766 / 0.828 (calibration) | 72 | 5.0e-4 | 1.0e-3 | 5.7e-3 |

Julia (`SeparatrixFluxes.jl`) and the Python reference agree to 4e-15; `FluxSlice` and the nested order agree to 7e-7.
Splitting `d` at 0.3 reduced the largest errors at `d > 0.5` from 6e-1 to 7e-3. `sqrt(e)` instead of the earlier `e^0.4`
changes the 400-point statistics by less than the GSN tolerance.

Frozen state: 40,586 grid rows, of which 30 carry `tol = filled` (grid points without a finished run at the freeze and
the points of `separatrix_fluxes_bad.tsv`).

## Known gaps and issues

- `separatrix_fluxes_missing.tsv`: grid points without a result at the last build (still running when the 3-day job limit is
  reached, or GSN errors). Cuber 2026-11-24: points not finished within the job limit are given up and filled.
- `separatrix_fluxes_bad.tsv`: points with `status = ok` whose GSN result is inconsistent (horizon flux far larger than the
  flux at infinity, or `E_inf` jumping along `d`). All are prograde a = 0.985 / 0.99, x = 0.84-0.98, e = 0.9, pericentre
  close to the horizon. At the freeze 9 come from GSN 9116fc3 and one from 7154833 (a = 0.99, x = 0.981, d = 0.15,
  `E_hor = -2.9e5`); 9ecae91 and 7154833 recomputed most of the earlier ones correctly. Reported to the GSN thread.
- n-sum truncation: 457 points (mostly e = 0.85 / 0.9 at low spin or near polar) reached the automatic `nmax` cap. Six of ten
  check points recomputed with 3x `nmax` (GSN 7154833) changed `E` by 7e-5, 5e-4, 1.1e-3, 1.4e-3, 3.0e-3 and 8.2e-3 (median
  1.2e-3, the largest at a = 0.086, x = 0.015, e = 0.9); these six now carry the recomputed values. The other cap points are
  not recomputed; their `E` may be low by about 1e-3 (up to ~1e-2 near the pole at e = 0.9).
- Old tail-Levin m-tail shortcut: 6,061 grid points computed with GSN versions before 7154833 started tail Levin at some n
  shell (`r_tail_levin_start_*` set; mostly e = 0.85 / 0.9), which may have dropped part of the later shells. The size is
  being measured by the GSN thread with a reference point; until then these points are kept. The six n-cap checks above also
  include this effect (all six had tail Levin in the old run).
- The slowest points (prograde a >= 0.967, x >= 0.84, e >= 0.66, pericentre close to the horizon) take 25 to more than 45
  core-hours each; the cost per mode grows with the frequency, so the time grows about as `n_max^2`.
- Two points (a = 0.945, x = 0.927, d = 1 and a = 0.950, x = 0.981, d = 1, e = 0.9) stopped the l sum at `lmax = 68` with a
  warning.
