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
| `separatrix_fluxes.csv` | master table read by `SeparatrixFluxes` (see below); totals infinity + horizon |
| `separatrix_fluxes_metadata.json` | the same information as this file, machine readable |
| `build_summary.json` | row counts of the last build |

The two `.dat` tables and the missing list are built by `dev/build_flux_dataset.py` from the per-point TOML files on the Caltech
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
  - `rerun`: points that failed or hit an n cap, recomputed with 9116fc3 (a fixed larger `nmax` for cap hits).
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
positive; it is built from `dataset_kerr_separatrix_gsn.dat`. `src/Trajectory/SeparatrixFluxes.jl` interpolates it one
direction at a time with barycentric Lagrange interpolation, within the patch that holds the point: `d` in
`s = 1/(ln(1/d) + 5)` over all 14 nodes, with `d = 0` as a node; `e` in `sqrt(e)` on the deficit `1 - F/F_u` (`ln F_u` for
`F_u`), patches [0, 0.700067] and [0.700067, 0.9]; `x` on `ln E`, `L/E` and `Q`; `a` in `-ln(1 - a)` (prograde, patches
[0, 0.950213] and [0.950213, 0.99]) or `sqrt(1 - a)` (retrograde) on `ln E`, `L/E`, `Q`, with the `a = 0` node from symmetry.
Beyond `d = 1` the values are continued with a tanh blend in `ln d`.

Version of 2026-11-23 (provisional): base spin range complete in `e` to 0.9 and `d` to 1 (34,034 rows). Grid points still
being computed (0.8%) are filled by interpolation along `d` (interior `d` nodes) or along `e` (`d = 0` and `d = 1`) and
carry `tol = filled`. The high-spin prograde patch (a = 0.966563 ... 0.99) is added when its cells are complete; until then
prograde spins above 0.950213 are extrapolated.

Validation of this version (relative `E` error): the 400 Sobol points median 3.2e-5, 90% 8.9e-5, max 6.4e-4; 48 off-grid
points with e = 0.766 and 0.828 (8 cells, d = 1e-4, 0.01, 0.3) median 6.3e-4, 90% 1.1e-3, max 5.7e-3 (the largest at retrograde a = 0.99, x ~ 0).
`sqrt(e)` instead of the earlier `e^0.4` changes the 400-point statistics by less than the GSN tolerance.

## Known gaps

`separatrix_fluxes_missing.tsv` lists grid points without a result. As of the last build these are e = 0.9 prograde points
with x >= 0.93 where GSN (869e816 and 9116fc3) stops with "ISEM GSN log-scaled state is nonfinite" or "recurrence failed:
coefficient_too_large" (about 10% of that class), points of that class cancelled to save core-hours, and one point with a
non-finite (l, m) = (45, -44) mode at omega ~ -2.6e-6. They will be recomputed after the GSN fix.
