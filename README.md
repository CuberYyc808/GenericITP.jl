# GenericITP.jl

Inspiral–transition–plunge (ITP) of a point particle into a Kerr black hole on a generic orbit, and its gravitational
waves through merger, ringdown and the late-time tail.

```
src/
├── GenericITP.jl      module, includes, exports
├── Common/            shared by both parts
│   ├── Kerr.jl            potentials, osculating orbit, separatrix energy, photon ring
│   ├── Interface.jl       AbstractSourceTrajectory / SourceState: what the waveform needs from a trajectory
│   ├── Numerics.jl        small numerical helpers
│   ├── Provenance.jl      package versions and git commits of a result
│   └── IO.jl              save_result: one HDF5 file per orbit
├── Trajectory/        the trajectory of (a, e, x, mu, U_a, chi_a)
│   ├── SeparatrixFluxes.jl  publication table of GSN fluxes (data/), nested barycentric interpolation, FluxSlice
│   ├── FluxTable2D.jl     one model for every e: one-point tables on a grid in e; flux_grid(a, x)
│   ├── FluxTable.jl       one-point table: fluxes F(d) and profile norms N(d), splines in ln d
│   ├── TableBuilder.jl    a table for a new separatrix point: GSN fluxes, adiabatic path, torus norms
│   ├── ForcedGeodesic.jl  radiation profile, Eqs. (17)-(25); forward and backward legs
│   ├── Anchor.jl          last-apocentre anchor, window (dE_-, dE_+), U_a
│   ├── ITPTrajectory.jl   both legs + the KerrGeodesics plunge geodesic; itp_trajectory
│   ├── Crossing.jl        ingoing / outgoing separatrix crossing (KerrGeodesics root classes)
│   ├── Circular.jl        e = 0: transition from the ISSO
│   └── Geodesic.jl        KerrGeodesics plunge geodesic as a source trajectory
└── Waveform/          the waveform of any trajectory (moved from GenericPlunge.jl)
    ├── Window.jl, Nodes.jl, Segments.jl   turn-on window, Mino-time source nodes
    ├── SNKernel.jl                        SN-IBP kernel, GSN Y_radial (ISEM), SWSH
    ├── Spectrum.jl, IFT.jl                adaptive frequency sampling, inverse transform
    └── Waveform.jl                        itp_waveform
```

```julia
using GenericITP
T  = itp_trajectory(0.9, 0.6, 0.5, 1e-5, 0.2, pi/3)      # (a, e, x, mu, U_a, chi_a): fluxes from the publication table
crossing(T)                                              # :ingoing or :outgoing
cycle_fluxes(T)                                          # per-cycle <E'>, <Lz'> against the table (adiabatic side)
landmarks(T); apocentres(T)                              # Mino times: anchor, light ring, horizon; apocentres of the history
constants(T, 5.0)                                        # (E, Lz, Q) at Mino time 5; constants(T) of the plunge geodesic
grid = flux_grid(0.9, 0.5)                               # the model for (a, x), built once and cached
T64 = itp_trajectory(0.9, 0.6, 0.5, 1e-5, 0.2, pi/3; flux=grid, n_back=64)   # long history
S  = isso_trajectory(0.9, 0.5, 1e-5, pi/2; flux=grid)                        # e = 0 (ISSO; x = 1 is the ISCO)
S2 = isso_trajectory(0.9, 0.5, 1e-5, pi/2; flux=grid, e=0.01, phase=0.0)     # small e: epicycle on the same model
wf = itp_waveform(T; modes=[(2, m) for m in -2:2], obs=(pi/6, 0))   # observer (theta_obs, phi_obs); default (pi/2, 0), edge-on
wf.u, wf.hmodes[1], wf.h                                 # retarded time, r h_lm/mu of modes[1], and their sum r (h_+ - i h_x)/mu
save_result("run.h5", wf)
separatrix_fluxes(SeparatrixFluxes(), 0.9, 0.6, 0.5, 0.01) # (Edot, Ldot, Qdot) at (a, e, x, d)
```

Fluxes: the publication table data/separatrix_fluxes.csv (18,700 GSN points: a up to 0.95 prograde, 0.99 retrograde,
all x except 0, e <= 0.7, d <= 0.3) with its nested barycentric interpolation; against 400 direct GSN validation points the
energy flux has a median relative error of 1.9e-5 and a 90% quantile of 1.0e-4. One model covers every e: one-point tables
(norms on their adiabatic paths) at e = 0, 0.01, ..., 0.7 interpolated in e^2, the radial-force constant switched on smoothly
between e = 0.02 and 0.05. Below e ~ 0.025 the anchor start fails (the anchor apocentre merges with the unstable orbit);
use the small-e start of `isso_trajectory`, which runs the same equations.

Conventions: G = c = M = 1, waveforms per unit mu. The anchor (last apocentre) is at lambda = 0; by default the
history runs back through 3 apocentres and the source is switched on over the earliest radial period. v = t + r* and the
horizon-regular azimuth vanish on the future horizon.

Development: depends on local checkouts of GeneralizedSasakiNakamura.jl (0.10) and SpinWeightedSpheroidalHarmonics.jl
(1.4.1) and on KerrGeodesics 0.5. `test/runtests.jl` (`Pkg.test()`) is only a load test. The full suite is in `test/full` and
runs on the cluster in the existing Figure 1 environment, one job per set with `dev/cluster_tests.sh`, or all sets in one
process: `JULIA_LOAD_PATH="$ENV:<path>/GenericITP.jl:@stdlib" julia --project=$ENV test/full/runtests.jl`.

One-point tables can still be built from direct GSN fluxes: `gsn_fluxes` on the fixed-e family and on the unstable
spherical orbit, then `build_flux_table` and `write_flux_table` (dev/small_e.jl; dev/flux_point.jl runs one point per
array task).

Limits found so far (dev/ scans, 2026-11-19):
* On a one-point table the radial-force constant k_R grows like 1/e^2 as e -> 0; the grid model switches it off below
  e = 0.02 (the <Lz'> error this leaves is O(e^2)).
* e > 0.7 is outside the publication table: the e direction is clamped at 0.7.
* The table range d <= 0.3 limits the history: mu = 1e-4 reaches d = 0.23 after 32 cycles.
