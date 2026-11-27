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
│   ├── LiveNorms.jl       the flux model along the trajectory (default): table fluxes, norms from torus averages
│   ├── ForcedGeodesic.jl  radiation profile, Eqs. (17)-(25); forward and backward legs
│   ├── Anchor.jl          last-apocentre anchor, window (dE_-, dE_+), U_a
│   ├── ITPTrajectory.jl   both legs + the KerrGeodesics plunge geodesic; itp_trajectory
│   ├── Crossing.jl        ingoing / outgoing separatrix crossing (KerrGeodesics root classes)
│   ├── Circular.jl        e = 0: transition from the ISSO
│   ├── Geodesic.jl        KerrGeodesics plunge geodesic as a source trajectory
│   ├── FluxTable.jl       one-point table read from a file (the production tables of the regression tests)
│   ├── TableBuilder.jl    torus averages (torus_average); builder of one-point tables
│   └── FluxTable2D.jl     flux_grid(a, x): the tabulated form of the model (one-point tables on a grid in e)
└── Waveform/          the waveform of any trajectory (moved from GenericPlunge.jl)
    ├── Window.jl, Nodes.jl, Segments.jl   turn-on window, Mino-time source nodes
    ├── SNKernel.jl                        SN-IBP kernel, GSN Y_radial (ISEM), SWSH
    ├── Spectrum.jl, IFT.jl                adaptive frequency sampling, inverse transform
    └── Waveform.jl                        itp_waveform
```

```julia
using GenericITP
T  = itp_trajectory(0.9, 0.85, 0.5, 1e-5, 0.2, pi/3)     # (a, e, x, mu, U_a, chi_a); a few seconds, nothing to prepare
crossing(T)                                              # :ingoing or :outgoing
landmarks(T); apocentres(T)                              # Mino times: anchor, light ring, horizon; apocentres of the history
constants(T, 5.0)                                        # (E, Lz, Q) at Mino time 5; constants(T) of the plunge geodesic
T2 = itp_trajectory(0.9, 0.85, 0.5, 1e-5, 0.7, pi/3; window=anchor_window(T), n_back=11)   # another U_a, longer history: no new search
S  = isso_trajectory(0.9, 0.5, 1e-5, pi/2)               # e = 0 (ISSO; x = +-1 is the ISCO)
wf = itp_waveform(T; modes=[(2, m) for m in -2:2], obs=(pi/6, 0))   # observer (theta_obs, phi_obs); default (pi/2, 0), edge-on
wf.u, wf.hmodes[1], wf.h                                 # retarded time, r h_lm/mu of modes[1], and their sum r (h_+ - i h_x)/mu
wf8 = itp_waveform(T2; turn_on=(9, 7))                   # source switched on between the 9th and 7th apocentre before the anchor
save_result("run.h5", wf)
separatrix_fluxes(SeparatrixFluxes(), 0.9, 0.6, 0.5, 0.01) # (Edot, Ldot, Qdot) at (a, e, x, d)
```

`examples/itp_example.ipynb` goes through every setting of the two calls.

**Fluxes.** The publication table data/separatrix_fluxes.csv (about 4e4 GSN points: a up to 0.99, all x except 0,
e <= 0.9, d <= 1; data/README_separatrix_fluxes.md) with its nested barycentric interpolation; at 400 off-grid GSN points
the energy flux has a median relative error of 2e-5. The trajectory takes the fluxes at the osculating (d, e), with the
first order in x - x_s. Between d = 0 and the first node d = 1e-4 it uses the whirl law F = F_u - f/(ln(1/d) + C) through
the two nodes, with C from the radial period (the table's polynomial in 1/(ln(1/d) + 5) is off by per cents there).

**Norms.** N_E, N_L and k_R of the radiation profile are torus averages on the osculating orbit (`torus_average`: uniform
nodes in the Mino-time radial phase, a few tens of nodes at any separatrix distance). `itp_trajectory` evaluates them along
the way, on a lattice in (d, e) that it fills where the trajectory goes (`LiveFlux`, src/Trajectory/LiveNorms.jl): 100-200
nodes per trajectory, 1e-5 from the exact averages. k_R is switched on smoothly between e = 0.02 and 0.05 (it grows like
1/e^2) and keeps its d = 1e-4 value closer to the separatrix. `flux_grid(a, x)` is the tabulated form of the same model
(one-point tables on a grid in e, as in the first version of the package); trajectories of the two agree to 3e-3 M in t_LR.

**Run time** (one core). A trajectory: 1-6 s, most of it the search for the anchor window (about twenty trial
integrations, Brent's method on the whirl time); another U_a or n_back with the same window: under a second. A waveform
mode: about a minute.

**Limits.**
* Below e ~ 0.025 the anchor start fails (the anchor apocentre merges with the unstable orbit); use `isso_trajectory`.
* Near-polar retrograde orbits are not covered: Eq. (24) divides by dR/dLz, which vanishes at r_0 = 2 - 2aE/Lz, and for
  Lz < 0 small this radius lies on the trajectory. `itp_trajectory` says so (for a = 0.9 this is x between about -0.35 and 0).
* The flux table ends at e = 0.9 and a = 0.99; x = 0 is not in it.
* The ends of the anchor window are defined to about 1e-12 in dE (the integration tolerance amplified by the whirl).

Conventions: G = c = M = 1, waveforms per unit mu. The anchor (last apocentre) is at lambda = 0; by default the
history runs back through 3 apocentres and the source is switched on over the earliest radial period. v = t + r* and the
horizon-regular azimuth vanish on the future horizon.

Development: depends on local checkouts of GeneralizedSasakiNakamura.jl (0.10) and SpinWeightedSpheroidalHarmonics.jl
(1.5) and on KerrGeodesics 0.5.2. Precompiling the package runs two trajectories (src/Precompile.jl), so that the first
`itp_trajectory` of a session is not slowed down by compilation. `test/runtests.jl` (`Pkg.test()`) is only a load test. The full suite is in `test/full` and
runs on the cluster in the existing Figure 1 environment, one job per set with `dev/cluster_tests.sh`, or all sets in one
process: `JULIA_LOAD_PATH="$ENV:<path>/GenericITP.jl:@stdlib" julia --project=$ENV test/full/runtests.jl`.

One-point tables can still be built from direct GSN fluxes: `gsn_fluxes` on the fixed-e family and on the unstable
spherical orbit, then `build_flux_table` and `write_flux_table` (dev/small_e.jl; dev/flux_point.jl runs one point per
array task).
