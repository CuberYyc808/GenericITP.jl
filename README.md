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
│   ├── IO.jl              save_result: one HDF5 file per orbit
│   └── Precompile.jl      two trajectories run while the package is precompiled (first call ~4 s instead of ~35 s)
├── Trajectory/        the trajectory of (a, e, x, mu, U_a, chi_a)
│   ├── SeparatrixFluxes.jl  publication table of GSN fluxes (data/), nested barycentric interpolation, FluxSlice
│   ├── LiveNorms.jl       the flux model along the trajectory (default): table fluxes, norms from torus averages
│   ├── ForcedGeodesic.jl  radiation profile, Eqs. (12)-(22); forward and backward legs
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
Inside the first node d is computed from the energy offset, d = c(e) sqrt(E_sep - E): the near double root r_2, r_3 of
R(r) fixes d only to ~1e-7 at e = 0.9, E_sep (R = R_r = 0) to rounding. Below d = 1e-5 the deficit F_u - F of the law
is switched off smoothly, F = F_u at d = 1e-7 (`whirl_onset`): the law reaches F_u only like 1/ln(1/d), and the jump it
would leave at the last resolved bound orbit makes an orbit that hovers on the unstable orbit chatter.

**Norms.** N_E, N_L and k_R of the radiation profile are torus averages on the osculating orbit (`torus_average`: uniform
nodes in the Mino-time radial phase, a few tens of nodes at any separatrix distance). `itp_trajectory` evaluates them along
the way, on a lattice in (d, e) that it fills where the trajectory goes (`LiveFlux`, src/Trajectory/LiveNorms.jl): 100-200
nodes per trajectory, 1e-5 from the exact averages. k_R is switched on smoothly between e = 0.02 and 0.05 (it grows like
1/e^2) and keeps its d = 1e-4 value closer to the separatrix. `flux_grid(a, x)` is the tabulated form of the same model
(one-point tables on a grid in e, as in the first version of the package); trajectories of the two agree to 3e-3 M in t_LR.

**Run time** (one core of the Cluster, Skylake). Eccentric trajectory: 0.3-2 s for most of the parameter space (24 cases
from a = 0 to 0.99, e = 0.025 to 0.9), most of it the search for the anchor window: about a dozen trial integrations,
placed by the whirl time of the earlier ones (`anchor_window`); up to ~10 s for retrograde orbits at e = 0.9. Another U_a
or n_back with the same window: under a second. ISSO / ISCO trajectory (`isso_trajectory`): 0.01 s for the equatorial
ISCO (the history is integrated in deviation variables from the ISSO constants, Circular.jl; in absolute variables the
rounding of E and Lz set the step size, 6 s for the retrograde ISCO of a = 0.9), 0.2 s for an inclined ISSO (3-4 runs:
chi_0 is corrected by shifts of the uniform polar phase, which converge 1e5 times per run, to 1e-10); its GSN fluxes take
about a minute once per (a, x) and are cached (`isso_data_cached`, l sum to convergence).
Compilation: precompiling the package runs short trajectories and a short waveform (about 5 minutes once), after which
the first trajectory of a session adds ~4 s (mostly the plunge geodesic of KerrGeodesics) and the first waveform ~5 s.
A waveform mode: 15-30 s for eccentric trajectories (2000-2400 frequencies, each a GSN radial solve, radial and angular
tables and a sum over the source nodes), 25-120 s for ISSO / ISCO plunges, whose long histories need 1e5-6e5 source nodes
(a = 0.9: x = +1 20-26 s, x = 0.5 40-45 s, x = -1 100-115 s; a = 0: 48-68 s; 20-30% more on a slow node). The transform
to the time domain is a BLAS matrix product on the uniform grid (`transform`; ~1% of the time for eccentric sources, ~14%
for the longest, a third of it the interpolation of the hundreds of time segments at the quadrature nodes, `quad_nodes`).
Each frequency panel takes (k + n + 12 k^(1/3))/2 + 12 Gauss-Legendre nodes for the largest phase k = hw |u - tau| it has
to integrate (half of the earlier n + k + 24; the quadrature stays at its rounding floor, dev/live/gl_osc.jl).
Frequencies below wband/4 are summed on coarser node sets (`coarse_nodes`, `SourceConfig(levels=4)`); this changes h at
~1e-10 of its peak near the merger, the size of the differences between two equally fine node layouts, and leaves the late
tail unchanged (2e-14). `SourceConfig(levels=0)` takes one node set for all frequencies, as the earlier versions did.
The radial and angular tables are summed at the nodes only up to the last Chebyshev coefficients that matter: those
whose sum stays below 1e-13 of the table maximum are left out (`ConvolutionConfig(ytab_cut, stab_cut)`; at high frequency
about half of a table is at the noise of its samples), and a radial interval starts from at most 23 points above
|omega| = 1.5 (`ytab_wsat`), where the reflected wave that needs more is small. With the kernel products that do not
depend on omega kept per node, a node of the generic fiducial costs 100-145 ns (130-245 ns before, same node; the
higher numbers at high frequency). These changes move h by < 1e-12 of its peak;
`ytab_cut = stab_cut = 0, ytab_wsat = Inf` give the tables of the earlier versions.

**Limits.**
* Below e ~ 0.025 the anchor start fails (the anchor apocentre merges with the unstable orbit); use `isso_trajectory`.
* Near-polar retrograde orbits are not covered. Eq. (21) divides by dR/dLz, which vanishes at r_0 = 2 - 2aE/Lz. For
  Lz < 0 and small |x| this radius lies outside the light ring, on the trajectory, and there the mass shell drives Lz
  away (dev/live/retro_pole.jl: at a = 0.9, x = -0.2 and -0.3, by 0.3-1 within 1e-5 of r_0). `itp_trajectory` stops with an error. Covered: x <= -0.05,
  -0.15, -0.25, -0.33, -0.40, -0.43 for a = 0.1, 0.3, 0.5, 0.7, 0.9, 0.99 (to +-0.01 for e = 0.1-0.85;
  dev/live/retro_limit.jl).
* Tested for mu from 1e-7 to 1e-3 (the range of the paper); mu = 1e-2 fails.
* At a = 0.99, e = 0.9, x = 0.7 (a corner of the flux table) the window search fails: k_R swings between +33 and -23
  within one pericentre passage, and the drift of dE over a cycle is 40 times smaller than at x = 1. The table's Lz flux
  there does not look consistent with its E and Q fluxes (dev/live/case_diag.jl, case_diag2.jl).
* The flux table ends at e = 0.9 and a = 0.99; x = 0 is not in it.
* The ends of the anchor window. Within about mu Dm of an end (1e-11 in dE at mu = 1e-5) the orbit hovers on the
  unstable orbit, which drifts with the radiation, and the outcome of a test is no longer monotone in dE. The search
  places the end from the whirl time of the tests outside this region (`anchor_window`). To reproduce a trajectory
  exactly, pin its window (`window=anchor_window(T)` or `read_window`).

Conventions: G = c = M = 1, waveforms per unit mu. The anchor (last apocentre) is at lambda = 0; by default the
history runs back through 3 apocentres and the source is switched on over the earliest radial period. v = t + r* and the
horizon-regular azimuth vanish on the future horizon.

Development: depends on local checkouts of GeneralizedSasakiNakamura.jl (0.10) and SpinWeightedSpheroidalHarmonics.jl
(1.5) and on KerrGeodesics 0.5.2. Precompiling the package runs two trajectories (src/Common/Precompile.jl), so that the first
`itp_trajectory` of a session is not slowed down by compilation. `test/runtests.jl` (`Pkg.test()`) is only a load test. The full suite is in `test/full` and
runs on the cluster in the existing Figure 1 environment, one job per set with `dev/cluster_tests.sh`, or all sets in one
process: `JULIA_LOAD_PATH="$ENV:<path>/GenericITP.jl:@stdlib" julia --project=$ENV test/full/runtests.jl`.

One-point tables can still be built from direct GSN fluxes: `gsn_fluxes` on the fixed-e family and on the unstable
spherical orbit, then `build_flux_table` and `write_flux_table` (dev/small_e.jl; dev/flux_point.jl runs one point per
array task).
