# GenericITP.jl

Inspiral–transition–plunge (ITP) of a point particle into a Kerr black hole on a generic orbit, and its gravitational
waves through merger, ringdown and the late-time tail.

```
src/
├── GenericITP.jl      module, includes, exports
├── Kerr.jl            potentials, osculating orbit, separatrix energy, photon ring
├── Interface.jl       AbstractSourceTrajectory / SourceState: what the waveform needs from a trajectory
├── Trajectory/        the trajectory of (a, e, x, mu, U_a, chi_a)
│   ├── FluxTable.jl       orbit-averaged fluxes F(d) and profile norms N(d), splines in ln d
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
flux = FluxTable("tables_gen.toml")                      # one table per separatrix point (a, e, x)
T  = itp_trajectory(0.9, 0.85, 0.50184248, 1e-5, 0.2, pi/3; flux)   # (a, e, x, mu, U_a, chi_a), window bisected
crossing(T)                                              # :ingoing or :outgoing
cycle_fluxes(T)                                          # per-cycle <E'>, <Lz'> against the table (adiabatic side)
T64 = itp_trajectory(0.9, 0.85, 0.50184248, 1e-5, 0.2, pi/3; flux, n_back=64)   # long history
S  = isso_trajectory(0.9, 0.5, 1e-5, pi/2)               # e = 0 (ISSO; x = 1 is the ISCO)
wf = itp_waveform(T; modes=[(2, m) for m in -2:2])
save_result("run.h5", wf)
```

Conventions: G = c = M = 1, waveforms per unit mu. The anchor (last apocentre) is at lambda = 0; by default the
history runs back through 3 apocentres and the source is switched on over the earliest radial period. v = t + r* and the
horizon-regular azimuth vanish on the future horizon.

Development: depends on local checkouts of GeneralizedSasakiNakamura.jl (0.10) and SpinWeightedSpheroidalHarmonics.jl
(1.4.1) and on KerrGeodesics 0.5. Tests run on the cluster in the existing Figure 1 environment:
`JULIA_LOAD_PATH="$ENV:<path>/GenericITP.jl:@stdlib" julia --project=$ENV test/runtests.jl`.

New separatrix points: `gsn_fluxes` on the fixed-e family (a few nodes in d, minutes each on one core) and on the unstable
spherical orbit, then `build_flux_table` and `write_flux_table` (see `dev/small_e.jl`).

Limits found so far (dev/ scans, 2026-11-19):
* e -> 0 is singular for the eccentric construction: the radial-force constant k_R grows like 1/e^2 (1e4 at e = 1e-2,
  1e6 at e = 1e-3) and the anchor apocentre, the pericentre and the unstable orbit merge at the ISSO. Use
  `isso_trajectory` for e = 0.
* The table range d <= 0.3 limits the history: mu = 1e-4 reaches d = 0.23 after 32 cycles.
