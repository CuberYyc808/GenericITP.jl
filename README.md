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
wf = itp_waveform(T; modes=[(2, m) for m in -2:2])
save_result("run.h5", wf)
```

Conventions: G = c = M = 1, waveforms per unit mu. The anchor (last apocentre) is at lambda = 0; by default the
history runs back through 3 apocentres and the source is switched on over the earliest radial period. v = t + r* and the
horizon-regular azimuth vanish on the future horizon.

Development: depends on local checkouts of GeneralizedSasakiNakamura.jl (0.10) and SpinWeightedSpheroidalHarmonics.jl
(1.4.1) and on KerrGeodesics 0.5. Tests run on the cluster in the existing Figure 1 environment:
`JULIA_LOAD_PATH="$ENV:<path>/GenericITP.jl:@stdlib" julia --project=$ENV test/runtests.jl`.
