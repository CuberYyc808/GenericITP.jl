# GenericITP.jl

![license](https://img.shields.io/github/license/CuberYyc808/GenericITP.jl)
[![GitHub release](https://img.shields.io/github/v/release/CuberYyc808/GenericITP.jl.svg)](https://github.com/CuberYyc808/GenericITP.jl/releases)
[![Documentation](https://img.shields.io/badge/docs-dev-blue.svg)](https://CuberYyc808.github.io/GenericITP.jl/dev/)
[![CI](https://github.com/CuberYyc808/GenericITP.jl/actions/workflows/CI.yml/badge.svg)](https://github.com/CuberYyc808/GenericITP.jl/actions/workflows/CI.yml)

GenericITP.jl computes the inspiral–transition–plunge (ITP) of a point particle into a Kerr black hole on a *generic*
(eccentric and inclined) orbit, and the gravitational waves it emits through the merger, the ringdown and the late-time
tail. The trajectory is a forced geodesic driven by orbit-averaged GSN fluxes through a radiation profile, anchored at
its last apocentre and joined at the light ring to the plunge geodesic of
[KerrGeodesics.jl](https://github.com/ricokaloklo/KerrGeodesics.jl); circular orbits start from the ISSO. The waveform
is the Sasaki–Nakamura source integral in Mino time, with radial functions from
[GeneralizedSasakiNakamura.jl](https://github.com/ricokaloklo/GeneralizedSasakiNakamura.jl) and angular functions from
[SpinWeightedSpheroidalHarmonics.jl](https://github.com/ricokaloklo/SpinWeightedSpheroidalHarmonics.jl), sampled
adaptively in frequency and transformed back to retarded time. Units are $G = c = M = 1$; waveforms are per unit mass
ratio $\mu$.

The paper describing the model and the numerics is in preparation.

**Contents**
- [Installation](#installation)
- [Quick start](#quick-start)
- [Trajectories](#trajectories)
- [Waveforms](#waveforms)
- [Accuracy and run time](#accuracy-and-run-time)
- [Limits](#limits)
- [Development](#development)
- [How to cite](#how-to-cite)
- [License](#license)

## Installation
Julia 1.12 or later in the 1.x series is required.

```julia
using Pkg
Pkg.add("GenericITP")
```

*Before registration:* GenericITP and two of its dependencies, GeneralizedSasakiNakamura 0.10 and
SpinWeightedSpheroidalHarmonics 1.5, are not registered yet. Clone the three repositories next to each other and run
`Pkg.develop(path="GenericITP.jl")`; the `[sources]` section of `Project.toml` takes GSN and SWSH from the sibling
checkouts. KerrGeodesics 0.5.2 comes from the General registry.

## Quick start

```julia
using GenericITP
T  = itp_trajectory(0.9, 0.85, 0.5, 1e-5, 0.2, pi/3)     # (a, e, x, mu, U_a, chi_a); a fraction of a second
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

The notebook [`examples/itp_example.ipynb`](examples/itp_example.ipynb) goes through every setting of the two calls.

## Trajectories

`itp_trajectory(a, e, x, mu, U_a, chi_a)` anchors the orbit at its last apocentre (Mino time $\lambda = 0$), with its
energy at the fraction $U_a$ of the *anchor window* $(\delta E_-, \delta E_+)$ (the offsets from the separatrix for which
the particle completes the last cycle and plunges) and polar phase $\chi_a$. It integrates forward to the light ring,
where the motion is joined to the KerrGeodesics plunge geodesic, and backward through `n_back` apocentres (default 3).

**Fluxes.** The publication table `data/separatrix_fluxes.csv` holds about $4\times10^4$ GSN points ($a \le 0.99$, all
$x$ except 0, $e \le 0.9$, separatrix distance $d \le 1$; `data/README_separatrix_fluxes.md`) with a nested barycentric
interpolation; at 400 off-grid GSN points the energy flux has a median relative error of $2\times10^{-5}$. The
trajectory takes the fluxes at the osculating $(d, e)$ with the first order in $x - x_s$. Between $d = 0$ and the first
node $d = 10^{-4}$ it uses the whirl law $F = F_u - f/(\ln(1/d) + C)$; there $d$ is computed from the energy offset,
$d = c(e)\sqrt{E_{\rm sep} - E}$, which is well conditioned where the near double root of $R(r)$ is not.

**Norms.** $N_E$, $N_L$ and $k_R$ of the radiation profile are torus averages on the osculating orbit, evaluated along
the trajectory on a lattice in $(d, e)$ filled where it goes (`LiveFlux`): 100–200 nodes per trajectory, $10^{-5}$ from
the exact averages. `flux_grid(a, x)` is the tabulated form of the same model.

**Anchor window.** `anchor_window` finds $\delta E_\pm$ with about a dozen trial integrations, starting from the midpoint
$\mp\Delta E_{\rm cyc}/2$ and extrapolating the zero of the whirl-time law. Within about $\mu\,\Delta E_{\rm cyc}$ of an
end the orbit hovers on the unstable orbit; to reproduce a trajectory exactly, pin its window
(`window=anchor_window(T)` or `read_window`).

**Circular orbits.** `isso_trajectory(a, x, mu, chi_a)` starts on the Ori–Thorne adiabatic branch before the ISSO, with
the ISSO fluxes of GSN (about a minute once per $(a, x)$, cached in the Julia depot or in `ENV["GENERICITP_CACHE"]`).
The history is integrated in deviation variables from the ISSO constants (rounding floor $\sim10^{-10}\,M$ in the
light-ring time).

## Waveforms

`itp_waveform(T; modes, obs, turn_on)` works for any `AbstractSourceTrajectory` and returns, for each mode,
$H_{\ell m}(\omega) = -2\,{}_{-2}S_{\ell m}(\theta_{\rm obs})e^{im\phi_{\rm obs}}Z_{\ell m}(\omega)/\omega^2$ and
$r\,h_{\ell m}(u) = \int H_{\ell m}e^{-i\omega u}\,d\omega$.

- **Turn-on.** The source starts with an erfc window in Mino time, by default over the earliest radial period of the
  history; `turn_on = (k_start, k_full)` places it between two apocentres (eccentric) or azimuthal turns before the ISSO
  crossing (circular). It rises from $\varepsilon = 10^{-12}$: the late tail amplifies the starting jump by up to $10^6$.
- **Source nodes.** Gauss–Legendre panels in Mino time, uniform in $v = t + r_*$ and in $\ln(\lambda_H - \lambda)$ near the
  horizon (`SourceConfig`); frequencies below a quarter of the band are summed on coarser node sets. Long sources are
  split into retarded-time segments (`SegmentConfig`).
- **Radial and angular functions.** GSN's ingoing radial function (ISEM) and SWSH's spheroidal harmonic, read at the nodes
  from Chebyshev tables (`ConvolutionConfig`).
- **Frequency sampling.** Clenshaw–Curtis panels doubled until converged to $10^{-12}$ or the noise of $H$, up to
  $|\omega| = 12$ (`SpectrumConfig`); `mode_waveform` evaluates the transform on any grid (`IFTConfig`).

## Accuracy and run time

One core of a Skylake cluster node, $(2,2)$ mode (node-to-node spread about 20–30%):

| case | trajectory | waveform |
|:--|--:|--:|
| eccentric, $a=0.9$, $e=0.85$, $x=0.5$ | 0.3 s | 21–25 s |
| eccentric, $a=0.9$, $e=0.5$, $x=-1$ | 0.2 s | 17–23 s |
| ISSO, $a=0.9$, $x=0.5$ | 0.2 s | 40–45 s |
| ISCO, $a=0.9$, $x=1$ | 0.01 s | 20–26 s |
| ISCO, $a=0.9$, $x=-1$ | 0.01 s | 95–115 s |
| ISCO, $a=0$ | 0.01 s | 48–68 s |

Eccentric trajectories take 0.3–2 s over most of the parameter space and up to ~10 s for retrograde orbits at
$e = 0.9$, most of it the anchor-window search. A waveform frequency costs a GSN radial solve (1–4 ms), the tables
(1–3 ms) and a sum over the source nodes (100–150 ns per node; ISSO/ISCO histories have $10^5$–$6\times10^5$ nodes).
Precompilation takes about 5 minutes once; afterwards the first trajectory of a session adds about 4 s and the first
waveform about 5 s.

Trajectories are integrated with Vern9 at reltol $10^{-13}$ (tighter tolerances do not help in Float64). Spectra
converge to $10^{-12}$ of the panel maximum or to the noise of $H$. The time-domain noise floor is $\sim10^{-14}$ of the
peak for eccentric sources and $\sim2\times10^{-13}$ for the longest ISCO sources. The eccentric waveform agrees with the
production code of the papers to $6\times10^{-13}$ of its peak.

## Limits

* Below $e \approx 0.025$ the anchor start fails (the anchor apocentre merges with the unstable orbit); use `isso_trajectory`.
* Near-polar retrograde orbits are not covered: the $L_z$ equation divides by $\partial R/\partial L_z$, which vanishes at
  $r_0 = 2 - 2aE/L_z$ on the trajectory. Covered: $x \le -0.05, -0.15, -0.25, -0.33, -0.40, -0.43$ for
  $a = 0.1, 0.3, 0.5, 0.7, 0.9, 0.99$; `itp_trajectory` stops with an error outside (`dev/live/retro_limit.jl`).
* Tested for $10^{-7} \le \mu \le 10^{-3}$; $\mu = 10^{-2}$ fails.
* The flux table ends at $e = 0.9$ and $a = 0.99$; $x = 0$ is not in it. At its corner $a = 0.99$, $e = 0.9$, $x = 0.7$ the
  window search fails (`dev/live/case_diag.jl`).

## Development

Package layout:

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

`test/runtests.jl` (`Pkg.test()`, CI) is a load test. The full suite in `test/full` (GSN fluxes, trajectories, waveforms,
and regressions against the production code of the papers) runs on a cluster, one job per set with
`dev/cluster_tests.sh`, or in one process with `julia test/full/runtests.jl`. `dev/live/` holds the benchmark and
diagnostic scripts behind the numbers above (`bench_case.jl`, `wf_compare.jl`, ...). Precompiling runs short
trajectories and a short waveform (`src/Common/Precompile.jl`).

GitHub workflows: `CI.yml` (tests on Julia 1.12 and the latest 1.x), `documentation.yml` (Documenter, deployed to
GitHub Pages; needs the `DOCUMENTER_KEY` secret), `TagBot.yml` (tags releases after registration) and
`CompatHelper.yml`. CI and the documentation build need GSN 0.10 and SWSH 1.5 to be registered first.

One-point flux tables can still be built from direct GSN fluxes: `gsn_fluxes` on the fixed-$e$ family and on the
unstable spherical orbit, then `build_flux_table` and `write_flux_table` (`dev/small_e.jl`, `dev/flux_point.jl`).

## How to cite

Please cite the paper describing the ITP model and its numerics (in preparation), and the packages GenericITP.jl builds
on: GeneralizedSasakiNakamura.jl ([arXiv:2306.16469](https://arxiv.org/abs/2306.16469)),
SpinWeightedSpheroidalHarmonics.jl and KerrGeodesics.jl.

## License

GenericITP.jl is released under the [MIT License](LICENSE).
