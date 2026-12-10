# GenericITP.jl

GenericITP.jl computes the inspiral–transition–plunge (ITP) of a point particle into a Kerr black hole on a *generic*
(eccentric and inclined) orbit, and the gravitational waves it emits through the merger, the ringdown and the late-time
tail. Units are ``G = c = M = 1``; waveforms are given per unit mass ratio ``\mu``.

The package has two parts that meet only through a small interface ([`AbstractSourceTrajectory`](@ref)):

- **Trajectory.** A forced geodesic driven by the orbit-averaged fluxes of the publication flux table, through its
  radiation profile. It is anchored at the last apocentre, integrated to both sides, and joined at the light ring to
  the plunge geodesic of [KerrGeodesics.jl](https://github.com/ricokaloklo/KerrGeodesics.jl). Six numbers fix it:
  ``(a, e, x, \mu, U_a, \chi_a)``. Circular orbits (``e = 0``) start from the ISSO.
- **Waveform.** The Sasaki–Nakamura source integral in Mino time, with radial functions from
  [GeneralizedSasakiNakamura.jl](https://github.com/ricokaloklo/GeneralizedSasakiNakamura.jl) (ISEM) and angular
  functions from [SpinWeightedSpheroidalHarmonics.jl](https://github.com/ricokaloklo/SpinWeightedSpheroidalHarmonics.jl),
  adaptive sampling in frequency, and the transform back to retarded time.

## Installation

```julia
using Pkg
Pkg.add("GenericITP")
Pkg.precompile()
```

Julia 1.12 or later is required. The dependencies (GeneralizedSasakiNakamura 0.10, SpinWeightedSpheroidalHarmonics 1.5,
KerrGeodesics 0.5) come from the General registry. The first installation downloads and precompiles about 300 packages,
which takes 5–10 minutes (longer on Windows). Run it in a terminal before opening a notebook: in Jupyter the first
`using GenericITP` otherwise sits on this step with no output.

## A first trajectory and waveform

```julia
using GenericITP

T = itp_trajectory(0.9, 0.85, 0.5, 1e-5, 0.2, pi/3)   # (a, e, x, mu, U_a, chi_a)
crossing(T).scenario                                  # :ingoing or :outgoing separatrix crossing
landmarks(T)                                          # Mino times of the anchor, the handover, the light ring, the horizon
source_state(T, 5.0)                                  # r, theta, t, phi, v, psi, ... at Mino time 5

wf = itp_waveform(T; modes=[(2, 2), (3, 3)])          # observer edge-on by default
wf.u, wf.hmodes[1], wf.h                              # retarded time, r h_22 / mu, and the sum of the modes

S = isso_trajectory(0.9, 0.5, 1e-5, pi/2)             # e = 0: the transition from the ISSO (x = ±1: the ISCO)
save_result("run.h5", wf)                             # one HDF5 file with the trajectory, spectra, waveform, provenance
```

A trajectory takes a fraction of a second to a few seconds and needs no preparation. A waveform mode takes 15–30 s for
an eccentric orbit and 20–120 s for an ISSO/ISCO plunge on one core (see [Accuracy and run time](@ref)). The notebook
`examples/itp_example.ipynb` goes through every setting of the two calls.

## Citing

If you use GenericITP.jl, please cite the paper describing the ITP model and its numerics, Y. Yin and R. K. L. Lo,
*Waveform Modeling of Generic Inspiral-Transition-to-Plunge into Kerr Black Holes*,
[arXiv:2612.13827](https://arxiv.org/abs/2612.13827), and the
packages it builds on: GeneralizedSasakiNakamura.jl ([arXiv:2306.16469](https://arxiv.org/abs/2306.16469)),
SpinWeightedSpheroidalHarmonics.jl and KerrGeodesics.jl.

```bibtex
@article{Yin:2026itp,
    author        = "Yin, Yucheng and Lo, Rico K. L.",
    title         = "{Waveform Modeling of Generic Inspiral-Transition-to-Plunge into Kerr Black Holes}",
    eprint        = "2612.13827",
    archivePrefix = "arXiv",
    primaryClass  = "gr-qc",
    year          = "2026"
}
```
