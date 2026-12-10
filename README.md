# GenericITP.jl

![license](https://img.shields.io/github/license/CuberYyc808/GenericITP.jl)
[![Documentation](https://img.shields.io/badge/docs-dev-blue.svg)](https://CuberYyc808.github.io/GenericITP.jl/dev/)

GenericITP.jl computes the inspiral–transition-to–plunge (ITP) trajectory of a point particle into a Kerr black hole on a generic
(eccentric and inclined) orbit, and the gravitational waves it emits. The trajectory is a forced geodesic driven by instantaneous fluxes. The package is based on [KerrGeodesics.jl]([https://github.com/ricokaloklo/KerrGeodesics.jl](https://github.com/CuberYyc808/KerrGeodesics.jl)), which is used to compute the geodesic trajectories. The waveform computation uses [GeneralizedSasakiNakamura.jl](https://github.com/ricokaloklo/GeneralizedSasakiNakamura.jl) for the radial functions and [SpinWeightedSpheroidalHarmonics.jl](https://github.com/ricokaloklo/SpinWeightedSpheroidalHarmonics.jl) for the angular functions. Units are $G = c = M = 1$; waveforms are per unit mass ratio $\mu$.

<p align="center">
  <img width="70%" src="examples/itp_animation.gif" alt="A generic orbit plunging into a Kerr black hole and its waveform">
</p>

A generic orbit ($a = 0.9$, $e = 0.85$, $x = 0.5$, $\mu = 10^{-5}$, $U_a = 0.2$, $\chi_a = \pi/3$) through its last cycles and the plunge (top), and the
waveform $h_+$ it emits (bottom) with all the $\ell\le 4$ modes.

## Installation

Julia 1.12 or later is required.

> **Registration in progress.** GenericITP is being added to the General registry (about three days). Until then install
> it from GitHub with `using Pkg; Pkg.add(url="https://github.com/CuberYyc808/GenericITP.jl")`; afterwards use the
> command below.

```julia
using Pkg
Pkg.add("GenericITP")
Pkg.precompile()
```

The first installation downloads and precompiles about 300 packages, which takes 5–10 minutes (longer on Windows). Run
it in a terminal before opening the notebook: in Jupyter the first `using GenericITP` otherwise sits on this step with no
output. After that the notebook runs in about 3 minutes on one core.

## Usage

```julia
using GenericITP

T  = itp_trajectory(0.9, 0.85, 0.5, 1e-5, 0.2, pi/3)   # (a, e, x, mu, U_a, chi_a)
S  = isso_trajectory(0.9, 0.5, 1e-5, pi/2)             # e = 0: from the ISSO (x = ±1: the ISCO)

wf = itp_waveform(T; modes=[(2, 2), (3, 3)])           # observer edge-on by default
wf.u, wf.hmodes[1], wf.h                               # retarded time, r h_22 / mu, and the sum of the modes
save_result("run.h5", wf)
```

The notebook [`examples/itp_example.ipynb`](examples/itp_example.ipynb) goes through every setting.

## Run time

One CPU core, the $(2,2)$ mode:

| orbit | example | trajectory | waveform |
|:--|:--|--:|--:|
| eccentric | $a=0.9$, $e=0.5$, $x=-1$ | 0.2 s | 20 s |
| generic | $a=0.9$, $e=0.85$, $x=0.5$ | 0.3 s | 25 s |
| ISCO | $a=0.9$, $x=1$ | 0.01 s | 25 s |
| ISSO | $a=0.9$, $x=0.5$ | 0.2 s | 45 s |

## How to cite

If you use GenericITP.jl, please cite

Y. Yin and R. K. L. Lo, *Waveform Modeling of Generic Inspiral-Transition-to-Plunge into Kerr Black Holes*,
[arXiv:2612.13827](https://arxiv.org/abs/2612.13827).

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

## License

GenericITP.jl is released under the [MIT License](LICENSE).
