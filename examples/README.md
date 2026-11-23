# Examples

Tutorial notebooks (Julia kernel) for GenericITP. Each one runs top to bottom with the public API only.

| notebook | what it shows | run time |
|---|---|---|
| [`01_trajectory.ipynb`](01_trajectory.ipynb) | the six parameters $(a, e, x, \mu, U_a, \chi_a)$; `itp_trajectory`, `crossing`, `landmarks`, `constants`; $r(t)$, the orbit in space, $E$, $L_z$, $Q$ along the transition; several $U_a$ on one plot; the $e = 0$ transition from the ISSO with `isso_trajectory` | about 2 min |
| [`02_waveform.ipynb`](02_waveform.ipynb) | `itp_waveform` for the $(2,2)$ and $(2,1)$ modes of the same trajectory; $\mathrm{Re}\,h$ and $\lvert h\rvert$ against $u - u_{\rm LR}$ (inspiral, merger, ringdown, tail); `save_result` to an HDF5 file in a temporary directory | about 2 min |

Run times are for a laptop (Apple M-series, Julia 1.13, one thread) after precompilation and with the caches below filled. The first call of `flux_grid(a, x)`
for a new $(a, x)$ builds its flux model (about 1 minute with 4 threads, a few minutes with one) and caches it in the Julia
depot (`scratchspaces/`, or the folder in the environment variable `GENERICITP_CACHE`); the first `isso_trajectory` of an
$(a, x)$ computes and caches the ISSO fluxes (about a minute). Later runs read the caches.

## Running

From the repository root:

```bash
julia --project=examples -e 'using Pkg; Pkg.instantiate()'
```

then open the notebooks with Jupyter and a Julia kernel (IJulia, installed in your default Julia environment). The kernel
started by IJulia activates `examples/Project.toml` (`--project=@.`). Several threads make `flux_grid` faster:

```bash
JULIA_NUM_THREADS=4 jupyter lab examples
```

`examples/Project.toml` points at the package in the parent folder (`[sources]`); that entry can be removed once GenericITP is
registered. GeneralizedSasakiNakamura 0.10 and SpinWeightedSpheroidalHarmonics 1.5 are not registered yet: they come from the
package's own `[sources]` (local checkouts next to this repository).

Units: $G = c = M = 1$; waveforms are $r\,h_{\ell m}/\mu$.
