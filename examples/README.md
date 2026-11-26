# Examples

A tutorial notebook (Julia kernel) for GenericITP, using the public API only.

| notebook | what it shows | run time |
|---|---|---|
| [`itp_example.ipynb`](itp_example.ipynb) | the six parameters $(a, e, x, \mu, U_a, \chi_a)$; compute the trajectory with `flux_grid` and `itp_trajectory`; plot $r(t)$ and the orbit; compute the $(2,2)$ and $(2,1)$ modes with `itp_waveform`; plot $h_+$, $h_\times$ and $\lvert h_{\ell m}\rvert$ against $u - u_{\rm LR}$ | about 2 min |

The earlier, longer tutorials (landmarks, constants along the transition, several $U_a$, the $e = 0$ ISSO start, saving to
HDF5) are kept in [`archive/`](archive/).

Run times are for a laptop (Apple M-series, Julia 1.13, one thread) after precompilation and with the caches below filled. The first call of `flux_grid(a, x)`
for a new $(a, x)$ builds its flux model (about 1 minute with 4 threads, a few minutes with one) and caches it in the Julia
depot (`scratchspaces/`, or the folder in the environment variable `GENERICITP_CACHE`); the first `isso_trajectory` of an
$(a, x)$ computes and caches the ISSO fluxes (about a minute). Later runs read the caches.

## Running

The notebook runs in your own Julia environment. Add the package and the plotting packages (Printf is a standard library):

```julia
] add GenericITP Plots LaTeXStrings
```

Until GenericITP is registered, add it from a local clone instead: `] dev /path/to/GenericITP.jl`, then `] add Plots LaTeXStrings`.
GeneralizedSasakiNakamura 0.10 and SpinWeightedSpheroidalHarmonics 1.5 are not registered yet either; they come from the
package's own `[sources]` (local checkouts next to the GenericITP.jl clone).

Open the notebook with Jupyter and a Julia kernel (IJulia) that uses that environment. Several threads make `flux_grid`
faster:

```bash
JULIA_NUM_THREADS=4 jupyter lab
```

Units: $G = c = M = 1$; waveforms are $r\,h_{\ell m}/\mu$.
