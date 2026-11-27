# Examples

A tutorial notebook (Julia kernel) for GenericITP, using the public API only.

| notebook | what it shows | run time |
|---|---|---|
| [`itp_example.ipynb`](itp_example.ipynb) | **Trajectory**: the six parameters $(a, e, x, \mu, U_a, \chi_a)$ and `itp_trajectory`; what `T.info` records; the keywords `n_back` (length of the history) and `window` (reuse of the anchor window); `source_state`, `landmarks`, `apocentres`, `constants`; other $U_a$. **Waveform**: `itp_waveform` and its result; the turn-on of the source (`turn_on`, the Letters' settings); the time axis (where it starts and ends, how to extend it, `mode_waveform` on any grid); the accuracy settings; `save_result`. **Circular orbits**: `isso_trajectory`. | about 5 min |

The earlier tutorials are kept in [`archive/`](archive/).

Run time is for one core of a laptop (Apple M-series, Julia 1.13). A trajectory takes a few seconds and needs no
preparation; almost all of the notebook's time is the three waveform calls (about a minute per mode, plus about a minute
of compilation for the first one). The first `isso_trajectory` of an $(a, x)$ computes the fluxes of its ISSO with GSN
(about a minute) and caches them in the Julia depot (`scratchspaces/`, or the folder in the environment variable
`GENERICITP_CACHE`).

`dev/make_example_notebook.py` writes the notebook (without outputs) and `dev/example_check.jl`, its computations without
the plots.

## Running

The notebook runs in your own Julia environment. Add the package and the plotting packages (Printf is a standard library):

```julia
] add GenericITP Plots LaTeXStrings
```

Until GenericITP is registered, add it from a local clone instead: `] dev /path/to/GenericITP.jl`, then `] add Plots LaTeXStrings`.
GeneralizedSasakiNakamura 0.10 and SpinWeightedSpheroidalHarmonics 1.5 are not registered yet either; they come from the
package's own `[sources]` (local checkouts next to the GenericITP.jl clone).

Open the notebook with Jupyter and a Julia kernel (IJulia) that uses that environment.

Units: $G = c = M = 1$; waveforms are $r\,h_{\ell m}/\mu$.
