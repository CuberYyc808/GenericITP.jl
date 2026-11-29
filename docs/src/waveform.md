# Waveforms

```julia
wf = itp_waveform(T; modes=[(2, 2)], obs=(pi/2, 0.0), turn_on=nothing)
```

works for any [`AbstractSourceTrajectory`](@ref). For each mode ``(\ell, m)`` it computes

```math
H_{\ell m}(\omega) = -2\,{}_{-2}S_{\ell m}(\theta_{\rm obs})\,e^{im\phi_{\rm obs}}\,\frac{Z_{\ell m}(\omega)}{\omega^2},\qquad
r\,h_{\ell m}(u) = \int H_{\ell m}(\omega)\,e^{-i\omega u}\,d\omega ,
```

with ``Z`` from the Sasaki–Nakamura source integral in Mino time. The result `wf` holds the retarded time `wf.u`, the
modes `wf.hmodes`, their sum `wf.h` ``= r(h_+ - ih_\times)/\mu``, the spectra (`wf.modes[k].spectrum`), the windows and
nodes, run times and provenance.

## Turn-on of the source

The source integral starts with an erfc window in Mino time. By default ([`default_window`](@ref)) it rises over the
earliest radial period of the history. `turn_on = (k_start, k_full)` makes it rise from ``\varepsilon`` at `k_start`
cycles before the anchor to ``1 - \varepsilon`` at `k_full` cycles ([`turn_on_lambda`](@ref): apocentres for eccentric
orbits, azimuthal turns before the ISSO crossing for circular ones). The trajectory must reach that far back
(`n_back >= k_start`). The default ``\varepsilon = 10^{-12}``: the source starts with a jump of ``\varepsilon``, which
the late tail amplifies by up to ``10^6`` near the prograde ISCO of rapidly spinning holes.

## Source nodes and the radial solve

The source integral is a sum over Gauss–Legendre panels in Mino time, uniform in the advanced time ``v`` and in
``\ln(\lambda_H - \lambda)`` near the horizon ([`SourceConfig`](@ref)). The nodes resolve the highest sampled frequency;
frequencies below a quarter of it are summed on coarser node sets, blended smoothly where the set changes. Long
sources are cut into retarded-time segments ([`SegmentConfig`](@ref)), each sampled with its own delay.

For each frequency, GSN gives the ingoing radial function (ISEM), which is read at the nodes from piecewise Chebyshev
tables in ``r_*``; SWSH gives the angular function, tabulated in ``\theta`` ([`ConvolutionConfig`](@ref)).

## Frequency sampling and the time domain

[`adaptive_spectrum`](@ref) samples ``H(\omega)`` on Clenshaw–Curtis panels that double until the interpolant predicts
the new points to ``10^{-12}`` of the panel maximum, ``10^{-13}`` of the global peak, or the noise of ``H``, up to
``|\omega| = 12`` and down to ``10^{-6}`` with a power-law completion ([`SpectrumConfig`](@ref)). [`mode_waveform`](@ref)
transforms the panels to any grid of retarded times; on the default uniform grid (``u_{\rm start} - 20`` to
``u_{\rm LR} + \max(1000, 35/\omega_I)``, step 0.25; [`IFTConfig`](@ref)) this is a blocked matrix product.
