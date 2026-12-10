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

## Inputs, status and progress

- `modes` must be distinct pairs with ``\ell \ge 2`` and ``|m| \le \ell``; `obs` and a given `u_grid` must be finite.
  Other input is refused before any computation.
- If the spectrum of a mode fails, `itp_waveform` stops with an error. With `allow_failed = true` the other modes are
  kept and `wf.status = :partial` (the sum `wf.h` lacks the failed modes). Otherwise `wf.status` is `:complete`, or
  `:spectra` with `waveform = false`. [`save_result`](@ref) writes it to `meta/status`; a write that fails leaves no file.
- A long mode prints a progress line every minute (frequencies done, ``|\omega|`` reached), and a note when one batch of
  frequencies takes longer than that. `SpectrumConfig(progress = Inf)` silences it.
- A free plunge geodesic ([`plunge_geodesic`](@ref), a `GeodesicTrajectory`) goes through the same `itp_waveform`: the
  source is fully on from its radial turning point (``\lambda = 0``), with the default ramp before it; `lambda_rel` and
  `window` set another turn-on. `turn_on` counts cycles of a history and is refused for it.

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

The status of a spectrum (`wf.modes[k].spectrum.status`): `:ok` (converged before ``\omega_{\max}``), `:capped`
(converged on every panel and stopped at ``|\omega| = \omega_{\max}`` — the normal outcome with the default 12; it is
not a certificate by itself: the change when ``\omega_{\max}`` is raised to 16 is ``2\times10^{-10}`` of the merger peak
for the example orbit), `:not_converged` (a panel did not converge), `:budget` (`max_evals` or `max_seconds` reached)
and `:failed` (a frequency failed; see [Inputs, status and progress](@ref)).

Accuracy limits. The late tail needs the low frequencies: raising `omega_min` from ``10^{-6}`` to ``10^{-3}`` changes the
merger by ``6\times10^{-6}`` of its peak but ruins the tail beyond ``u - u_{\rm LR} \approx 1000\,M``. Changing the source
nodes (factor 2 to 4) or ``\omega_{\max}`` (12 to 16) changes the merger by ``3\times10^{-10}`` and the tail by
``2\times10^{-6}``. A different turn-on is a different source, not a numerical error: it changes the tail at the per-cent
level beyond ``2000\,M``.
