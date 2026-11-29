# Accuracy and run time

## Run time

One core of a Skylake cluster node, ``(2,2)`` mode; node-to-node spread about 20–30%.

| case | trajectory | waveform |
|:--|--:|--:|
| eccentric, ``a=0.9, e=0.85, x=0.5`` | 0.3 s | 21–25 s |
| eccentric, ``a=0.9, e=0.5, x=-1`` | 0.2 s | 17–23 s |
| ISSO, ``a=0.9, x=0.5`` | 0.2 s | 40–45 s |
| ISCO, ``a=0.9, x=1`` | 0.01 s | 20–26 s |
| ISCO, ``a=0.9, x=-1`` | 0.01 s | 95–115 s |
| ISCO, ``a=0`` | 0.01 s | 48–68 s |

An eccentric trajectory takes 0.3–2 s over most of the parameter space, most of it the anchor-window search, and up to
~10 s for retrograde orbits at ``e = 0.9``; another ``U_a`` with the same window takes well under a second. A waveform
frequency costs a GSN radial solve (1–4 ms), the radial and angular tables (1–3 ms) and a sum over the source nodes
(100–150 ns per node); ISSO/ISCO plunges have long histories with ``10^5``–``6\times10^5`` nodes.

Precompiling the package runs short trajectories and a short waveform (about 5 minutes once); after it the first
trajectory of a session adds about 4 s and the first waveform about 5 s of compilation.

## Accuracy

- **Fluxes:** median ``2\times10^{-5}`` relative error of the interpolated energy flux at 400 off-grid GSN points.
- **Trajectories:** integrated with Vern9 at ``\mathrm{reltol} = 10^{-13}``. Tighter tolerances do not help in Float64:
  the step control collapses at round-off.
- **Spectra:** panels converge to ``10^{-12}`` of the panel maximum or to the noise of ``H``
  (``10^{-12}`` relative scatter of the GSN radial values).
- **Waveforms:** the time-domain noise floor is ``\sim10^{-14}`` of the peak for eccentric sources and ``\sim2\times10^{-13}``
  for the longest ISCO sources, set by the rounding of the phases ``\omega(u - \tau)`` over long time spans.

The full test suite (`test/full`) compares trajectories and waveforms with the production code of the papers: the
eccentric waveform agrees to ``3\times10^{-13}`` of its peak in ``H`` and ``6\times10^{-13}`` in ``h``.

## Implementation notes

Near the separatrix the whirl-law deficit is switched off smoothly, F = F_u at d = 1e-7 (`whirl_onset`): the law reaches F_u only like 1/ln(1/d), and the jump it
would leave at the last resolved bound orbit makes an orbit that hovers on the unstable orbit chatter.

Frequencies below wband/4 are summed on coarser node sets (`coarse_nodes`, `SourceConfig(levels=4)`); this changes h at
~1e-10 of its peak near the merger, the size of the differences between two equally fine node layouts, and leaves the late
tail unchanged (2e-14). `SourceConfig(levels=0)` takes one node set for all frequencies, as the earlier versions did.
The radial and angular tables are summed at the nodes only up to the last Chebyshev coefficients that matter: those
whose sum stays below 1e-13 of the table maximum are left out (`ConvolutionConfig(ytab_cut, stab_cut)`; at high frequency
about half of a table is at the noise of its samples), and a radial interval starts from at most 23 points above
|omega| = 1.5 (`ytab_wsat`), where the reflected wave that needs more is small. With the kernel products that do not
depend on omega kept per node, a node of the generic fiducial costs 100-145 ns (130-245 ns before, same node; the
higher numbers at high frequency). These changes move h by < 1e-12 of its peak;
`ytab_cut = stab_cut = 0, ytab_wsat = Inf` give the tables of the earlier versions.

Each frequency panel of the time-domain transform takes (k + n + 12 k^(1/3))/2 + 12 Gauss-Legendre nodes for the largest phase k = hw |u - tau| it has to integrate (`dev/live/gl_osc.jl`: the quadrature stays at its rounding floor).
