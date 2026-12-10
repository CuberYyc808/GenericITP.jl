# Trajectories

## The model

The particle follows a forced geodesic: Kerr geodesic motion plus a radiation-reaction force whose orbit average gives
the energy, angular-momentum and Carter-constant fluxes of the separatrix flux table. Along an orbit the force follows
the *radiation profile*: the loss of each constant is distributed over the radial cycle in proportion to the local
emission, with norms ``N_E``, ``N_L`` and the radial term ``k_R`` fixed by torus averages on the osculating orbit.

The trajectory is anchored at its last apocentre, Mino time ``\lambda = 0``. Its energy there is chosen inside the
*anchor window* ``(\delta E_-, \delta E_+)``, the range of offsets from the separatrix for which the particle completes
the last cycle and then plunges; ``U_a \in (0, 1)`` places it in the window, and ``\chi_a`` is the polar phase at the
anchor. From the anchor the equations are integrated forward to the light ring, where the motion is joined to the
plunge geodesic of KerrGeodesics.jl, and backward through `n_back` apocentres (3 by default) for the history.

```julia
T  = itp_trajectory(a, e, x, mu, U_a, chi_a)                          # keywords: n_back = 3, window = nothing
T2 = itp_trajectory(a, e, x, mu, 0.7, chi_a; window=anchor_window(T))  # same orbit family, another U_a: no new search
```

`T.info` records the window, the anchor state, the separatrix crossing, run times and the provenance.

## Fluxes and norms

**Fluxes.** The publication table (`src/Trajectory/separatrix_fluxes.csv`) holds about ``4\times10^4`` GSN flux points (``a \le 0.99``, all ``x`` except
0, ``e \le 0.9``, separatrix distance ``d \le 1``) with a nested barycentric
interpolation ([`SeparatrixFluxes`](@ref), [`separatrix_fluxes`](@ref)). At 400 off-grid GSN points the energy flux has a
median relative error of ``2\times10^{-5}``. The trajectory takes the fluxes at the osculating ``(d, e)`` with the first
order in ``x - x_s``. Between ``d = 0`` and the first node ``d = 10^{-4}`` it uses the whirl law
``F = F_u - f/(\ln(1/d) + C)`` with ``C`` from the radial period; inside the first node ``d`` is computed from the energy
offset, ``d = c(e)\sqrt{E_{\rm sep} - E}``, which is well conditioned where the near double root of ``R(r)`` is not.

**Norms.** ``N_E``, ``N_L`` and ``k_R`` are torus averages on the osculating orbit, evaluated along the trajectory on a
lattice in ``(d, e)`` that is filled where the trajectory goes ([`LiveFlux`](@ref)): 100–200 nodes per trajectory,
``10^{-5}`` from the exact averages. [`flux_grid`](@ref) is the tabulated form of the same model.

## The anchor window

[`anchor_window`](@ref) finds ``\delta E_\pm`` with about a dozen trial integrations. Each search starts from the
midpoint ``\mp\Delta E_{\rm cyc}/2`` and extrapolates the zero of the whirl-time law ``e^{-2\kappa\tau}``, which is
linear in ``\delta E``, placing each test ten times closer; one turning test gives the drift of the barrier. Within
about ``\mu\,\Delta E_{\rm cyc}`` of an end the orbit hovers on the unstable orbit and the outcome of a test is no longer
monotone; the search places the end from the tests outside that region. To reproduce a trajectory exactly, pin its
window: `window = anchor_window(T)` or [`read_window`](@ref).

## Circular orbits

[`isso_trajectory`](@ref)`(a, x, mu, chi_a)` starts on the adiabatic (Ori–Thorne) branch before the ISSO and integrates
through the transition to the plunge, with the ISSO fluxes of GSN ([`isso_data_cached`](@ref): about a minute once per
``(a, x)``, cached in the Julia depot or in `ENV["GENERICITP_CACHE"]`). The history is integrated in deviation variables
from the ISSO constants, so its rounding floor is ``\sim10^{-10}\,M`` in the light-ring time. A small eccentricity can be
added with the keyword `e`.

## Limits

- Below ``e \approx 0.025`` the anchor start fails (the anchor apocentre merges with the unstable orbit); use
  `isso_trajectory`.
- Near-polar retrograde orbits are not covered: the ``L_z`` equation divides by ``\partial R/\partial L_z``, which
  vanishes at ``r_0 = 2 - 2aE/L_z`` on the trajectory. Covered: ``x \le -0.05, -0.15, -0.25, -0.33, -0.40, -0.43`` for
  ``a = 0.1, 0.3, 0.5, 0.7, 0.9, 0.99``. `itp_trajectory` stops with an error outside.
- Tested for ``10^{-7} \le \mu \le 10^{-3}``.
- The flux table ends at ``e = 0.9`` and ``a = 0.99``, and covers ``|x| \ge 0.0047``; ``x = 0`` is not in it.
  `itp_trajectory` refuses points outside the table before any lookup or integration (`DomainError`), and
  `separatrix_fluxes` does not extrapolate.
- Inputs are checked on entry: ``0 \le a < 1``, ``0 < e < 1``, ``-1 \le x \le 1``, ``\mu > 0``, ``0 < U_a < 1``
  (`ArgumentError`).
- The anchor window must satisfy ``-D_m < \delta E_- < 0 < \delta E_+ < D_m`` (Algorithm 1 gives a window one cycle of
  drift wide, nearly centred on zero); otherwise `itp_trajectory` stops with an error. This happens at the table corner
  ``a = 0.99, e = 0.9, x = 0.7``, where the window tests hover on the unstable orbit. A leg of the trajectory that needs
  more than ``10^6`` steps (about 1 GB; normal legs take ``10^3``–``10^4``) also stops with an error.
- [`source_state`](@ref) and [`lambda_at_radius`](@ref) refuse Mino times outside ``[\lambda_{\rm past}, \lambda_H]``
  and radii outside the final infall (`DomainError`).

## Landmarks: hand-over and light ring

[`landmarks`](@ref)`(T)` gives `reference` (the anchor, ``\lambda = 0``), `taper_start`, `handover`, `light_ring` and
`horizon`. `handover` ends the forced legs: the trajectory joins the plunge geodesic at ``r_{\rm LR}`` of the separatrix
constants. `light_ring` is the light ring of the final plunge constants, ``r =`` `T.info["r_LR"]`; the waveform's
``u_{\rm LR}`` (`wf.times.u_LR`) is its retarded time, so align plots and ringdown fits with `landmarks(T).light_ring`.
The two radii differ at ``O(\mu)`` (``7\times10^{-4}\,M`` at ``\mu = 10^{-3}, e = 0.9``).

## Four-velocity on the forced legs

On the forced legs the polar motion is ``\cos\theta = \sqrt{z_-(E, L_z, Q)}\,\sin\chi`` with the geodesic rate
``\chi'`` at the evolving constants. [`source_state`](@ref) returns ``u^\theta = d\theta/d\lambda / \Sigma`` of this
curve, which includes the drift of the amplitude ``\sqrt{z_-}``, so it is the velocity of the trajectory the source
integrates over (``\theta`` from finite differences agrees with it). The normalization ``u\cdot u = -1`` then holds up
to ``O(\mu)``: ``|u\cdot u + 1| \approx 3\times10^{-5}`` at ``\mu = 10^{-3}`` and linear in ``\mu``, against
``10^{-14}`` on the free plunge. This is the order of the model's own radiation-reaction terms and is kept on purpose.
