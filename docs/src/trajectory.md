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

**Fluxes.** `data/separatrix_fluxes.csv` holds about ``4\times10^4`` GSN flux points (``a \le 0.99``, all ``x`` except
0, ``e \le 0.9``, separatrix distance ``d \le 1``; see `data/README_separatrix_fluxes.md`) with a nested barycentric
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
- The flux table ends at ``e = 0.9`` and ``a = 0.99``; ``x = 0`` is not in it. At its corner ``a = 0.99, e = 0.9,
  x = 0.7`` the window search fails.
