# Conventions

- ``G = c = M = 1``; waveforms per unit mass ratio ``\mu``.
- Spin ``a \ge 0``; inclination ``x = L_z/\sqrt{L_z^2 + Q}`` (``x = -1``: retrograde equatorial); eccentricity ``e`` and
  semi-latus rectum ``p`` of the osculating orbit; separatrix distance ``d = p - p_s(e, x)``.
- Mino time ``\lambda``, with the anchor (last apocentre) at ``\lambda = 0``. The tortoise coordinate ``r_*`` and the
  horizon-regular time ``v = t + r_*`` and azimuth ``\psi = \phi + \phi_H`` follow GSN and KerrGeodesics; ``v`` and
  ``\psi`` vanish on the future horizon.
- ``u = t - r_*`` is the retarded time; ``u_{\rm LR}`` the retarded time of the light-ring crossing.
- `wf.h` is ``r(h_+ - i h_\times)/\mu = \sum_{\ell m} r\,h_{\ell m}/\mu`` at the observer direction
  ``(\theta_{\rm obs}, \phi_{\rm obs})``, default edge-on ``(\pi/2, 0)``; each ``h_{\ell m}`` includes
  ``{}_{-2}S_{\ell m}(\theta_{\rm obs})\,e^{im\phi_{\rm obs}}``.
