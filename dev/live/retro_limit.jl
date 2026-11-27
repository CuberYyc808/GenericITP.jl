# Where Eq. (24) is singular (Cluster or anywhere, no integration): for each spin, the retrograde inclination below which
# r_0 = 2 - 2aE/Lz > r_LR at the separatrix point of eccentricity e.
using GenericITP, Printf
import GenericITP as G
import KerrGeodesics as KG
for a in (0.1, 0.3, 0.5, 0.7, 0.9, 0.99), e in (0.1, 0.5, 0.85)
    f(x) = (ps = KG.kerr_geo_separatrix(a, e, x); C = G.constants_pex(a, ps, e, x); (2 - 2a * C[1] / C[2]) - photon_ring_radius(a, C[2], C[3]))
    lo, hi = -1.0, -1e-3                     # f(-1) < 0 (covered), f(-0) > 0
    f(lo) > 0 && (@printf("a %.2f e %.2f: singular already at x = -1\n", a, e); continue)
    for _ in 1:60; mid = (lo + hi) / 2; f(mid) > 0 ? (hi = mid) : (lo = mid); end
    @printf("a %.2f e %.2f: covered for x <= %.4f (retrograde)\n", a, e, lo)
end
