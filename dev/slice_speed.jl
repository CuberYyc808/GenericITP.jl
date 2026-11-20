# FluxSlice with precomputed barycentric weights: same values as the direct d -> e interpolation, call time (Cluster).
using GenericITP, Printf
import GenericITP as G
S = SeparatrixFluxes()
md = 0.0
for (a, x) in ((0.9, 1.0), (0.9, 0.5), (0.5, -0.7), (0.99, -1.0))
    Sl = FluxSlice(S, a, x)
    for d in (0.0, 1e-5, 1e-3, 0.0123, 0.1, 0.3), e in (0.0, 0.005, 0.1, 0.37, 0.7)
        old = G._flux_e(Sl.es, [v[1] for v in Sl.V], [G._flux_d(v, d) for v in Sl.V], e, d)
        new = fluxes(Sl, d, e)
        global md = max(md, maximum(abs(new[i] - old[i]) / max(abs(old[i]), 1e-300) for i in 1:3))
    end
end
@printf("max rel diff new vs old: %.1e\n", md)
Sl = FluxSlice(S, 0.9, 0.5); fluxes(Sl, 0.01, 0.3)
t = @elapsed for _ in 1:100000; fluxes(Sl, 0.01, 0.3); end
@printf("slice call: %.2f us, allocations %d bytes\n", t * 10, @allocated fluxes(Sl, 0.01, 0.3))
