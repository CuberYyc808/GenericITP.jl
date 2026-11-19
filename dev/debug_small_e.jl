# Locate the unbound osculating orbit in the small-e table build (fluxes copied from the GSN log of job 7273710).
using GenericITP, Printf
import GenericITP as G
a, es, x = 0.9, 1e-4, 1.0
d = [0.005, 0.01, 0.02, 0.04, 0.08, 0.15, 0.3]
Fn = [(0.034909715438176725, 0.15525548954990778, 0.0), (0.03460382260852312, 0.15429113619752222, 0.0),
      (0.03400232385314969, 0.15238872694115946, 0.0), (0.03283889123880919, 0.14868510125398732, 0.0),
      (0.030659715106024606, 0.14165695373769058, 0.0), (0.0272652666065143, 0.1304417766100143, 0.0),
      (0.02142508871220509, 0.11019292530330842, 0.0)]
Fu = [0.035233473414474636, 0.15627394589351049, 0.0]
ps = G.KG.kerr_geo_separatrix(a, es, x)
@printf("p_s(e=%g) = %.15f, p_s(0) = %.15f, ISCO %.15f\n", es, ps, G.KG.kerr_geo_separatrix(a, 0.0, x), G.KG.kerr_geo_isco(a, 1.0))
for (p, e) in ((ps + 1e-4, es), (ps + 1e-4, es / 2), (G.KG.kerr_geo_separatrix(a, es / 2, x) + 1e-4, es / 2), (ps + 1e-3, 1.5es))
    E, L, Q = G.constants_pex(a, p, e, x)
    z = G.radial_roots_sorted(a, E, L, Q); o = G.osculating_orbit(a, E, L, Q)
    println("p ", p, " e ", e, ": roots ", z, " -> ", o === nothing ? "nothing" : (o.p, o.e))
end
tb = build_flux_table(a, es, x, d, Fn, Fu)
