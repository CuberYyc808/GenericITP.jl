# KerrGeodesics 0.5.1 (Cluster): the e = 0 frequencies (the Cluster kg_patch 0.5.0 has an exact spherical branch that
# 0.5.1 lacks) and isso_trajectory from scratch against the production build_isso (t_LR 10724.322291412653).
using GenericITP, Printf
import KerrGeodesics as KG
println("KG ", pathof(KG), " ", pkgversion(KG))
a, x = 0.9, 0.5; rI = KG.kerr_geo_isso(a, x)
f = KG.kerr_geo_frequencies(a, rI, 0.0, x; Time="Mino"); println("e = 0 Mino frequencies: ", f)
c = KG.kerr_geo_constants_of_motion(a, rI, 0.0, x); En, L = c["E"], c["Lz"]
p = rI; @printf("Upsilon_t radial part, exact: %.15f\n", (p^2 + a^2) * (En * (p^2 + a^2) - a * L) / (p^2 - 2p + a^2) + a * L)
I = isso_data(a, x); @printf("isso_data: Gamma %.15f, %d modes\n", I.Gamma, I.flux_modes)
T = isso_trajectory(a, x, 1e-5, pi / 2; isso=I); @printf("isso_trajectory t_LR %.12f (production 10724.322291412653)\n", T.info["t_LR_raw"])
