# The table fluxes between d = 0 and its first node d = 1e-4 (Cluster): against the whirl law through F_u and F(1e-4)
# with the C of the norms (exact, from torus averages), and the spherical-orbit constraint R_E E' + R_L L' + R_Q Q' = 0
# on the unstable orbit.   julia dev/live/flux_gap.jl a e x
using GenericITP, Printf
import GenericITP as G
import KerrGeodesics as KG
a, e, x = parse.(Float64, ARGS[1:3])
tb = LiveFlux(a, x); S = tb.S; j = round(Int, e / tb.he); ee = G._node_e(tb, j)
Nu = G._whirl(tb, j)
N(d) = exp(G._orbit_average(tb, S, j, 0, d)[1])
l(d) = log(1 / d)
C = let d0 = 1e-6, d1 = 1e-5; D0 = Nu[1] - N(d0); D1 = Nu[1] - N(d1); (D1 * l(d1) - D0 * l(d0)) / (D0 - D1); end
Fu = fluxes(S, 0.0, ee); F1 = fluxes(S, 1e-4, ee)
@printf("a %.2f e %.2f x %+.2f: C (norms) = %.4f; F_u = (%.8e, %.8e, %.8e)\n", a, ee, x, C, Fu...)
ps = KG.kerr_geo_separatrix(a, ee, x); Es, Ls, Qs = G.constants_pex(a, ps, ee, x); ru = G.separatrix_energy(a, Ls, Qs, ps / (1 + ee), Es)[2]
RE, RL, RQ = G.RC(a, Es, Ls, Qs, ru)
@printf("spherical-orbit constraint at r_u = %.6f: (R_E F_E + R_L F_L + R_Q F_Q)/(R_L F_L) = %.3e\n", ru, (RE * Fu[1] + RL * Fu[2] + RQ * Fu[3]) / (RL * Fu[2]))
println("     d     deficit 1 - F/F_u (E, L, Q)                 table/law - 1 (E, L, Q)                constraint residual of F(d) at r_u")
for d in (1e-12, 1e-10, 1e-8, 1e-7, 1e-6, 1e-5, 3e-5, 1e-4, 3e-4, 1e-3)
    F = fluxes(S, d, ee); w = (l(1e-4) + C) / (l(d) + C)
    def = ntuple(i -> 1 - F[i] / Fu[i], 3); law = ntuple(i -> (1 - F1[i] / Fu[i]) * w, 3)
    @printf("%.0e  %.6e %.6e %.6e   %+.2e %+.2e %+.2e   %+.3e\n", d, def..., (def[i] / law[i] - 1 for i in 1:3)..., (RE * F[1] + RL * F[2] + RQ * F[3]) / (RL * F[2]))
end
