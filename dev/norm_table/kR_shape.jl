# k_R and the torus averages it is made of, along x at fixed (a, p - p_s, e) (Cluster): where is k_R not smooth?
#   k_R = (r_L - s_p) / s_r,  s_p = -(r_E/N_E) <R_E T_t s_E/R_L> - (r_Q/N_L) <R_Q T_t s_L/R_L>,  s_r = 2 (r_E/N_E) <u_r^2 T_t s_E/R_L>
using GenericITP, Printf
import KerrGeodesics
import GenericITP as G
S = SeparatrixFluxes()
for (a, br, e, d) in ((0.199476, -1, 0.3, 0.01), (0.199476, -1, 0.9, 0.1), (0.641166, 1, 0.3, 0.01))
    println("==== a $a branch $br e $e d $d")
    for x in br .* (1.0, 0.9, 0.7, 0.5, 0.35, 0.3, 0.25, 0.2, 0.15, 0.125, 0.1, 0.07, 0.05, 0.03, 0.0145)
        Sl = FluxSlice(S, a, x); dn = filter(<=(0.3), collect(G.D_NODES[2:end]))
        R = G.table_rates(a, e, x, dn, [fluxes(Sl, di, e) for di in dn], collect(fluxes(Sl, 0.0, e)))
        flat = ntuple(k -> G.PPoly([log(1e-4), log(0.3)], reshape([0.0, 0.0, 0.0, 1.0], 4, 1)), 3)
        tb0 = FluxTable(a, abs(x) == 1, R.sep, R.eg, R.pg, R.rate, 0.05, flat, R.seplaw, nothing, nothing, "")
        p = KerrGeodesics.kerr_geo_separatrix(a, e, x) + d
        C = G.constants_pex(a, p, e, x)
        z = torus_norms(tb0, 1e-5, C...; source=(dd, ee) -> fluxes(Sl, dd, ee))
        rE, rL, rQ = z.rates
        num = rL + (rE / z.NE) * z.aE + (abs(x) == 1 ? 0.0 : (rQ / z.NL) * z.aQ); den = 2rE / z.NE * z.aR
        # where R_L vanishes: r_0 = 2 - 2 a E / L (inside the orbit?)
        o = G.osculating_orbit(a, C...); r0 = 2 - 2a * C[1] / C[2]
        @printf("  x %+7.4f: k_R %+.6e  num %+.4e den %+.4e  aR %+.4e  N_E %.6e | R_L = 0 at r %.3f, orbit [%.3f, %.3f]\n",
                x, z.kR, num, den, z.aR, z.NE, r0, o.r2, o.r1)
    end
end
