# Resolution of the torus averages: N_E, N_L, k_R at (n1, n2) against (8192, 128), and the time per call; plus the time
# of the adiabatic path and of a whole table (Cluster).
using GenericITP, Printf
import GenericITP as G
import KerrGeodesics
S = SeparatrixFluxes()
for (a, x, e, d) in ((0.9, 0.5, 0.3, 0.01), (0.9, 0.5, 0.9, 0.1), (0.6, -0.6, 0.7, 0.03), (0.99, 0.95, 0.05, 0.001), (0.3, 0.2, 0.85, 0.3))
    Sl = FluxSlice(S, a, x); dn = filter(<=(0.3), collect(G.D_NODES[2:end])); src = (dd, ee) -> fluxes(Sl, dd, min(ee, Sl.es[end]))
    R = G.table_rates(a, e, x, dn, [fluxes(Sl, di, e) for di in dn], collect(fluxes(Sl, 0.0, e)))
    flat = ntuple(k -> G.PPoly([log(1e-4), log(0.3)], reshape([0.0, 0.0, 0.0, 1.0], 4, 1)), 3)
    tb0 = FluxTable(a, abs(x) == 1, R.sep, R.eg, R.pg, R.rate, 0.05, flat, R.seplaw, nothing, nothing, "")
    C = G.constants_pex(a, KerrGeodesics.kerr_geo_separatrix(a, e, x) + d, e, x)
    ref = torus_norms(tb0, 1e-5, C...; source=src, n1=8192, n2=128)
    @printf("==== a %.2f x %+.2f e %.2f d %.3f: N_E %.10e k_R %.10e\n", a, x, e, d, ref.NE, ref.kR)
    for (n1, n2) in ((4096, 64), (2048, 32), (1024, 32), (1024, 16), (512, 16), (512, 8), (256, 16), (256, 8), (128, 8), (64, 4))
        z = torus_norms(tb0, 1e-5, C...; source=src, n1=n1, n2=n2)
        t = @elapsed for _ in 1:3; torus_norms(tb0, 1e-5, C...; source=src, n1=n1, n2=n2); end
        @printf("  %5d x %3d: rel N_E %.1e N_L %.1e k_R %.1e  %.4f s\n", n1, n2, abs(z.NE / ref.NE - 1), abs(z.NL / ref.NL - 1), abs(z.kR / ref.kR - 1), t / 3)
    end
    tp = @elapsed G.adiabatic_path(tb0, 1e-4, 0.3, 40; source=src)
    @printf("  adiabatic path: %.1f s\n", tp)
end
t = @elapsed flux_grid(0.9, 0.5; norms=nothing, cache_dir=mktempdir()); @printf("whole flux_grid(0.9, 0.5), 1 thread: %.0f s\n", t)
