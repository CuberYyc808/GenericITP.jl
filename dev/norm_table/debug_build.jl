# Why did flux_grid not finish (Cluster): one table step by step, printed as it goes.
using GenericITP, Printf
import GenericITP as G
a, x, e = 0.894601, 0.465879, 0.3
S = SeparatrixFluxes(); Sl = FluxSlice(S, a, x); dn = filter(<=(0.3), collect(G.D_NODES[2:end]))
src = (dd, ee) -> fluxes(Sl, dd, min(ee, Sl.es[end]))
println("threads ", Threads.nthreads()); flush(stdout)
R = G.table_rates(a, e, x, dn, [fluxes(Sl, di, e) for di in dn], collect(fluxes(Sl, 0.0, e))); println("rates ok"); flush(stdout)
flat = ntuple(k -> G.PPoly([log(1e-4), log(0.3)], reshape([0.0, 0.0, 0.0, 1.0], 4, 1)), 3)
tb0 = FluxTable(a, false, R.sep, R.eg, R.pg, R.rate, 0.05, flat, R.seplaw, nothing, nothing, "")
t0 = time(); dd, path = G.adiabatic_path(tb0, 1e-4, 0.3, 40; source=src); @printf("path %.1f s\n", time() - t0); flush(stdout)
t = @elapsed z = torus_norms(tb0, 1e-5, path[5]...; source=src); @printf("one torus %.3f s\n", t); flush(stdout)
t = @elapsed tn = [torus_norms(tb0, 1e-5, C...; source=src) for C in path]; @printf("40 torus serial %.2f s\n", t); flush(stdout)
t = @elapsed tn2 = fetch.([Threads.@spawn(torus_norms(tb0, 1e-5, C...; source=src)) for C in path]); @printf("40 torus spawned %.2f s\n", t); flush(stdout)
t = @elapsed G.norm_correction(tb0, 1e-5, a, x, false, dd, log.(dd), path, tn, true; source=src); @printf("correction %.1f s\n", t); flush(stdout)
t = @elapsed tb = build_flux_table(a, e, x, dn, [fluxes(Sl, di, e) for di in dn], collect(fluxes(Sl, 0.0, e)); source=src); @printf("build_flux_table %.1f s\n", t); flush(stdout)
t = @elapsed flux_grid(a, x; cache_dir=mktempdir()); @printf("flux_grid %.1f s\n", t)
