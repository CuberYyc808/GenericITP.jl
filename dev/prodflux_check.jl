# The publication flux table in Julia (Cluster):
#   1. the 400 Sobol validation points (direct GSN): relative errors of the nested interpolation (reference order) and of
#      the per-(a, x) slice (x, a first);
#   2. against the GSN nodes of our own a = 0.9 tables (e = 0.03 ... 0.7, x = 1, 0.5);
#   3. flux_grid(0.9, x): build time, and trajectories against the grid of GSN tables used so far.
#   julia --project=<Fig. 1 env> dev/prodflux_check.jl <outdir of the night task>
using GenericITP, Printf, Statistics
import GenericITP as G
out = ARGS[1]
S = SeparatrixFluxes(); println("loaded ", S.file)
lines = filter(l -> !startswith(l, '#') && !startswith(l, "label"), readlines(joinpath(@__DIR__, "..", "test", "data", "separatrix_validation.csv")))
rel = Dict(:E => Float64[], :L => Float64[], :Q => Float64[], :slice => Float64[]); t1 = 0.0; t2 = 0.0
for l in lines
    f = split(l, ','); a, x, e, d = parse.(Float64, f[2:5]); ref = parse.(Float64, f[6:8])
    global t1 += @elapsed F = separatrix_fluxes(S, a, e, x, d)
    global t2 += @elapsed (Sl = FluxSlice(S, a, x); Fs = fluxes(Sl, d, e))
    push!(rel[:E], abs(F[1] / ref[1] - 1)); push!(rel[:L], abs(F[2] / ref[2] - 1))
    ref[3] != 0 && push!(rel[:Q], abs(F[3] / ref[3] - 1)); push!(rel[:slice], abs(Fs[1] / F[1] - 1))
end
q(v, p) = quantile(v, p)
for k in (:E, :L, :Q, :slice)
    @printf("%-5s median %.2e, 90%% %.2e, max %.2e  (%d points)\n", k, q(rel[k], 0.5), q(rel[k], 0.9), maximum(rel[k]), length(rel[k]))
end
@printf("time per point: nested %.1f ms, slice build + call %.1f ms\n", 1e3t1 / length(lines), 1e3t2 / length(lines))
Sl = FluxSlice(S, 0.9, 1.0); tc = @elapsed for _ in 1:1000; fluxes(Sl, 0.01, 0.3); end; @printf("slice call: %.1f us\n", tc * 1e3)
println("== against our GSN table nodes (a = 0.9)")
for x in (1.0, 0.5), es in (0.03, 0.05, 0.1, 0.2, 0.3, 0.5, 0.7)
    R = G.TOML.parsefile(joinpath(out, "small_e", @sprintf("gsn_a0.9_e%.0e_x%.2f.toml", es, x)))
    Sl = FluxSlice(S, 0.9, x)
    worst = maximum(abs(fluxes(Sl, d, es)[1] / F[1] - 1) for (d, F) in zip(R["d"], R["F"]))
    @printf("x %.1f e %.2f: max |F_E/F_E,GSN - 1| over d = 0.005 ... 0.3 = %.2e, F_u %.2e\n", x, es, worst, abs(fluxes(Sl, 0.0, es)[1] / R["Fu"][1] - 1))
end
println("== flux_grid and trajectories")
onept(es, x) = FluxTable(joinpath(out, "small_e", @sprintf("tables_a0.9_e%.0e_x%.2f.toml", es, x)))
for x in (1.0, 0.5)
    tb = @elapsed P = flux_grid(0.9, x; cache_dir=joinpath(out, "flux_grid"))
    @printf("flux_grid(0.9, %.1f): %.0f s\n", x, tb)
    old = FluxTable2D([FluxTable(joinpath(out, "unified", @sprintf("tables_a0.9_e0_x%.2f.toml", x))); onept.([1e-2, 3e-2, 5e-2, 1e-1, 2e-1, 3e-1, 5e-1, 7e-1], x)])
    χ = x == 1 ? 0.0 : pi / 2
    for e in (0.05, 0.1, 0.3, 0.6)
        A = itp_trajectory(0.9, e, x, 1e-5, 0.5, χ; flux=old); B = itp_trajectory(0.9, e, x, 1e-5, 0.5, χ; flux=P)
        @printf("  e %.2f: publication grid - GSN grid: dt_LR %+.3e dphi_LR %+.3e dE_LR %+.2e (t_LR %.4f)\n", e,
                B.info["t_LR_raw"] - A.info["t_LR_raw"], B.info["phi_LR_raw"] - A.info["phi_LR_raw"], B.E - A.E, A.info["t_LR_raw"]); flush(stdout)
    end
end
