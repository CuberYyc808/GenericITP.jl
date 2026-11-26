# Interpolation methods of the norm table against directly built tables (Cluster, one point per array task):
# for each method, per e node the largest relative error of N_E and N_L and of k_R (relative to max(|k_R|, 1)) on the
# nodes, and the trajectory differences dt_LR at e = 0.1, 0.3, 0.6, 0.85.
#   julia dev/norm_table/method_study.jl <points.csv> <tables dir> <norm table csv>
using GenericITP, Printf
import GenericITP as G
pts, dir, file = ARGS; NT = NormTable(file); S = SeparatrixFluxes()
rows = filter(l -> !startswith(l, "branch"), readlines(pts))
rows = rows[parse(Int, ENV["SLURM_ARRAY_TASK_ID"]) + 1:parse(Int, ENV["SLURM_ARRAY_TASK_ID"]) + 1]
methods = [(:poly, 0.8), (:spline, 0.8), (:poly, Inf)]
for l in rows
    br, as, xs = split(l, ','); a, x = parse(Float64, as), parse(Float64, xs)
    direct = flux_grid(a, x; norms=nothing, cache_dir=dir); Sl = FluxSlice(S, a, x)
    @printf("POINT %s a %.6f x %+.6f  target r0/r_p %.3f (e_s 0.3)\n", br, a, x, G.singular_ratio(a, 0.3, x))
    for (xm, rt) in methods
        eE = 0.0; eK = 0.0; miss = 0
        for (A, e) in zip(direct.tables, NT.es)
            n = G.norm_node(NT, a, x, e; ratio=rt, xmethod=xm)
            n === nothing && (miss += 1; continue)
            N = G.NormData(n, e, x, Sl); m = min(length(A.norm[1].x), length(N.ld))
            for i in 1:m
                eE = max(eE, abs(N.NE[i] / A.norm[1](N.ld[i]) - 1), abs(N.NL[i] / A.norm[2](N.ld[i]) - 1))
                e >= 0.03 && (eK = max(eK, abs(N.kR[i] - A.norm[3](N.ld[i])) / max(abs(A.norm[3](N.ld[i])), 1.0)))
            end
        end
        @printf("  %-6s ratio %-4s: max N %.1e  k_R %.1e  (%d e nodes left to the builder)", xm, rt, eE, eK, miss)
        grid = flux_grid(a, x; norms=NT, cache_dir=dir, ratio=rt, xmethod=xm)      # missing nodes read from the built tables
        for e in (0.1, 0.3, 0.6, 0.85)
            try
                T1 = itp_trajectory(a, e, x, 1e-5, 0.5, 0.3; flux=direct); T2 = itp_trajectory(a, e, x, 1e-5, 0.5, 0.3; flux=grid)
                @printf(" | e %.2f dt %+.1e", e, T2.info["t_LR_raw"] - T1.info["t_LR_raw"])
            catch err
                @printf(" | e %.2f FAIL %s", e, sprint(showerror, err)[1:min(end, 60)])
            end
        end
        println()
    end
end
