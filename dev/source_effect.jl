# Norms with the fluxes of the orbit itself (source) against the old grid (fluxes of the fixed-e family) at a = 0.9:
# k_R and N on the nodes, and trajectories (Cluster).  julia dev/source_effect.jl <dir of the old table_*.toml>
using GenericITP, Printf
old_dir = ARGS[1]; S = SeparatrixFluxes()
for x in (1.0, 0.5)
    sl = FluxSlice(S, 0.9, x)
    old = FluxTable2D([FluxTable(joinpath(old_dir, @sprintf("table_a%.6f_x%+.6f_e%.6f.toml", 0.9, x, e))) for e in (0.0, 0.01, 0.03, 0.05, 0.1, 0.2, 0.3, 0.5, 0.7)]; source=sl)
    new = flux_grid(0.9, x)
    for (A, B) in zip(old.tables, new.tables)
        l = A.norm[1].x
        @printf("x %.1f e_s %.2f: max rel diff N_E %.1e N_L %.1e k_R %.1e; e_path(d=1e-4..0.3) old %.5f..%.5f new %.5f..%.5f\n", x, A.separatrix["e_s"],
                maximum(abs(B.norm[1](v) / A.norm[1](v) - 1) for v in l), maximum(abs(B.norm[2](v) / A.norm[2](v) - 1) for v in l),
                maximum(abs(B.norm[3](v) - A.norm[3](v)) / max(1e-300, abs(A.norm[3](v))) for v in l),
                A.correction === nothing ? NaN : A.correction.epath(l[1]), A.correction === nothing ? NaN : A.correction.epath(l[end]),
                B.correction === nothing ? NaN : B.correction.epath(l[1]), B.correction === nothing ? NaN : B.correction.epath(l[end]))
    end
    for e in (0.05, 0.1, 0.3, 0.6)
        To = itp_trajectory(0.9, e, x, 1e-5, 0.5, 0.3; flux=old); Tn = itp_trajectory(0.9, e, x, 1e-5, 0.5, 0.3; flux=new)
        @printf("x %.1f e %.2f: t_LR old %.6f new %.6f (diff %+.2e M), phi_LR diff %+.2e\n", x, e, To.info["t_LR_raw"], Tn.info["t_LR_raw"],
                Tn.info["t_LR_raw"] - To.info["t_LR_raw"], Tn.info["phi_LR_raw"] - To.info["phi_LR_raw"])
    end
end
