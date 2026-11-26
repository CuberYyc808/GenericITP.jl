# Norm table at the 20 off-grid validation points against tables built there directly (Cluster):
#   N_E, N_L, k_R on the nodes of every e table, and trajectories (t_LR, phi_LR) for e = 0.1, 0.3, 0.6, 0.85.
#   julia dev/norm_table/validate.jl <points_validation.csv> <tables_val dir> <norm table csv>
using GenericITP, Printf
pts, dir, file = ARGS
NT = NormTable(file)
rows = filter(l -> !startswith(l, "branch"), readlines(pts))
haskey(ENV, "SLURM_ARRAY_TASK_ID") && (rows = rows[parse(Int, ENV["SLURM_ARRAY_TASK_ID"]) + 1:parse(Int, ENV["SLURM_ARRAY_TASK_ID"]) + 1])   # one point per array task
for l in rows
    br, as, xs = split(l, ','); a, x = parse(Float64, as), parse(Float64, xs)
    direct = flux_grid(a, x; norms=nothing, cache_dir=dir)                 # reads the built tables
    interp = flux_grid(a, x; norms=NT)
    mE = mL = mK = 0.0
    for (A, B) in zip(direct.tables, interp.tables)
        l = A.norm[1].x; lb = B.norm[1].x
        u = range(max(l[1], lb[1]), min(l[end], lb[end]); length=200)    # common range of ln d
        mE = max(mE, maximum(abs(B.norm[1](v) / A.norm[1](v) - 1) for v in u)); mL = max(mL, maximum(abs(B.norm[2](v) / A.norm[2](v) - 1) for v in u))
        A.separatrix["e_s"] >= 0.03 && (mK = max(mK, maximum(abs(B.norm[3](v) / A.norm[3](v) - 1) for v in u)))
    end
    @printf("%s a %.6f x %+.6f: max rel N_E %.1e N_L %.1e k_R %.1e |", br, a, x, mE, mL, mK)
    for e in (0.1, 0.3, 0.6, 0.85)
        try
            T1 = itp_trajectory(a, e, x, 1e-5, 0.5, 0.3; flux=direct); T2 = itp_trajectory(a, e, x, 1e-5, 0.5, 0.3; flux=interp)
            @printf(" e %.2f dt_LR %+.1e dphi %+.1e", e, T2.info["t_LR_raw"] - T1.info["t_LR_raw"], T2.info["phi_LR_raw"] - T1.info["phi_LR_raw"])
        catch err
            @printf(" e %.2f FAIL(%s)", e, typeof(err))
        end
    end
    println()
end
