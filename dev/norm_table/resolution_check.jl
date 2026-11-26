# flux_grid at the default torus resolution (256 x 16) against the tables of the norm-table run (4096 x 64), and timing
# (Cluster). julia [-t n] dev/norm_table/resolution_check.jl <dir of 4096 x 64 tables> a x [a x ...]
using GenericITP, Printf
dir = ARGS[1]
for k in 2:2:length(ARGS)
    a, x = parse(Float64, ARGS[k]), parse(Float64, ARGS[k+1])
    t = @elapsed new = flux_grid(a, x; cache_dir=mktempdir())
    old = flux_grid(a, x; cache_dir=dir)
    m = maximum(maximum(abs(B.norm[j](v) / A.norm[j](v) - 1) for v in A.norm[1].x for j in 1:2) for (A, B) in zip(old.tables, new.tables))
    mk = maximum(maximum(abs(B.norm[3](v) - A.norm[3](v)) / max(abs(A.norm[3](v)), 1.0) for v in A.norm[1].x) for (A, B) in zip(old.tables, new.tables))
    @printf("a %.6f x %+.6f: flux_grid %.1f s on %d threads; max rel N %.1e, k_R %.1e |", a, x, t, Threads.nthreads(), m, mk)
    for e in (0.1, 0.3, 0.6, 0.85)
        try
            T1 = itp_trajectory(a, e, x, 1e-5, 0.5, 0.3; flux=old); T2 = itp_trajectory(a, e, x, 1e-5, 0.5, 0.3; flux=new)
            @printf(" e %.2f dt %+.1e", e, T2.info["t_LR_raw"] - T1.info["t_LR_raw"])
        catch err
            @printf(" e %.2f FAIL %s", e, first(sprint(showerror, err), 80))
        end
    end
    println()
end
