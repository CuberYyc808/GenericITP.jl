# One (a, x) of the precomputed norm table: flux_grid(a, x) into a shared cache folder (Cluster, one array task each).
#   julia dev/norm_table/norm_point.jl <points.csv> <cache_dir>      (row = SLURM_ARRAY_TASK_ID + 1, after the header)
using GenericITP, Printf
rows = filter(l -> !startswith(l, "branch"), readlines(ARGS[1]))
f = split(rows[parse(Int, ENV["SLURM_ARRAY_TASK_ID"]) + 1], ',')
a, x = parse(Float64, f[2]), parse(Float64, f[3])
t = @elapsed flux_grid(a, x; cache_dir=ARGS[2])
@printf("%s a %.6f x %+.6f: %.0f s\n", f[1], a, x, t)
