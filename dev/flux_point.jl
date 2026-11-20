# One GSN flux of a table (one array task per point, Cluster): node k = 1..7 of the fixed-e family, or k = 8 = the unstable
# spherical orbit at r_u.   julia -t <n> --project=<Fig. 1 env> dev/flux_point.jl <e_s> <x> <k> <outdir>
using GenericITP, Printf
import GenericITP as G
es, x, out = parse(Float64, ARGS[1]), parse(Float64, ARGS[2]), ARGS[4]; a = 0.9
k = parse(Int, get(ENV, "SLURM_ARRAY_TASK_ID", ARGS[3]))           # array task = point
d = [0.005, 0.01, 0.02, 0.04, 0.08, 0.15, 0.3]
tag = @sprintf("a0.9_e%.0e_x%.2f", es, x); file = joinpath(out, "points", "$(tag)_$(k).toml"); mkpath(dirname(file))
isfile(file) && exit()
ps = G.KG.kerr_geo_separatrix(a, es, x)
if k <= 7
    p, e = ps + d[k], es
else
    Es, Ls, Qs = G.constants_pex(a, ps, es, x); p, e = G.separatrix_energy(a, Ls, Qs, ps / (1 + es), Es)[2], 0.0
end
t = @elapsed F = gsn_fluxes(a, p, e, x; mode_parallelism=Threads.nthreads())
open(io -> G.TOML.print(io, Dict("e_s" => es, "x" => x, "k" => k, "p" => p, "e" => e, "F" => collect(F), "seconds" => t)), file, "w")
@printf("%s point %d: %s (%.0f s, %d threads)\n", tag, k, F, t, Threads.nthreads())
