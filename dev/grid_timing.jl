# Build time of flux_grid after the one-pass torus averages, and agreement with the grid built before (Cluster).
using GenericITP, Printf
out = ARGS[1]; x = parse(Float64, ARGS[2])
fresh = mktempdir()
t = @elapsed P = flux_grid(0.9, x; cache_dir=fresh); @printf("flux_grid(0.9, %.1f) from scratch: %.0f s\n", x, t)
Q = flux_grid(0.9, x; cache_dir=joinpath(out, "flux_grid"))
for (A, B) in zip(P.tables, Q.tables)
    l = A.norm[1].x
    @printf("e_s %.2f: max rel diff N_E %.1e, N_L %.1e, k_R %.1e\n", A.separatrix["e_s"], maximum(abs(A.norm[1](v) / B.norm[1](v) - 1) for v in l),
            maximum(abs(A.norm[2](v) / B.norm[2](v) - 1) for v in l), maximum(abs(A.norm[3](v) - B.norm[3](v)) / max(1e-300, abs(B.norm[3](v))) for v in l))
end
