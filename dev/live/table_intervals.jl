# Radial table interval by interval on the generic fiducial: r* range, nodes held, points computed, coefficients summed,
# and the decay of the coefficients, to see what the near-horizon intervals cost (Cluster).
# Finding (2026-11-27): at a = 0.9 the 21 intervals below r - r+ = 1e-2 take ~57% of the radial solves of a table, but those
# solves are cheap; intervals 4x longer there (s = xh + (r* - xh)/4 below the zone) cut the solves by 22-39% and the table
# time by only 5-10%, and the extra branch in the node lookup made the node pass 1-6% slower: tried and dropped.
#   julia dev/live/table_intervals.jl
using GenericITP, Printf
import GenericITP as G
T = itp_trajectory(0.9, 0.85, 0.5, 1e-5, 0.2, pi / 3)
W = make_window(T, default_window(T)[1], T.info["lambda_LR"], default_window(T)[2])
nd = source_nodes(T, W, SourceConfig(wband=12.0)); cfg = ConvolutionConfig(); a = nd.a; rp = G.horizons(a)[1]
for ω in (0.3, 1.0, 4.0)
    yr = G.GSN.Y_radial(-2, 2, 2, a, ω, G.GSN.IN); yt = G._y_table(yr, a, nd, ω, 2, cfg)
    t = @elapsed (for _ in 1:3; G._y_table(yr, a, nd, ω, 2, cfg); end)
    nint = length(yt.n); cnt = zeros(Int, nint)
    for xs in nd.rstar; cnt[clamp(floor(Int, (xs - yt.lo) / yt.L) + 1, 1, nint)] += 1; end
    @printf("omega %.1f: %d evaluations, %.4f s per table (%.2f us per evaluation)\n", ω, yt.nevals, t / 3, 1e6 * t / 3 / yt.nevals)
    for q in 1:nint
        yt.n[q] > 0 || continue
        a0 = yt.lo + (q - 1) * yt.L; b0 = a0 + yt.L; o = yt.off[q]
        ncomp = (q < nint ? (findnext(>(0), yt.n, q + 1) === nothing ? length(yt.c) : yt.off[findnext(>(0), yt.n, q + 1)]) : length(yt.c)) - o
        M = maximum(maximum(abs, z) for z in yt.c[o+1:o+3])
        @printf("   r* %7.1f..%7.1f (r - r+ %.1e): %6d nodes, %3d points, %3d summed; log10 |c_k|/|c_1| at k = 6, 10, 14, 18: %s\n",
                a0, b0, G.GSN.r_from_rstar(a, (a0 + b0) / 2) - rp, cnt[q], ncomp, yt.n[q],
                join([k <= ncomp ? @sprintf("%.1f", log10(maximum(abs, yt.c[o+k]) / M + 1e-300)) : "-" for k in (6, 10, 14, 18)], " "))
    end
    flush(stdout)
end
