# Radial table cost per frequency (GSN evaluations and time) and the node pass, on the generic fiducial (Cluster).
#   julia dev/live/table_cost.jl
using GenericITP, Printf
import GenericITP as G
T = itp_trajectory(0.9, 0.85, 0.5, 1e-5, 0.2, pi / 3)
W = make_window(T, default_window(T)[1], T.info["lambda_LR"], default_window(T)[2])
nd = source_nodes(T, W, SourceConfig(wband=12.0)); cfg = ConvolutionConfig(); a = nd.a
G.mode_amplitude(nd, -2, 2, 2, 0.5; cfg=cfg)
tot = 0.0
for ω in (0.3, 0.7, 1.0, 1.5, 2.0, 2.5, 3.0, 4.0, 5.0, 6.0, 8.0, 12.0, -1.0, -3.0, -6.0)
    yr = G.GSN.Y_radial(-2, 2, 2, a, ω, G.GSN.IN)
    t4 = @elapsed yt = G._y_table(yr, a, nd, ω, 2, cfg); t4 = min(t4, @elapsed G._y_table(yr, a, nd, ω, 2, cfg))
    ms = G.mode_setup(nd, -2, 2, 2, ω; cfg=cfg)
    t5 = @elapsed G._node_pass(ms, nd, ω, 2, nothing, 0); t5 = min(t5, @elapsed G._node_pass(ms, nd, ω, 2, nothing, 0))
    @printf("omega %6.2f: radial table %.4f s (%d evals in %d intervals, %d coefficients summed per interval on average), theta n %d, node pass %.4f s\n",
            ω, t4, yt.nevals, count(>(0), yt.n), round(Int, sum(yt.n) / count(>(0), yt.n)), ms.stab.n, t5)
end
