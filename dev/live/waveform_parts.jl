# Which frequencies the sampler evaluates and what one frequency costs, part by part (Cluster).
#   julia dev/live/waveform_parts.jl
using GenericITP, Printf
import GenericITP as G
T = itp_trajectory(0.9, 0.85, 0.5, 1e-5, 0.2, pi / 3)
itp_waveform(T; source_check_omegas=(), waveform=false, spec=SpectrumConfig(max_evals=50))       # compile
wf = itp_waveform(T; source_check_omegas=())
R = wf.modes[1].spectrum; ws = sort(collect(keys(R.cache)))
edges = [0, 1e-3, 0.1, 0.375, 0.75, 1.5, 3, 6, 12.1]
println("evaluated frequencies by |omega| ($(length(ws)) in all):")
for k in 1:length(edges)-1
    @printf("   %6.3f <= |omega| < %6.3f: %5d\n", edges[k], edges[k+1], count(w -> edges[k] <= abs(w) < edges[k+1], ws))
end
nd = wf.nodes; cfg = wf.configs.conv; a = nd.a
for ω in (0.02, 0.3, 1.0, 3.0, 8.0)
    G.mode_amplitude(nd, -2, 2, 2, ω; cfg=cfg)
    t1 = @elapsed yr = G.GSN.Y_radial(-2, 2, 2, a, ω, G.GSN.IN)
    t2 = @elapsed sw = G.SWSH.spin_weighted_spheroidal_harmonic(-2, 2, 2, a * ω)
    th = extrema(nd.theta); t3 = @elapsed st = G._swsh_table(sw, -2, 2, a * ω, th..., cfg)
    t4 = @elapsed yt = G._y_table(yr, a, nd, ω, 2, cfg)
    ms = G.mode_setup(nd, -2, 2, 2, ω; cfg=cfg)
    t5 = @elapsed G._node_pass(ms, nd, ω, 2, nothing, 0)
    t6 = @elapsed G._node_pass(ms, nd, ω, 2, wf.segments, G.ncomponents(wf.segments))
    @printf("omega %5.2f: Y_radial %.4f, SWSH %.4f, theta table %.4f (n %d), radial table %.4f (%d evals, %d intervals), node pass %.4f, with %d segments %.4f s\n",
            ω, t1, t2, t3, st.n, t4, yt.nevals, count(>(0), yt.n), t5, G.ncomponents(wf.segments), t6)
end
