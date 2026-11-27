# Table I of the long paper with the current code (Cluster, one core): per frequency of the fiducial (2,2) mode, the radial
# solve and table (Y), the spheroidal harmonic and its theta table (S), the node sum (GL) on the node set the waveform uses
# at that frequency, and |dH| against 96 Gauss-Legendre nodes per panel. Also the node sets themselves.
#   julia dev/live/table1_timing.jl
using GenericITP, Printf
import GenericITP as G
T = itp_trajectory(0.9, 0.85, 0.5, 1e-5, 0.2, pi / 3)
λrel, wc = default_window(T); W = make_window(T, λrel, T.info["lambda_LR"], wc)
cfg = G.with(SourceConfig(); wband=12.0); conv = G.ConvolutionConfig(); a = T.a
best(f; n=5) = (f(); minimum(@elapsed(f()) for _ in 1:n))
tn = best(() -> source_nodes(T, W, cfg); n=3); nd = source_nodes(T, W, cfg)
tc = best(() -> G.coarse_nodes(T, W, cfg); n=3); co = G.coarse_nodes(T, W, cfg)
@printf("full node set: %d nodes, %d panels (%d bulk + %d horizon), %.2f s; coarse sets %s: %.2f s\n", length(nd),
        length(nd.bulk_edges) - 1 + nd.horizon_panels, length(nd.bulk_edges) - 1, nd.horizon_panels, tn,
        join([@sprintf("%.3g: %d", b, length(n)) for (b, n) in co], ", "), tc)
uLR = source_state(T, W.lambda_LR).u; sg = G.source_segments(nd, uLR, SegmentConfig())
cos_ = [(b, n, G.source_segments(n, sg.bounds, SegmentConfig())) for (b, n) in co]
nd96 = source_nodes(T, W, G.with(cfg; npan=96))
for ω in (0.001, 0.5, 5.0)
    k = findfirst(c -> abs(ω) <= c[1] / 2, cos_)
    ndw, sgw = k === nothing ? (nd, sg) : (cos_[k][2], cos_[k][3])
    tY = best(() -> (yr = G.GSN.Y_radial(-2, 2, 2, a, ω, G.GSN.IN); G._y_table(yr, a, ndw, ω, 2, conv)))
    tS = best(() -> (sw = G.SWSH.spin_weighted_spheroidal_harmonic(-2, 2, 2, a * ω); G._swsh_table(sw, -2, 2, a * ω, extrema(ndw.theta)..., conv)))
    ms = G.mode_setup(ndw, -2, 2, 2, ω; cfg=conv)
    tG = best(() -> G._node_pass(ms, ndw, ω, 2, nothing, 0)); tGs = best(() -> G._node_pass(ms, ndw, ω, 2, sgw, G.ncomponents(sgw)))
    tA = best(() -> G.mode_amplitude(ndw, -2, 2, 2, ω; cfg=conv, seg=sgw))
    A = G.mode_amplitude(ndw, -2, 2, 2, ω; cfg=conv); R = G.mode_amplitude(nd96, -2, 2, 2, ω; cfg=conv)
    Aold = G.mode_amplitude(nd, -2, 2, 2, ω; cfg=conv); told = best(() -> G._node_pass(G.mode_setup(nd, -2, 2, 2, ω; cfg=conv), nd, ω, 2, nothing, 0))
    @printf("omega %6.3f on %6d nodes: Y %.1f ms, S %.1f ms, GL %.1f ms (with the %d segments %.1f ms), Y + S + GL %.1f ms, mode_amplitude %.1f ms; |dH| vs n = 96: %.1e (|H| %.3e, rel %.1e); full set: GL %.1f ms, |dH| %.1e\n",
            ω, length(ndw), 1e3tY, 1e3tS, 1e3tG, G.ncomponents(sgw), 1e3tGs, 1e3(tY + tS + tG), 1e3tA, abs(A.H - R.H), abs(R.H), abs(A.H - R.H) / abs(R.H),
            1e3told, abs(Aold.H - R.H))
end
