# H on the coarse node sets against the full set (Cluster): |dH| / max|H| at frequencies across each band.
#   julia dev/live/coarse_check.jl
using GenericITP, Printf
import GenericITP as G
T = itp_trajectory(0.9, 0.85, 1.0, 1e-5, 0.5, 0.0)
λrel, wc = default_window(T); W = make_window(T, λrel, T.info["lambda_LR"], wc)
cfg = G.with(SourceConfig(); wband=12.0); nd = source_nodes(T, W, cfg); conv = G.ConvolutionConfig()
co = G.coarse_nodes(T, W, cfg)
Hmax = maximum(abs(G.mode_amplitude(nd, -2, 2, 2, w; cfg=conv).H) for w in 0.2:0.05:0.8)
@printf("full set %d nodes (%d horizon panels); max|H| %.4e\n", length(nd), nd.horizon_panels, Hmax)
for (b, ndb) in co
    @printf("band %.3f: %d nodes (%d horizon panels)\n", b, length(ndb), ndb.horizon_panels)
    for w in (0.01, 0.1, 0.25, 0.5) .* b ./ 0.5 .* 0.5
        A = G.mode_amplitude(nd, -2, 2, 2, w; cfg=conv); B = G.mode_amplitude(ndb, -2, 2, 2, w; cfg=conv)
        @printf("   omega %+.4f: |dH|/max|H| %.2e, |dH|/|H| %.2e, noise/|H| %.1e\n", w, abs(A.H - B.H) / Hmax, abs(A.H - B.H) / abs(A.H), A.noise / abs(A.H))
        A = G.mode_amplitude(nd, -2, 2, 2, -w; cfg=conv); B = G.mode_amplitude(ndb, -2, 2, 2, -w; cfg=conv)
        @printf("   omega %+.4f: |dH|/max|H| %.2e, |dH|/|H| %.2e\n", -w, abs(A.H - B.H) / Hmax, abs(A.H - B.H) / abs(A.H))
    end
end
# the same with the full set built twice as fine (factor 4): the quadrature error of the full set itself
nd4 = source_nodes(T, W, G.with(cfg; factor=4))
for w in (0.02, 0.3, 1.0, 3.0, 6.0, 11.0, -0.3)
    A = G.mode_amplitude(nd, -2, 2, 2, w; cfg=conv); B = G.mode_amplitude(nd4, -2, 2, 2, w; cfg=conv)
    @printf("factor 2 vs 4, omega %+.2f: |dH|/max|H| %.2e, |dH|/|H| %.2e\n", w, abs(A.H - B.H) / Hmax, abs(A.H - B.H) / abs(A.H))
end
