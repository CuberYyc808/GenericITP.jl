# Where the time goes (Cluster): trajectory construction and the per-frequency cost of the SN-IBP amplitude, split into
# the radial solve, the angular function, the radial table and the node pass.
#   julia --project=<Fig. 1 env> dev/profile.jl
using GenericITP, Printf, Profile
import GenericITP as G
const DATA = joinpath(@__DIR__, "..", "test", "data")

for (case, x, χ) in (("ecc", 1.0, 0.0), ("gen", 0.50184248, pi / 2)), nb in (3, 64)
    flux = FluxTable(joinpath(DATA, "tables_$case.toml")); w = read_window(joinpath(DATA, "reference_$(case)_eta1e-05_U0.5.toml"))
    itp_trajectory(0.9, 0.85, x, 1e-5, 0.5, χ; flux=flux, window=w, n_back=nb)          # compile
    t = @elapsed T = itp_trajectory(0.9, 0.85, x, 1e-5, 0.5, χ; flux=flux, window=w, n_back=nb)
    λrel, wc = default_window(T)
    tw = @elapsed W = make_window(T, λrel, T.info["lambda_LR"], wc)
    tn = @elapsed nd = source_nodes(T, W, G.with(SourceConfig(); wband=12.0))
    @printf("%s n_back %d: trajectory %.2f s, window %.2f s, nodes %.2f s (%d nodes, lambda %.1f .. %.1f)\n", case, nb, t, tw, tn,
            length(nd), nd.lambda[1], nd.lambda[end])
    cfg = ConvolutionConfig()
    for ω in (0.05, 0.3, 1.0, 3.0, 8.0, -0.5)
        mode_amplitude(nd, -2, 2, 2, ω; cfg=cfg)
        ty = @elapsed yr = G.GSN.Y_radial(-2, 2, 2, 0.9, ω, G.GSN.IN; cfg.yopts...)
        ts = @elapsed begin
            sw = G.SWSH.spin_weighted_spheroidal_harmonic(-2, 2, 2, 0.9ω)
            G._swsh_table(sw, -2, 2, 0.9ω, extrema(nd.theta)..., cfg)
        end
        tt = @elapsed G._y_table(yr, 0.9, nd, ω, 2, cfg)
        ta = @elapsed mode_amplitude(nd, -2, 2, 2, ω; cfg=cfg)
        @printf("   omega %5.2f: total %.3f s = Y_radial %.3f + SWSH %.3f + radial table %.3f + node pass ~%.3f\n", ω, ta, ty, ts, tt, ta - ty - ts - tt)
    end
end

flux = FluxTable(joinpath(DATA, "tables_ecc.toml"))
T = itp_trajectory(0.9, 0.85, 1.0, 1e-5, 0.5, 0.0; flux=flux, window=read_window(joinpath(DATA, "reference_ecc_eta1e-05_U0.5.toml")))
λrel, wc = default_window(T); W = make_window(T, λrel, T.info["lambda_LR"], wc); nd = source_nodes(T, W, G.with(SourceConfig(); wband=12.0))
ωs = range(0.02, 6.0; length=40)
Profile.clear(); @profile for ω in ωs; mode_amplitude(nd, -2, 2, 2, ω); end
Profile.print(format=:flat, sortedby=:count, mincount=50, noisefloor=2)

Profile.clear()
@profile anchor_window(T.model, 0.0)
Profile.print(format=:flat, sortedby=:count, mincount=50, noisefloor=2)
t = @elapsed anchor_window(T.model, 0.0); @printf("anchor window (ecc): %.1f s\n", t)
