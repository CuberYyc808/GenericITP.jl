# The theta table with the noise-plateau stop against the old rule (tail <= stab_tol or n >= 96) on the generic fiducial
# (Cluster): table sizes and |dH| at a few frequencies, with the noise estimate of H.   julia dev/live/theta_check.jl
using GenericITP, Printf
import GenericITP as G
T = itp_trajectory(0.9, 0.85, 0.5, 1e-5, 0.2, pi / 3)
λrel, wc = default_window(T); W = make_window(T, λrel, T.info["lambda_LR"], wc)
nd = source_nodes(T, W, G.with(SourceConfig(); wband=12.0)); cfg = G.ConvolutionConfig()
function old_table(sw, s, m, c, th_lo, th_hi, cfg)
    tf = th_lo + 0.37 * (th_hi - th_lo); S0f, S1f = G.SWSH.value_and_theta_derivative(sw, tf); S2f = G._c(sw(tf, 0.0; theta_derivative=2))
    A = real(-(S2f + cot(tf) * S1f) / S0f - G._ang_pot(s, m, c, 0.0, tf))
    n = cfg.ntheta; tls = Float64[]
    while true
        xs = G.cheb_points(n, th_lo, th_hi); S0, S1 = G.SWSH.value_and_theta_derivative(sw, xs)
        f = [(G._c(S0[j]), G._c(S1[j]), G._c(-cot(xs[j]) * S1[j] - G._ang_pot(s, m, c, A, xs[j]) * S0[j])) for j in 1:n]
        cc = Vector{G.C3}(undef, n); G._cheb3_coeffs!(cc, 0, f); tl = G._tailrel(cc, 0, n, G._max3(f)); push!(tls, tl)
        (tl <= cfg.stab_tol || n >= 96) && return G._STab(th_lo, th_hi, n, cc), tls
        n = ceil(Int, 1.5n)
    end
end
Hmax = maximum(abs(G.mode_amplitude(nd, -2, 2, 2, w; cfg=cfg).H) for w in 0.2:0.05:0.8)
for (l, m) in ((2, 2), (3, 3)), ω in (0.05, 0.3, 0.7, 1.5, 3.0, 8.0, -0.5)
    ms = G.mode_setup(nd, -2, l, m, ω; cfg=cfg)
    sw = G.SWSH.spin_weighted_spheroidal_harmonic(-2, l, m, nd.a * ω); st, tls = old_table(sw, -2, m, nd.a * ω, extrema(nd.theta)..., cfg)
    mo = G.ModeSetup(ms.s, ms.l, ms.m, ms.omega, ms.a, ms.c, ms.yr, ms.Bsn, ms.Sobs, st, ms.ytab)
    a1 = G._node_pass(ms, nd, ω, m, nothing, 0); a2 = G._node_pass(mo, nd, ω, m, nothing, 0)
    A1 = G.finish_amplitude(ms, complex(a1[1], a1[2]), a1[3], length(nd), cfg); A2 = G.finish_amplitude(mo, complex(a2[1], a2[2]), a2[3], length(nd), cfg)
    @printf("(%d,%d) omega %+.2f: theta table n %d (plateau) vs %d (old, tails %s); |dH|/|H| %.1e, noise/|H| %.1e, |dH|/max|H| %.1e\n", l, m, ω,
            ms.stab.n, st.n, join([@sprintf("%.0e", t) for t in tls], " "), abs(A1.H - A2.H) / abs(A2.H), A2.noise / abs(A2.H), abs(A1.H - A2.H) / Hmax)
end
