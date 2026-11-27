# The kernel algebra with the per-node factors (_kernel_factors) against the direct form (rho, rhob, N, Mbar of each node):
# relative difference over all nodes of a generic source and a few frequencies (Cluster).
#   julia dev/live/kernel_check.jl
using GenericITP, Printf
import GenericITP as G
T = itp_trajectory(0.9, 0.85, 0.5, 1e-5, 0.2, pi / 3)
W = make_window(T, default_window(T)[1], T.info["lambda_LR"], default_window(T)[2])
nd = source_nodes(T, W, SourceConfig(wband=12.0))
function direct(a, c, m, nd, i, Y, Yp, Xt, S0, S1, S2)
    r = nd.r[i]; sn = nd.sn[i]; cs = nd.cs[i]; isn = 1 / sn; ct = cs * isn
    ρ = nd.rho[i]; ρb = nd.rhob[i]; iρ = 1 / ρ
    L1 = -m * isn + c * sn + ct; L2 = L1 + ct; L2p = (m * cs - 2) * isn^2 + c * cs
    L2S = S1 + L2 * S0; L1L2S = S2 + (L1 + L2) * S1 + (L2p + L1 * L2) * S0
    ias = im * a * sn
    L1pL2pS = L1L2S * iρ + ias * ((3L1 - L2) * S0 + 2S1) + 3im * a * cs * S0
    Wnn = -ρb * L1pL2pS * r^2 * Y / 2
    tB = 2Y + r * Yp
    Wnm = r * ρb * iρ * ((L2S + ias * (ρ - ρb) * S0) * tB + L2S * (ρ + ρb) * r * Y)
    Wmm = -S0 * ρb * iρ * (Xt + (Y + 2r * Yp) + ρ * r * tB)
    N = nd.N[i]; Mb = nd.Mb[i]
    (Wnn * N + Wnm * Mb) * N + Wmm * Mb^2
end
for ω in (0.05, 0.4, -0.7, 3.0, 11.0), m in (2, -1, 3)
    ms = G.mode_setup(nd, -2, max(2, abs(m)), m, ω)
    worst = 0.0
    for i in eachindex(nd.r)
        Y, Yp, Xt = G._y_eval(ms.ytab, nd.rstar[i]); S0, S1, S2 = G._swsh_eval(ms.stab, nd.theta[i])
        A = G._kernel_alg(ms, nd, i, Y, Yp, Xt, S0, S1, S2); B = direct(ms.a, ms.c, m, nd, i, Y, Yp, Xt, S0, S1, S2)
        # scale: the largest of the three products
        sc = abs(nd.N[i])^2 * abs(Y) * nd.r[i]^2 + abs(nd.Mb[i])^2 * (abs(Y) + abs(Yp) * nd.r[i] + abs(Xt)) + 1e-300
        worst = max(worst, abs(A - B) / max(abs(B), 1e-3 * sc))
    end
    @printf("omega %6.2f m %+d: max relative difference of the kernel over %d nodes %.2e\n", ω, m, length(nd.r), worst)
end
