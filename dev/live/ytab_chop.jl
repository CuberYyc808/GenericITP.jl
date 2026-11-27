# How many Chebyshev coefficients the radial and theta tables need per node, if each interval is cut where the dropped
# coefficients sum to tau of the interval maximum (Cluster, one core).
#   julia dev/live/ytab_chop.jl kind a e x [U chi]       kind = isso | itp
using GenericITP, Printf
import GenericITP as G
kind = ARGS[1]; a, e, x = parse.(Float64, ARGS[2:4])
U = length(ARGS) >= 5 ? parse(Float64, ARGS[5]) : 0.5; chi = length(ARGS) >= 6 ? parse(Float64, ARGS[6]) : 1.0
T = kind == "isso" ? isso_trajectory(a, x, 1e-5, chi; e=e) : itp_trajectory(a, e, x, 1e-5, U, chi)
wf = itp_waveform(T; source_check_omegas=(), waveform=false, spec=SpectrumConfig(max_evals=20))
nd = wf.nodes; cfg = wf.configs.conv; N = length(nd)
@printf("%s a %.2f e %.3f x %+.2f: %d nodes (%d near the horizon)\n", kind, a, e, x, N, count(==(2), nd.region))

# coefficient length after the cut: smallest n' with sum_{k > n'} |c_k| <= tau max|f| for all three series
function cutlen(c, o, n, M, tau)
    for np in 1:n
        ok = true
        for q in 1:3
            s = 0.0
            for k in np+1:n; s += abs(c[o+k][q]); end
            s <= tau * M[q] || (ok = false; break)
        end
        ok && return np
    end
    n
end
seriesmax(c, o, n) = (v = [G._cheb3_eval(c, o, n, t) for t in range(-1, 1; length=65)]; ntuple(q -> maximum(abs(z[q]) for z in v), 3))
taus = (1e-13, 1e-14, 1e-15)
for ω in (0.05, 0.3, 0.6, 1.0, 2.0, 4.0, 8.0, 12.0, -0.5, -4.0, -12.0)
    ms = G.mode_setup(nd, -2, 2, 2, ω; cfg=cfg); yt = ms.ytab; nint = length(yt.n)
    cnt = zeros(Int, nint)
    for xs in nd.rstar; cnt[clamp(floor(Int, (xs - yt.lo) / yt.L) + 1, 1, nint)] += 1; end
    M = [yt.n[q] > 0 ? seriesmax(yt.c, yt.off[q], yt.n[q]) : (0.0, 0.0, 0.0) for q in 1:nint]
    now = sum(cnt[q] * yt.n[q] for q in 1:nint) / N
    cuts = map(taus) do tau
        nq = [yt.n[q] > 0 ? cutlen(yt.c, yt.off[q], yt.n[q], M[q], tau) : 0 for q in 1:nint]
        (nq, sum(cnt[q] * nq[q] for q in 1:nint) / N)
    end
    # theta table
    st = ms.stab; Ms = st.n > 1 ? seriesmax(st.c, 0, st.n) : (1.0, 1.0, 1.0)
    nth = st.n > 1 ? [cutlen(st.c, 0, st.n, Ms, tau) for tau in taus] : [1, 1, 1]
    @printf("omega %6.2f: radial n per node %.1f -> %s;  theta n %d -> %s\n", ω, now,
            join([@sprintf("%.1f (tau %.0e)", cuts[k][2], taus[k]) for k in eachindex(taus)], ", "), st.n, join(string.(nth), "/"))
    # decay of the coefficients in the busiest interval
    qb = argmax(cnt); o = yt.off[qb]; n = yt.n[qb]
    @printf("   busiest interval %d (%d nodes, r* %.1f..%.1f, n %d): log10 max_q |c_k| / M_q at k = %s\n", qb, cnt[qb], yt.lo + (qb - 1) * yt.L,
            yt.lo + qb * yt.L, n, join([@sprintf("%d:%.1f", k, log10(maximum(abs(yt.c[o+k][q]) / M[qb][q] for q in 1:3))) for k in 1:3:n], " "))
    # node pass with the tables cut at tau = 1e-14: time and change of the sum
    for (k, tau) in enumerate(taus)
        ytc = G._YTab(yt.lo, yt.L, yt.off, cuts[k][1], yt.c, yt.nevals)
        stc = st.n > 1 ? G._STab(st.a0, st.b0, nth[k], st.c) : st
        msc = G.ModeSetup(ms.s, ms.l, ms.m, ms.omega, ms.a, ms.c, ms.yr, ms.Bsn, ms.Sobs, stc, ytc)
        G._node_pass(ms, nd, ω, 2, nothing, 0); G._node_pass(msc, nd, ω, 2, nothing, 0)
        t0 = @elapsed (r0 = G._node_pass(ms, nd, ω, 2, nothing, 0)); t1 = @elapsed (r1 = G._node_pass(msc, nd, ω, 2, nothing, 0))
        s0 = complex(r0[1], r0[2]); s1 = complex(r1[1], r1[2])
        @printf("   tau %.0e: node pass %.4f -> %.4f s; |dsum| / |sum| %.2e, / absum %.2e (noise model %.1e)\n", tau, t0, t1,
                abs(s1 - s0) / abs(s0), abs(s1 - s0) / r0[3], max(eps() * sqrt(N), cfg.y_rel_noise))
    end
    flush(stdout)
end
