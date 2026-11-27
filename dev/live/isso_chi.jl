# The chi_0 iteration of isso_trajectory: full runs needed by the shift of chi (the old rule) and by the shift of the
# uniform polar phase psi = chi - k2 sin(2 chi) / 8 (the current rule), and the agreement of the two (Cluster, one core).
#   julia dev/live/isso_chi.jl
using GenericITP, Printf
import GenericITP as G
k2(a, y) = (pa = G.polar_amplitude(a, y[6], y[7], y[8]); pa[3] / pa[2])
upsi(χ, m) = χ - m * sin(2χ) / 8
for (a, x, chi) in ((0.9, 0.5, 1.0), (0.9, 0.5, 2.5), (0.9, 0.2, 1.0), (0.5, -0.5, 0.3), (0.99, 0.8, 4.0), (0.9, 1.0, 1.0))
    I = isso_data_cached(a, x); mu = 1e-5
    isso_trajectory(a, x, mu, chi)
    t = @elapsed T = isso_trajectory(a, x, mu, chi)
    eq = abs(x) == 1; rLR = G.photon_ring_radius(a, I.L, I.Q)
    C = G.CircularModel(a, mu, eq, I.kE, I.kL, I.kQ, I.rI, rLR, (I.rI + rLR) / 2, G.horizons(a)[1])
    st = G.circular_start(I, C); Mrun = G.CircularDeviation(C, I)
    res = map((:chi, :psi)) do rule
        y0 = copy(st.y0); R = G.circular_run(Mrun, st.λ0, y0, I.rI); ds = Float64[]
        for _ in 1:(rule === :chi ? 12 : 7)
            yI = R.sol(R.crossings[end]); mI = k2(a, yI); dχ = mod(yI[3] - chi + pi, 2pi) - pi; push!(ds, dχ)
            abs(dχ) < (rule === :chi ? 1e-9 : 1e-15) && break
            if rule === :chi
                y0[3] -= dχ
            else
                d = mod(upsi(yI[3], mI) - upsi(chi, mI) + pi, 2pi) - pi; m0 = k2(a, y0); ψ0 = upsi(y0[3], m0) - d; χ0 = ψ0
                for _ in 1:8; χ0 = ψ0 + m0 * sin(2χ0) / 8; end
                y0[3] = χ0
            end
            R = G.circular_run(Mrun, st.λ0, y0, I.rI)
        end
        (ds=ds, chi0=y0[3], tLR=R.yL[4], phiLR=R.yL[5])
    end
    tr = @elapsed G.circular_run(Mrun, st.λ0, st.y0, I.rI)
    @printf("a %.2f x %+.2f chi %.1f: isso_trajectory %.3f s, one run %.3f s\n   shift of chi: %s\n   shift of psi: %s\n   chi_0 %.3e apart, t_LR %.3e, phi_LR %.3e; isso_trajectory t_LR - psi rule %.1e\n",
            a, x, chi, t, tr, join([@sprintf("%.1e", d) for d in res[1].ds], " "), join([@sprintf("%.1e", d) for d in res[2].ds], " "),
            res[1].chi0 - res[2].chi0, res[1].tLR - res[2].tLR, res[1].phiLR - res[2].phiLR, T.info["t_LR_raw"] - res[2].tLR)
    flush(stdout)
end
