# Size of the jump at the branch switch (Cluster). From the SAME apocentre state (eccentric branch, e_s = 0.05, U_a), integrate
# with the eccentric-branch model (table e_s = 0.05, with k_R) and with the small-e model (table e_s = 0, k_R = 0): the
# difference is the jump. As a reference, the same model from an apocentre state whose eccentricity is changed by de.
# (2,2) waveforms for U_a = 0.1: phase difference at fixed retarded time (common origin: v = 0 on the horizon), amplitude
# difference and mismatch.   julia --project=<Fig. 1 env> dev/switch_jump.jl <x> <outdir> [e_s = 0.05]
using GenericITP, Printf
import GenericITP as G
x, out = parse(Float64, ARGS[1]), ARGS[2]; es = length(ARGS) > 2 ? parse(Float64, ARGS[3]) : 0.05; a = 0.9; mu = 1e-5; χ = abs(x) == 1 ? 0.0 : pi / 2
D = joinpath(dirname(out), "small_e"); U0 = joinpath(dirname(out), "unified")
FA = FluxTable(joinpath(D, @sprintf("tables_a0.9_e%.0e_x%.2f.toml", es, x)))
FS = FluxTable(joinpath(U0, @sprintf("tables_a0.9_e0_x%.2f.toml", x)))
I = isso_data_cached(a, x); rLRI = photon_ring_radius(a, I.L, I.Q)
MS = ITPModel(a, mu, FS, abs(x) == 1, I.rI, rLRI, (I.rI + rLRI) / 2, G.horizons(a)[1], I.E, I.L, I.Q)

"Apocentre state with the osculating eccentricity of y changed by de at fixed p (same chi, t, phi)."
function shifted(y, de)
    o = G.osculating_orbit(a, y[6], y[7], y[8]); E, L, Q = G.constants_pex(a, o.p, o.e + de, x)
    [o.p / (1 - o.e - de), 0.0, y[3], y[4], y[5], E, L, Q]
end
row(T) = (T.info["t_LR_raw"], T.info["phi_LR_raw"], T.E, T.L)
unwrap(p) = (q = copy(p); for k in 2:length(q); q[k] = q[k-1] + mod(q[k] - q[k-1] + pi, 2pi) - pi; end; q)
w = nothing
for U in (0.1, 0.5, 0.9)
    TA = itp_trajectory(a, es, x, mu, U, χ; flux=FA, window=w); global w = (Dm=TA.info["Dm"], dE_minus=TA.info["dE_minus"], dE_plus=TA.info["dE_plus"])
    y0 = TA.forward(0.0); o0 = G.osculating_orbit(a, y0[6], y0[7], y0[8])
    TS = trajectory_from_apocentre(MS, y0)
    A, S = row(TA), row(TS)
    @printf("e_s %.2f x %.1f U %.1f (anchor e %s, %s): switch jump  dt_LR %+.4e  dphi_LR %+.4e  dE_LR %+.3e  dL_LR %+.3e\n", es, x, U,
            o0 === nothing ? "-" : @sprintf("%.6f", o0.e), TA.info["crossing"].root_class, S[1] - A[1], S[2] - A[2], S[3] - A[3], S[4] - A[4])
    o0 === nothing && continue                    # dE_a > 0: no bound osculating orbit at the anchor, e is not defined there
    A = row(trajectory_from_apocentre(TA.model, shifted(y0, 0.0)))      # the re-built state itself (rounding floor)
    for de in (1e-10, 1e-8, 1e-6, 1e-4)
        Ta = trajectory_from_apocentre(TA.model, shifted(y0, de)); B = row(Ta)
        @printf("   same branch, de = %.0e:  dt_LR %+.4e  dphi_LR %+.4e  dE_LR %+.3e   (dphi/de = %.3e rad)\n", de, B[1] - A[1], B[2] - A[2],
                B[3] - A[3], (B[2] - A[2]) / de)
    end
    flush(stdout)
    U == 0.1 || continue
    # (2,2) waveforms
    function wf(T)
        R = itp_waveform(T; modes=[(2, 2)])
        (R.modes[1].waveform, R.times.u_LR)
    end
    (hA, uLR), (hS, _), (hd, _) = wf(trajectory_from_apocentre(TA.model, shifted(y0, 0.0))), wf(TS), wf(trajectory_from_apocentre(TA.model, shifted(y0, 1e-6)))
    lin(W, u) = (k = clamp(searchsortedlast(W.u, u), 1, length(W.u) - 1); f = (u - W.u[k]) / (W.u[k+1] - W.u[k]); (1 - f) * W.h[k] + f * W.h[k+1])
    us = collect(uLR - 300:0.25:uLR + 100)
    for (name, W) in (("small-e model", hS), ("same model, de = 1e-6", hd))
        hA_ = [lin(hA, u) for u in us]; hB_ = [lin(W, u) for u in us]
        dΦ = unwrap(angle.(hB_) .- angle.(hA_))
        at(u) = (k = argmin(abs.(us .- u)); (dΦ[k], abs(hB_[k]) / abs(hA_[k]) - 1))
        inner(p, q) = real(sum(conj.(p) .* q)); mm = 1 - inner(hA_, hB_) / sqrt(inner(hA_, hA_) * inner(hB_, hB_))
        mma = 1 - abs(sum(conj.(hA_) .* hB_)) / sqrt(inner(hA_, hA_) * inner(hB_, hB_))
        @printf("   waveform, %s: dPhi(u_LR-200) %+.3e, dPhi(u_LR) %+.3e, dPhi(u_LR+50) %+.3e rad; damp/amp at the same times %+.2e %+.2e %+.2e; mismatch on [u_LR-300, u_LR+100] %.2e (constant phase removed %.2e)\n",
                name, at(uLR - 200)[1], at(uLR)[1], at(uLR + 50)[1], at(uLR - 200)[2], at(uLR)[2], at(uLR + 50)[2], mm, mma)
    end
    flush(stdout)
end
