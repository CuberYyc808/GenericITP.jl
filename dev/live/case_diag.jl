# The separatrix point of one case and the structure of its window tests (Cluster).   julia dev/live/case_diag.jl a e x chi
using GenericITP, Printf
import GenericITP as G
import KerrGeodesics as KG
a, e, x, chi = parse.(Float64, ARGS[1:4]); mu = 1e-5
flux = G.with_unbound_e(LiveFlux(a, x), e)
Es, Ls, Qs, ps = G.separatrix_constants(flux, a, e, x); Eu, ru = G.separatrix_energy(a, Ls, Qs, ps / (1 + e), Es)
rLR = photon_ring_radius(a, Ls, Qs)
@printf("p_s %.10f (KG %.10f), E_s %.12f, L_s %.10f, Q_s %.10f; E_sep(L_s, Q_s) %.12f at r_u %.8f; r_LR %.6f, r_0 %.6f, horizon %.6f\n",
        ps, KG.kerr_geo_separatrix(a, e, x), Es, Ls, Qs, Eu, ru, rLR, 2 - 2a * Es / Ls, G.horizons(a)[1])
println("roots of the separatrix orbit: ", G.radial_roots_sorted(a, Es, Ls, Qs))
M = ITPModel(a, mu, flux, flux.equatorial, ru, rLR, (rLR + ru) / 2, G.horizons(a)[1], Es, Ls, Qs)
B = G.backward_leg(M, G.anchor_state(M, 0.0, chi), 1; dense=false); y1 = B.apocentres[1][2]
@printf("one cycle back from dE = 0: apocentre at lambda %.5f, %d steps, Dm %.6e, pericentres %s\n", B.apocentres[1][1], length(B.sol.t),
        -G.energy_offset(M, y1[6], y1[7], y1[8]), B.pericentres)
for (k, λ) in enumerate(range(B.sol.t[1], B.sol.t[end]; length=25))
    y = B.sol(λ); o = G.osculating_orbit(a, y[6], y[7], y[8])
    @printf("   lambda %8.4f r %9.5f u_r %+.3e dE %+.3e d %s\n", λ, y[1], y[2], G.energy_offset(M, y[6], y[7], y[8]),
            o === nothing ? "unbound" : @sprintf("%.3e", G.separatrix_distance(flux, o, G.polar_amplitude(a, y[6], y[7], y[8])[1], y[6], y[7], y[8])))
end
F = G.forward_leg(M, G.anchor_state(M, -0.44 * 4.285e-7, chi); stop_at_pericentre=true, dense=false)
@printf("forward test: %d steps, pericentres %s, barrier %.4f, ends at lambda %.5f r %.6f\n", length(F.sol.t), F.pericentres, F.barrier, F.sol.t[end], F.sol.u[end][1])
for λ in range(F.sol.t[1], F.sol.t[end]; length=25)
    y = F.sol(λ); o = G.osculating_orbit(a, y[6], y[7], y[8])
    @printf("   lambda %8.4f r %9.5f u_r %+.3e R_r %+.3e dE %+.3e d %s\n", λ, y[1], y[2], G.Rr(a, y[6], y[7], y[8], y[1]), G.energy_offset(M, y[6], y[7], y[8]),
            o === nothing ? "unbound" : @sprintf("%.3e", G.separatrix_distance(flux, o, G.polar_amplitude(a, y[6], y[7], y[8])[1], y[6], y[7], y[8])))
end
