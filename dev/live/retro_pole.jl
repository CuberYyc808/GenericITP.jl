# What happens at the zero of R_L on a retrograde trajectory (Cluster): the trajectory without the check of itp_trajectory,
# Lz and r_0 = 2 - 2aE/Lz around the radius where they meet.   julia dev/live/retro_pole.jl a e x
using GenericITP, Printf
import GenericITP as G
import KerrGeodesics as KG
a, e, x = parse.(Float64, ARGS[1:3]); mu, U, chi = 1e-5, 0.5, 1.0
flux = G.with_unbound_e(LiveFlux(a, x), e)
Es, Ls, Qs, ps = G.separatrix_constants(flux, a, e, x); _, ru = G.separatrix_energy(a, Ls, Qs, ps / (1 + e), Es)
rLR = photon_ring_radius(a, Ls, Qs); rf = (rLR + ru) / 2
M = ITPModel(a, mu, flux, flux.equatorial, ru, rLR, rf, G.horizons(a)[1], Es, Ls, Qs)
@printf("a %.2f e %.2f x %+.2f: L_s %.6f, r_u %.4f, r_f %.4f, r_LR %.4f, r_0 %.4f\n", a, e, x, Ls, ru, rf, rLR, 2 - 2a * Es / Ls); flush(stdout)
w = try anchor_window(M, chi) catch err; println("anchor_window failed: ", sprint(showerror, err)[1:min(end, 200)]); nothing end
w === nothing && exit()
@printf("window dE- %.6e dE+ %.6e\n", w.dE_minus, w.dE_plus); flush(stdout)
F = G.forward_leg(M, G.anchor_state(M, G.anchor_offset(w, U), chi))
println("forward leg: retcode ", F.sol.retcode, ", ends at r = ", F.sol.u[end][1], " (r_LR ", rLR, ")")
du = zeros(8)
for λ in range(F.sol.t[1], F.sol.t[end]; length=4000)
    y = F.sol(λ); r0 = 2 - 2a * y[6] / y[7]
    (rLR < y[1] < ru + 0.3) || continue
    G.rhs!(du, collect(y), M, λ)
    abs(y[1] - r0) < 0.15 && @printf("lambda %.5f r %.6f r_0 %.6f Lz %+.8f Lz' %+.3e (Lz - L_s)/mu %+.2f\n", λ, y[1], r0, y[7], du[7], (y[7] - Ls) / mu)
end
yL = F.sol.u[end]; @printf("at the end: (E - E_s)/mu %.3f (Lz - L_s)/mu %.3f (Q - Q_s)/mu %.3f, mass shell %.1e\n", (yL[6] - Es) / mu, (yL[7] - Ls) / mu, (yL[8] - Qs) / mu,
                            abs(yL[2]^2 - G.Rpot(a, yL[6], yL[7], yL[8], yL[1])))
