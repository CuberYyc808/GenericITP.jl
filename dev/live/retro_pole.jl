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
# the forward leg, stopped at a distance δ outside the zero of R_L (the leg itself does not get through: the step size collapses)
y0 = G.anchor_state(M, G.anchor_offset(w, U), chi); du = zeros(8)
for δ in (0.3, 0.1, 0.03, 0.01, 3e-3, 1e-3, 3e-4, 1e-4, 1e-5, 1e-6, 1e-8)
    cb = G.DE.ContinuousCallback((u, t, i) -> u[1] - (2 - 2a * u[6] / u[7]) - δ, nothing, G.DE.terminate!)
    t0 = time(); sol = G.DE.solve(G.DE.ODEProblem(G.rhs!, copy(y0), (0.0, 20000.0), M), G.DE.Vern9(); G.SOLVER..., maxiters=10^6, callback=cb, dense=false)
    y = sol.u[end]; G.rhs!(du, y, M, sol.t[end])
    @printf("r - r_0 = %.0e: lambda %.6f r %.6f r_0 %.6f (Lz - L_s)/mu %+.4e Lz' %+.3e (E - E_s)/mu %+.3f | %d steps, %.1f s, %s\n", δ, sol.t[end], y[1], 2 - 2a * y[6] / y[7],
            (y[7] - Ls) / mu, du[7], (y[6] - Es) / mu, length(sol.t), time() - t0, sol.retcode); flush(stdout)
end
