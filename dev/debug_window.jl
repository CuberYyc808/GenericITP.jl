# Why is the ecc window bisection at mu = 1e-4 slow? Time every leg of Algorithm 1.
using GenericITP, Printf
import GenericITP as G
flux = FluxTable(joinpath(@__DIR__, "..", "test", "data", "tables_ecc.toml"))
so = flux.separatrix; a = 0.9; mu = parse(Float64, get(ENV, "DBG_MU", "1e-4"))
Es, Ls, Qs, ps = (Float64(so[k]) for k in ("E_s", "L_s", "Q_s", "p_s"))
_, ru = G.separatrix_energy(a, Ls, Qs, ps / 1.85, Es); rLR = photon_ring_radius(a, Ls, Qs)
M = G.ITPModel(a, mu, flux, true, ru, rLR, (rLR + ru) / 2, G.horizons(a)[1], Es, Ls, Qs)
t = @elapsed B = G.backward_leg(M, G.anchor_state(M, 0.0, 0.0), 1; dense=false)
y1 = B.apocentres[1][2]; Dm = -G.energy_offset(M, y1[6], y1[7], y1[8])
@printf("Dm %.4e (%.1f s)\n", Dm, t); flush(stdout)
for f in (-1.0, -0.75, -0.5, -0.25, 0.0, 0.25, 0.5, 0.75, 1.0)
    dE = f * Dm
    t1 = @elapsed F = G.forward_leg(M, G.anchor_state(M, dE, 0.0); stop_at_pericentre=true, dense=false)
    t2 = @elapsed P = G.backward_leg(M, G.anchor_state(M, dE, 0.0), 1; stop_at_pericentre=true, dense=false)
    @printf("dE/Dm %+.2f: forward %.1f s (peri %s, end lambda %.2f r %.4f), backward %.1f s (peri %s, end lambda %.2f r %.4f)\n", f, t1,
            !isempty(F.pericentres), F.sol.t[end], F.sol.u[end][1], t2, !isempty(P.pericentres), P.sol.t[end], P.sol.u[end][1]); flush(stdout)
end

# the whole trajectory at mu = 1e-4, timed piece by piece
t = @elapsed w = anchor_window(M, 0.0); @printf("window %.1f s: %s\n", t, w); flush(stdout)
t = @elapsed T = itp_trajectory(0.9, 0.85, 1.0, mu, 0.5, 0.0; flux=flux, window=w, n_back=3); @printf("trajectory %.1f s, t_LR %.4f\n", t, T.info["t_LR_raw"]); flush(stdout)
for nb in (16, 32)
    t = @elapsed T = itp_trajectory(0.9, 0.85, 1.0, mu, 0.5, 0.0; flux=flux, window=w, n_back=nb)
    C = cycle_fluxes(T); @printf("n_back %d: %.1f s, last cycle d %.3f dE %.1e\n", nb, t, C[end].d, C[end].dE_rel); flush(stdout)
end
