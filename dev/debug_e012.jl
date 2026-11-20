# Why does the grid model hang at e = 0.12 (x = 1)? Time every window leg.
using GenericITP, Printf
import GenericITP as G
out = ARGS[1]; a = 0.9; mu = 1e-5; x = 1.0; e = parse(Float64, get(ENV, "DBG_E", "0.12"))
onept(es) = FluxTable(joinpath(out, "small_e", @sprintf("tables_a0.9_e%.0e_x%.2f.toml", es, x)))
tabs = [FluxTable(joinpath(out, "unified", "tables_a0.9_e0_x1.00.toml")); onept.([1e-2, 3e-2, 5e-2, 1e-1, 2e-1, 3e-1, 5e-1, 7e-1]);
        FluxTable(joinpath(@__DIR__, "..", "test", "data", "tables_ecc.toml"))]
tb2 = FluxTable2D(tabs)
Es, Ls, Qs, ps = G.separatrix_constants(tb2, a, e, x); _, ru = G.separatrix_energy(a, Ls, Qs, ps / (1 + e), Es)
rLR = photon_ring_radius(a, Ls, Qs)
M = G.ITPModel(a, mu, tb2, true, ru, rLR, (rLR + ru) / 2, G.horizons(a)[1], Es, Ls, Qs)
t = @elapsed B = G.backward_leg(M, G.anchor_state(M, 0.0, 0.0), 1; dense=false)
@printf("Dm leg %.1f s, %d steps, end lambda %.2f r %.4f, apocentres %d\n", t, length(B.sol.t), B.sol.t[end], B.sol.u[end][1], length(B.apocentres)); flush(stdout)
y1 = B.apocentres[1][2]; Dm = -G.energy_offset(M, y1[6], y1[7], y1[8]); @printf("Dm %.4e\n", Dm)
for f in (-1.0, -0.5, 0.0, 0.5, 1.0)
    t1 = @elapsed F = G.forward_leg(M, G.anchor_state(M, f * Dm, 0.0); stop_at_pericentre=true, dense=false)
    t2 = @elapsed P = G.backward_leg(M, G.anchor_state(M, f * Dm, 0.0), 1; stop_at_pericentre=true, dense=false)
    @printf("dE/Dm %+.1f: forward %.1f s %d steps (peri %s, end lambda %.2f r %.4f); backward %.1f s %d steps (peri %s, end %.2f r %.4f)\n", f, t1,
            length(F.sol.t), !isempty(F.pericentres), F.sol.t[end], F.sol.u[end][1], t2, length(P.sol.t), !isempty(P.pericentres), P.sol.t[end], P.sol.u[end][1]); flush(stdout)
end
w = anchor_window(M, 0.0); println(w); flush(stdout)
y0 = G.anchor_state(M, G.anchor_offset(w, 0.5), 0.0)
t = @elapsed F = G.forward_leg(M, y0; dense=false); @printf("U 0.5 forward %.1f s %d steps end %.2f r %.4f\n", t, length(F.sol.t), F.sol.t[end], F.sol.u[end][1]); flush(stdout)
t = @elapsed B = G.backward_leg(M, y0, 3; dense=false); @printf("U 0.5 backward %.1f s %d steps end %.2f, apocentres %d\n", t, length(B.sol.t), B.sol.t[end], length(B.apocentres))
