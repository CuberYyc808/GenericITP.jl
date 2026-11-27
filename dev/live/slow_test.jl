# Where a slow window test spends its steps (Cluster): the forward (or backward) test at dE = s Dm, steps binned in lambda
# with the separatrix distance d of the osculating orbit (d = -1: unbound).   julia dev/live/slow_test.jl a e x mu chi s [forward|backward]
using GenericITP, Printf
import GenericITP as G
a, e, x, mu, chi, s = parse.(Float64, ARGS[1:6]); dir = length(ARGS) > 6 ? ARGS[7] : "forward"
flux = G.with_unbound_e(LiveFlux(a, x), e)
Es, Ls, Qs, ps = G.separatrix_constants(flux, a, e, x); _, ru = G.separatrix_energy(a, Ls, Qs, ps / (1 + e), Es)
rLR = photon_ring_radius(a, Ls, Qs)
M = ITPModel(a, mu, flux, flux.equatorial, ru, rLR, (rLR + ru) / 2, G.horizons(a)[1], Es, Ls, Qs)
y1 = G.backward_leg(M, G.anchor_state(M, 0.0, chi), 1; dense=false).apocentres[1][2]; Dm = -G.energy_offset(M, y1[6], y1[7], y1[8])
y0 = G.anchor_state(M, s * Dm, chi)
t0 = time()
sol = dir == "forward" ? G.forward_leg(M, y0; stop_at_pericentre=true, dense=false).sol : G.backward_leg(M, y0, 1; stop_at_pericentre=true, dense=false).sol
@printf("%s test at %.9f Dm: %d steps, %.2f s, nf %d, rejected %d, ends at lambda %.5f, r %.6f\n", dir, s, length(sol.t), time() - t0,
        sol.stats.nf, sol.stats.nreject, sol.t[end], sol.u[end][1])
info(y) = (o = G.osculating_orbit(a, y[6], y[7], y[8]); A = G.polar_amplitude(a, y[6], y[7], y[8])[1]; G.separatrix_distance(flux, o, A, y[6], y[7], y[8]))
λs = sol.t; edges = range(λs[1], λs[end]; length=41)
for k in 1:40
    idx = findall(l -> min(edges[k], edges[k+1]) <= l <= max(edges[k], edges[k+1]), λs); isempty(idx) && continue
    ds = [info(sol.u[i]) for i in idx]; nb = count(<(0), ds); pos = filter(>(0), ds)
    @printf("   lambda %8.4f..%8.4f: %7d steps, r %.6f..%.6f, unbound %d, d of the bound %s\n", edges[k], edges[k+1], length(idx),
            minimum(sol.u[i][1] for i in idx), maximum(sol.u[i][1] for i in idx), nb, isempty(pos) ? "-" : @sprintf("%.2e..%.2e", minimum(pos), maximum(pos)))
end
# the densest stretch: consecutive steps
h = diff(λs); i = argmin(abs.(h)); j = max(1, i - 5):min(length(h), i + 5)
for k in j
    y = sol.u[k]; @printf("   step %d: lambda %.12f h %.3e r %.12f u_r %+.3e d %+.3e\n", k, λs[k], h[k], y[1], y[2], info(y))
end
