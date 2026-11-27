# The right-hand side along the backward cycle from dE = 0 (Cluster): E', Lz', Q', d, e, the norms and fluxes at sample
# points between lambda1 and lambda2.   julia dev/live/case_diag2.jl a e x chi lambda1 lambda2
using GenericITP, Printf
import GenericITP as G
a, e, x, chi, l1, l2 = parse.(Float64, ARGS[1:6]); mu = 1e-5
flux = G.with_unbound_e(LiveFlux(a, x), e)
Es, Ls, Qs, ps = G.separatrix_constants(flux, a, e, x); Eu, ru = G.separatrix_energy(a, Ls, Qs, ps / (1 + e), Es)
rLR = photon_ring_radius(a, Ls, Qs)
M = ITPModel(a, mu, flux, flux.equatorial, ru, rLR, (rLR + ru) / 2, G.horizons(a)[1], Es, Ls, Qs)
B = G.backward_leg(M, G.anchor_state(M, 0.0, chi), 1)
du = zeros(8)
for λ in range(l1, l2; length=41)
    y = collect(B.sol(λ)); G.rhs!(du, y, M, λ); E, L, Q = y[6], y[7], y[8]
    o = G.osculating_orbit(a, E, L, Q); A = G.polar_amplitude(a, E, L, Q)[1]; d = G.separatrix_distance(flux, o, A, E, L, Q)
    F = fluxes(flux, d, o, A, L); N = norms(flux, d, o, A, L)
    @printf("lambda %8.4f r %.6f chi %.4f | E' %+.4e L' %+.4e Q' %+.4e | d %+.3e e %.6f dx %+.2e | F %.4e %.4e %.4e N %.4e %.4e kR %+.4e\n",
            λ, y[1], y[3], du[6] / mu, du[7] / mu, du[8] / mu, d, o === nothing ? NaN : o.e, G._dx(flux, o, A, L), F..., N...)
end
