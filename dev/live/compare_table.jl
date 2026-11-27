# Why the live model and the tabulated model (flux_grid) differ for an inclined orbit (Cluster): the fluxes and norms of
# both at states along the live trajectory, and the anchor window of the live model with its x terms removed.
#   julia dev/live/compare_table.jl a e x
using GenericITP, Printf
import GenericITP as G
a, e, x = parse.(Float64, ARGS[1:3]); mu, U, chi = 1e-5, 0.2, pi / 3
tb = LiveFlux(a, x); T = itp_trajectory(a, e, x, mu, U, chi; flux=tb)
grid = G.with_unbound_e(flux_grid(a, x; cache_dir=mktempdir()), e)
@printf("live:  dE- %.6e  dE+ %.6e  t_LR %.6f\n", T.info["dE_minus"], T.info["dE_plus"], T.info["t_LR_raw"])
Tg = itp_trajectory(a, e, x, mu, U, chi; flux=grid)
@printf("table: dE- %.6e  dE+ %.6e  t_LR %.6f\n", Tg.info["dE_minus"], Tg.info["dE_plus"], Tg.info["t_LR_raw"])
y(λ) = λ >= T.λsplit ? T.forward(λ) : T.backward(λ)
println("states along the live trajectory: live (L) and table (T) at the same state")
A = T.info["apocentres"]
for λ in vcat(range(A[1], A[end]; length=13), range(A[end], T.λtaper; length=7)[2:end])
    s = y(λ); E, L, Q = s[6], s[7], s[8]; o = G.osculating_orbit(a, E, L, Q)
    o === nothing && (@printf("lambda %+8.3f: no bound osculating orbit\n", λ); continue)
    Ap = G.polar_amplitude(a, E, L, Q)[1]; dx = G._dx(tb, o, Ap, L)
    dL = G.separatrix_distance(tb, o, Ap, E, L, Q); dT = G.separatrix_distance(grid, o)
    FL = fluxes(tb, dL, o, Ap, L); FT = fluxes(grid, dT, o); NL = norms(tb, dL, o, Ap, L); NT = norms(grid, dT, o, Ap, L)
    @printf("lambda %+8.3f r %6.3f e %.5f dx %+.2e | d L %.4e T %.4e | F_E T/L-1 %+.1e F_L %+.1e F_Q %+.1e | N_E %+.1e N_L %+.1e | k_R L %+.4e T %+.4e\n",
            λ, s[1], o.e, dx, dL, dT, FT[1] / FL[1] - 1, FT[2] / FL[2] - 1, FT[3] == 0 ? 0.0 : FT[3] / FL[3] - 1, NT[1] / NL[1] - 1, NT[2] / NL[2] - 1, NL[3], NT[3])
end
# variants of the live model: the table's own interpolation inside the first d node; no x terms
for (name, f) in (("live, table polynomial inside d_1", () -> LiveFlux(a, x; law=false)),
                  ("live, d and fluxes at x_s", () -> (t = LiveFlux(a, x); t.psx = G.cubic_spline(collect(range(0.0, 0.96; length=97)), zeros(97)); t.dA = nothing; t.dlnFu = nothing; t)))
    T2 = itp_trajectory(a, e, x, mu, U, chi; flux=f())
    @printf("%s: dE- %.6e  dE+ %.6e  t_LR %.6f  phi_LR %.6f\n", name, T2.info["dE_minus"], T2.info["dE_plus"], T2.info["t_LR_raw"], T2.info["phi_LR_raw"])
end
