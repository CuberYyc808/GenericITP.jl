# Where the time of one itp_trajectory goes (Cluster): the call twice (the second without compilation), its steps, and a
# flat profile of the second call.   julia dev/live/profile_case.jl a e x mu U chi n_back
using GenericITP, Printf, Profile
import GenericITP as G
a, e, x, mu, U, chi = parse.(Float64, ARGS[1:6]); nb = parse(Int, ARGS[7])
for k in 1:2
    t0 = time(); T = itp_trajectory(a, e, x, mu, U, chi; n_back=nb); t = time() - t0; i = T.info
    @printf("call %d: %.2f s (window %.2f with %d tests, legs %.2f); %d nodes, %d torus averages\n", k, t, i["seconds_window"], i["window_tests"],
            i["seconds_legs"], i["norm_nodes"], i["torus_averages"]); flush(stdout)
end
T = itp_trajectory(a, e, x, mu, U, chi; n_back=nb); M = T.model; y0 = G.anchor_state(M, T.info["dE_a"], chi)
tF = @elapsed F = G.forward_leg(M, y0); tB = @elapsed B = G.backward_leg(M, y0, nb); tH = @elapsed G.handover(a, F.yLR, M.equatorial)
tT = @elapsed G.trajectory_from_apocentre(M, y0; n_back=nb)
@printf("legs with the lattice filled: forward %.3f s (%d steps), backward %.3f s (%d steps), handover to the plunge geodesic %.3f s, all %.3f s\n",
        tF, length(F.sol.t), tB, length(B.sol.t), tH, tT)
tb = G.with_unbound_e(LiveFlux(a, x), e); M2 = ITPModel(a, mu, tb, tb.equatorial, M.ru, M.rLR, M.rf, M.rH, M.Es, M.Ls, M.Qs)
t1 = @elapsed G.backward_leg(M2, G.anchor_state(M2, 0.0, chi), 1; dense=false); n1 = tb.evaluations
t2 = @elapsed G.backward_leg(M2, G.anchor_state(M2, 0.0, chi), 1; dense=false)
@printf("one backward cycle on an empty lattice %.3f s (%d torus averages), again %.3f s\n", t1, n1, t2); flush(stdout)
Profile.clear(); @profile itp_trajectory(a, e, x, mu, U, chi; n_back=nb)
Profile.print(format=:flat, sortedby=:count, mincount=30, noisefloor=2)
