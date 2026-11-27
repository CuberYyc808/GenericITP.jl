# Where the time of itp_trajectory goes (Cluster): the right-hand side piece by piece, and the legs of the window search.
using GenericITP, Printf
import GenericITP as G
# micro-benchmarks inside functions (no global-scope overhead)
function bench(a, E, L, Q, tb, d, o, A, M, y, n=200000)
    du = zeros(8)
    t1 = @elapsed for _ in 1:n; G.fast_radial_roots(a, E, L, Q); end
    t2 = @elapsed for _ in 1:n; G.osculating_orbit(a, E, L, Q); end
    t3 = @elapsed for _ in 1:n; fluxes(tb, d, o, A, L); end
    t4 = @elapsed for _ in 1:n; norms(tb, d, o, A, L); end
    t5 = @elapsed for _ in 1:n; G.rhs!(du, y, M, 0.0); end
    t6 = @elapsed for _ in 1:n; G.radial_roots_sorted(a, E, L, Q); end
    al = (@allocated(G.fast_radial_roots(a, E, L, Q)), @allocated(G.osculating_orbit(a, E, L, Q)), @allocated(fluxes(tb, d, o, A, L)),
          @allocated(norms(tb, d, o, A, L)), @allocated(G.rhs!(du, y, M, 0.0)))
    @printf("   in functions: fast roots %.3f us (%s), osculating_orbit %.3f, eigenvalue roots %.3f, fluxes %.3f, norms %.3f, rhs %.3f us; bytes %s\n",
            1e6t1 / n, G.fast_radial_roots(a, E, L, Q) === nothing ? "nothing!" : "ok", 1e6t2 / n, 1e6t6 / n, 1e6t3 / n, 1e6t4 / n, 1e6t5 / n, al)
end
a, e, x, mu, U, chi = 0.9, 0.85, 0.5, 1e-5, 0.2, pi / 3
for xx in (x, 1.0)
    tb = LiveFlux(a, xx); T = itp_trajectory(a, e, xx, mu, U, chi; flux=tb); M = T.model
    println("==== x = $xx")
    for λ in (T.info["apocentres"][2] * 0.5, -0.3)
        y = collect(T.backward(λ)); du = zeros(8); E, L, Q = y[6], y[7], y[8]
        o = G.osculating_orbit(a, E, L, Q); A = G.polar_amplitude(a, E, L, Q)[1]; d = G.separatrix_distance(tb, o, A, E, L, Q)
        n = 100000
        t1 = @elapsed for _ in 1:n; G.rhs!(du, y, M, λ); end
        t2 = @elapsed for _ in 1:n; G.osculating_orbit(a, E, L, Q); end
        t3 = @elapsed for _ in 1:n; fluxes(tb, d, o, A, L); end
        t4 = @elapsed for _ in 1:n; norms(tb, d, o, A, L); end
        t5 = @elapsed for _ in 1:n; G.polar_amplitude(a, E, L, Q); G.separatrix_distance(tb, o, A, E, L, Q); end
        t6 = @elapsed for _ in 1:n; fluxes(tb.S, d, o.e); end
        al = @allocated G.rhs!(du, y, M, λ)
        bench(a, E, L, Q, tb, d, o, A, M, y)
        @printf("lambda %+7.2f d %.2e: rhs %.2f us (%d bytes) = roots %.2f + fluxes %.2f (one slice %.2f) + norms %.2f + amplitude, d %.2f + rest\n",
                λ, d, 1e6t1 / n, al, 1e6t2 / n, 1e6t3 / n, 1e6t6 / n, 1e6t4 / n, 1e6t5 / n)
    end
    w = (dE_minus=T.info["dE_minus"], dE_plus=T.info["dE_plus"])
    for δ in (1e-7, 1e-9, 1e-11, 1e-13, 1e-15), s in (-1, 1)
        dE = w.dE_minus + s * δ
        t = @elapsed F = G.forward_leg(M, G.anchor_state(M, dE, chi); stop_at_pericentre=true, dense=false)
        @printf("forward leg at dE- %+.0e: %s, %.3f s, %d rhs calls, %d steps (%d rejected), ends at lambda %.3f\n", s * δ,
                isempty(F.pericentres) ? "plunges" : "returns", t, F.sol.stats.nf, F.sol.stats.naccept, F.sol.stats.nreject, F.sol.t[end])
    end
    for δ in (1e-7, 1e-11, 1e-15), s in (-1, 1)
        dE = w.dE_plus + s * δ
        t = @elapsed B = G.backward_leg(M, G.anchor_state(M, dE, chi), 1; stop_at_pericentre=true, dense=false)
        @printf("backward leg at dE+ %+.0e: %s, %.3f s, %d rhs calls, %d steps, ends at lambda %.3f\n", s * δ,
                isempty(B.pericentres) ? "no past pericentre" : "past pericentre", t, B.sol.stats.nf, B.sol.stats.naccept, B.sol.t[end])
    end
    t = @elapsed G.backward_leg(M, G.anchor_state(M, 0.0, chi), 1; dense=false); @printf("one backward cycle (Dm): %.3f s\n", t)
    ru = M.ru; κ = sqrt(G.Rrr(a, M.Es, M.Ls, M.Qs, ru) / 2); @printf("whirl rate kappa = sqrt(R''(r_u)/2) = %.4f per Mino time\n", κ)
end
