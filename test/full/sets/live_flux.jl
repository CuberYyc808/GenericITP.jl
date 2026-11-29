using GenericITP, Test
import GenericITP as G
import KerrGeodesics as KG

@testset "torus averages: converged in the number of nodes" begin
    S = G.default_fluxes()
    for (a, e, x, d) in ((0.9, 0.85, 0.5, 1e-2), (0.9, 0.85, 0.5, 1e-6), (0.5, 0.3, -0.7, 1e-4), (0.99, 0.6, 1.0, 1e-3), (0.2, 0.05, 0.3, 0.2))
        Sl = FluxSlice(S, a, x); p = KG.kerr_geo_separatrix(a, e, x) + d; C = G.constants_pex(a, p, e, x); F = fluxes(Sl, d, e)
        o = G.osculating_orbit(a, C...)
        m1 = (o.r1 - o.r4) * (o.r2 - o.r3) / ((o.r1 - o.r3) * (o.r2 - o.r4)); K = pi / (2 * G.landen(m1)[1])
        n = G.radial_nodes(a, C[1], C[2], o.r1, o.r2, o.r3, o.r4, K)
        z = G.torus_average(a, abs(x) == 1, 1.0, C..., F; orbit=o); z2 = G.torus_average(a, abs(x) == 1, 1.0, C..., F; orbit=o, n1=2n, n2=32)
        @test z.NE ≈ z2.NE rtol = 1e-11
        @test z.NL ≈ z2.NL rtol = 1e-11
        @test z.kR ≈ z2.kR rtol = 1e-9
    end
end

@testset "radial roots: Newton and Vieta against the eigenvalues" begin
    for (a, e, x, d) in ((0.9, 0.85, 0.5, 1e-2), (0.9, 0.85, 0.5, 1e-5), (0.5, 0.3, -0.7, 0.3), (0.99, 0.6, 1.0, 1e-3), (0.0, 0.4, 1.0, 0.05), (0.7, 0.01, 0.2, 0.1))
        C = G.constants_pex(a, KG.kerr_geo_separatrix(a, e, x) + d, e, x)
        zf = G.fast_radial_roots(a, C...); ze = G.radial_roots_sorted(a, C...)
        @test zf !== nothing
        tol = 1e-9 * max(1.0, 1e-4 / d)                         # r2, r3 are conditioned like 1/(r2 - r3)
        @test all(abs(zf[k] - ze[k]) <= tol * abs(ze[1]) for k in 1:4)
        o = G.osculating_orbit(a, C...)
        @test o.e ≈ e atol = 1e-8 * max(1.0, 1e-4 / d)
    end
    C = G.constants_pex(0.9, KG.kerr_geo_separatrix(0.9, 0.5, 0.5) + 0.01, 0.5, 0.5)
    @test G.osculating_orbit(0.9, C[1] + 1e-3, C[2], C[3]) === nothing            # above the separatrix energy: no bound orbit
end

@testset "flux slice: the fast evaluation against the node-by-node interpolation" begin
    S = G.default_fluxes()
    for (a, x) in ((0.9, 0.5), (0.6, -0.4), (0.9, 1.0)), d in (0.0, 1e-5, 1e-3, 0.0123, 0.3, 0.7), e in (0.0, 0.005, 0.37, 0.85)
        Sl = FluxSlice(S, a, x)
        ref = G._flux_e(Sl.es, [v[1] for v in Sl.V], [G._flux_d(v, d) for v in Sl.V], e, d); F = fluxes(Sl, d, e)
        @test all(isapprox(F[i], ref[i]; rtol=1e-12, atol=1e-300) for i in 1:3)
    end
    Sl = FluxSlice(S, 0.9, 0.5); h = 1e-3; Sp = FluxSlice(S, 0.9, 0.5 + h); Sm = FluxSlice(S, 0.9, 0.5 - h)
    dA = (Sp.A .- Sm.A) ./ 2h; dl = (Sp.lnFu .- Sm.lnFu) ./ 2h                    # x shift: first order
    F = G.slice_fluxes(Sl, 0.01, 0.3, dA, dl, 2e-4); ref = fluxes(FluxSlice(S, 0.9, 0.5002), 0.01, 0.3)
    @test all(isapprox(F[i], ref[i]; rtol=1e-6) for i in 1:3)
end

@testset "LiveFlux: the lattice against torus averages on the osculating orbit" begin
    a, e, x = 0.9, 0.6, 0.5
    tb = LiveFlux(a, x); T = itp_trajectory(a, e, x, 1e-5, 0.3, 1.0; flux=tb)
    worst = 0.0
    for λ in range(T.λpast, T.λtaper; length=400)
        y = λ >= T.λsplit ? T.forward(λ) : T.backward(λ); E, L, Q = y[6], y[7], y[8]
        o = G.osculating_orbit(a, E, L, Q); o === nothing && continue
        A = G.polar_amplitude(a, E, L, Q)[1]; d = G.separatrix_distance(tb, o, A, E, L, Q); d > 1e-4 || continue
        z = G.torus_average(a, false, 1.0, E, L, Q, fluxes(tb, d, o, A, L); orbit=o); N = norms(tb, d, o, A, L)
        worst = max(worst, abs(N[1] / z.NE - 1), abs(N[2] / z.NL - 1), abs(N[3] - z.kR) / abs(z.kR))
    end
    @test worst < 2e-5
    @test T.info["norm_nodes"] < 400
    w = anchor_window(T)                                        # the bracket of the window is a bracket
    yes(dE) = !isempty(G.forward_leg(T.model, G.anchor_state(T.model, dE, 1.0); stop_at_pericentre=true, dense=false).pericentres)
    @test yes(w.dE_minus - 1e-10) && !yes(w.dE_minus + 1e-10)
    T2 = itp_trajectory(a, e, x, 1e-5, 0.3, 1.0; window=w, n_back=5)             # the same anchor with a longer history
    @test length(apocentres(T2)) == 6
    @test T2.info["t_LR_raw"] ≈ T.info["t_LR_raw"] atol = 1e-6
end

@testset "LiveFlux at a = 0: the radial motion does not depend on x" begin
    T = [itp_trajectory(0.0, 0.3, x, 1e-5, 0.5, 0.3) for x in (1.0, 0.5, -0.7)]
    for k in 2:3                                               # the three windows are searched separately, each to 1e-12
        @test T[k].info["t_LR_raw"] ≈ T[1].info["t_LR_raw"] atol = 2e-3
        @test T[k].info["dE_minus"] ≈ T[1].info["dE_minus"] atol = 5e-12
        @test T[k].info["dE_plus"] ≈ T[1].info["dE_plus"] atol = 5e-12
        @test T[k].info["L_LR"]^2 + T[k].info["Q_LR"] ≈ T[1].info["L_LR"]^2 atol = 1e-7
    end
end

@testset "turn-on window from two points of the history" begin
    T = itp_trajectory(0.9, 0.6, 0.5, 1e-5, 0.3, 1.0; n_back=9)
    A = apocentres(T)
    @test turn_on_lambda(T, 9) == A[1] && turn_on_lambda(T, 0) == A[end]
    @test turn_on_lambda(T, 7.5) ≈ (A[end-7] + A[end-8]) / 2
    W = turn_on_window(T, turn_on_lambda(T, 9), turn_on_lambda(T, 7), T.info["lambda_LR"])
    @test W.eps == 1e-12
    @test G.window_value(W, W.start) ≈ 1e-12 rtol = 1e-6
    @test 1 - G.window_value(W, W.lambda_rel) ≈ 1e-12 rtol = 1e-3      # 1 - w carries the rounding of w, 1e-16 / 1e-12
    @test W.start == A[1] && W.lambda_rel == A[3]
end

@testset "window search on the linear motion about a drifting barrier" begin
    # exp(-κ2 tau) = x - x0 on the passing side; turning tests (sqrt(B + Bc) +- sqrt(Bc))^2, B = x0 - x (+: the barrier
    # drifts towards the orbit, turning down to B = -Bc; -: away from it)
    κ2, x0, tol = 3.5, -0.49, 1e-6
    for Bc in (0.0, 3e-6, 1e-4)
        fwd(x) = x > x0 + Bc ? (-1, -log(x - x0) / κ2) : (1, -2log(sqrt(x0 - x + Bc) + sqrt(Bc)) / κ2)
        bwd(x) = x > x0 ? (-1, -log(x - x0) / κ2) : (1, -2log(sqrt(x0 - x + Bc) - sqrt(Bc) + 1e-300) / κ2)
        e1, n1 = G.window_end(fwd, -0.5, 0.06, κ2, tol)
        e2, n2 = G.window_end(bwd, -0.5, 0.06, κ2, tol)
        @test abs(e1 - (x0 + Bc)) < 2tol && n1 <= 8
        @test abs(e2 - x0) < 2tol && n2 <= 8
    end
    # tests whose time says nothing (no whirl): the end is bracketed by the outcome alone
    flat(x) = x > x0 ? (-1, 5.0) : (1, 5.0)
    e3, n3 = G.window_end(flat, -0.5, 0.06, κ2, tol)
    @test abs(e3 - x0) < tol && n3 < 40
end

@testset "LiveFlux: d from the energy offset next to the separatrix" begin
    a, e, x = 0.9, 0.85, 0.5; tb = LiveFlux(a, x)
    for d in (8e-5, 3e-5, 1e-5, 1e-6)
        p = tb.ps(e) + d; E, L, Q = G.constants_pex(a, p, e, x); o = G.osculating_orbit(a, E, L, Q)
        A = G.polar_amplitude(a, E, L, Q)[1]
        @test G.separatrix_distance(tb, o, A, E, L, Q) ≈ d rtol = 2e-3
    end
    @test G.whirl_onset(1e-7) == 0 && G.whirl_onset(1e-5) == 1
end

@testset "ISSO history in deviation variables" begin
    I = isso_data_cached(0.9, -1.0; cache_dir=joinpath(dirname(@__DIR__), "data"), lmax=30)   # retrograde ISCO of a = 0.9
    T1 = isso_trajectory(0.9, -1.0, 1e-5, 1.0; isso=I); T2 = isso_trajectory(0.9, -1.0, 1e-5, 2.0; isso=I)
    @test abs(T1.info["t_LR_raw"] - T2.info["t_LR_raw"]) < 1e-8          # equatorial: chi_a does not matter (absolute variables: 6e-6)
    @test T1.forward.sol.stats.naccept < 2000                             # absolute variables: 6e4 steps, set by rounding
    D = G.CircularDeviation(T1.model, I); y = T1.forward(0.5 * T1.info["lambda0"])
    e, l, q = y[6] - I.E, y[7] - I.L, 0.0
    exact = Float64(G.Rr(big(0.9), big(I.E) + big(e), big(I.L) + big(l), big(q), big(y[1])))
    @test G._Rr_dev(D, y[1], e, l, q) ≈ exact atol = 1e-15
end
