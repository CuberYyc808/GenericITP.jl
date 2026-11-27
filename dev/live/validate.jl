# LiveFlux (norms evaluated along the trajectory) on the Cluster:
#   1. torus_average (Mino-time nodes) against uniform psi nodes at very high resolution;
#   2. the lattice interpolation against the exact torus average on the osculating orbit along trajectories;
#   3. timing of itp_trajectory step by step, first and second call;
#   4. against the tabulated model (flux_grid).
#   julia dev/live/validate.jl <part> [args]
using GenericITP, Printf
import GenericITP as G
import KerrGeodesics as KG

# the torus average on uniform nodes in psi, r = p/(1 + e cos psi) (the implementation up to 2026-11-26)
function torus_psi(a, equatorial, mu, E, L, Q, F; n1=16384, n2=128)
    o = G.osculating_orbit(a, E, L, Q); p, e, r3, r4 = o.p, o.e, o.r3, o.r4
    A, bzp, bzm = G.polar_amplitude(a, E, L, Q)
    FE, FL, FQ = F; rE, rL, rQ = -mu * FE, -mu * FL, -mu * FQ
    sw = 0.0; sE_ = 0.0; sL_ = 0.0; aE = 0.0; aQ = 0.0; aR = 0.0
    nχ = equatorial ? 1 : n2
    for i in 1:n1
        ψ = 2pi * (i - 0.5) / n1; c = cos(ψ)
        r = p / (1 + e * c)
        ψd = sqrt(max((1 - E^2) * (r - r3) * (r - r4), 0.0)) * (1 + e * c) / sqrt(1 - e^2)
        ur = p * e * sin(ψ) / (1 + e * c)^2 * ψd
        RE, RL, RQ = G.RC(a, E, L, Q, r)
        for j in 1:nχ
            χ = equatorial ? 0.0 : 2pi * (j - 0.5) / n2
            z = A * sin(χ); χd = equatorial ? 1.0 : sqrt(max(bzp - bzm * sin(χ)^2, 0.0))
            uth = equatorial ? 0.0 : -A * cos(χ) * χd / sqrt(1 - z^2)
            Tt, Tp = G.dt_dphi(a, E, L, Q, r, 1 - z^2)
            sE, sL = G.loss_profiles(r, ur, acos(z), uth, Tt, Tp)
            w = 1 / (ψd * χd)
            sw += w * Tt; sE_ += w * sE * Tt; sL_ += w * sL * Tt
            aE += w * RE * Tt * sE / RL; aQ += w * RQ * Tt * sL / RL; aR += w * ur^2 * Tt * sE / RL
        end
    end
    NE = sE_ / sw; NL = sL_ / sw
    sp = -(rE / NE) * aE - (equatorial ? 0.0 : (rQ / NL) * aQ); sr = 2rE / NE * aR
    (NE=NE, NL=NL, kR=(rL * sw - sp) / sr)
end

function part_torus()
    S = G.default_fluxes()
    println("torus_average (Mino-time nodes) against uniform psi nodes (16384 x 128; 2^20 x 128 for d <= 1e-4)")
    worst = 0.0
    for a in (0.0, 0.5, 0.9, 0.99), x in (1.0, 0.5, 0.05, -0.5, -1.0), e in (0.01, 0.3, 0.85, 0.9), d in (1e-6, 1e-4, 1e-2, 0.3)
        (a == 0.0 && x != 1.0 && x != 0.5) && continue
        Sl = FluxSlice(S, a, x); eq = abs(x) == 1
        p = KG.kerr_geo_separatrix(a, e, x) + d; C = G.constants_pex(a, p, e, x); F = fluxes(Sl, d, e)
        o = G.osculating_orbit(a, C...)
        o === nothing && (@printf("a %.2f x %+.2f e %.2f d %.0e: no bound osculating orbit\n", a, x, e, d); continue)
        z = G.torus_average(a, eq, 1.0, C..., F; orbit=o)
        t = @elapsed for _ in 1:20; G.torus_average(a, eq, 1.0, C..., F; orbit=o); end
        nr = G.radial_nodes(a, C[1], C[2], o.r1, o.r2, o.r3, o.r4, pi / (2 * G.landen((o.r1 - o.r4) * (o.r2 - o.r3) / ((o.r1 - o.r3) * (o.r2 - o.r4)))[1]))
        z2 = G.torus_average(a, eq, 1.0, C..., F; orbit=o, n1=2nr, n2=32)                       # self-convergence
        ref = torus_psi(a, eq, 1.0, C..., F; n1=d <= 1e-4 ? 2^20 : 16384, n2=d <= 1e-4 ? 32 : 128)
        r(u, v) = abs(u / v - 1)
        err = max(r(z.NE, ref.NE), r(z.NL, ref.NL)); errk = r(z.kR, ref.kR); self = max(r(z.NE, z2.NE), r(z.NL, z2.NL), r(z.kR, z2.kR))
        worst = max(worst, self)
        @printf("a %.2f x %+.2f e %.2f d %.0e: n1 %4d  vs psi: N %.1e k_R %.1e | doubled nodes: %.1e | %.3f ms\n", a, x, e, d, nr, err, errk, self, 1e3t / 20)
    end
    @printf("largest change on doubling the nodes: %.1e\n", worst)
end

# exact norms on the osculating orbit of the state y, with the model's own d and fluxes
function exact_norms(tb, a, y)
    E, L, Q = y[6], y[7], y[8]; o = G.osculating_orbit(a, E, L, Q); o === nothing && return nothing
    A = G.polar_amplitude(a, E, L, Q)[1]; d = G.separatrix_distance(tb, o, A, E, L, Q)
    d > 2e-6 || return nothing
    z = G.torus_average(a, tb.equatorial, 1.0, E, L, Q, fluxes(tb, d, o, A, L); orbit=o)
    w = o.e <= tb.e1 ? 0.0 : G.smoothstep((o.e - tb.e1) / (tb.e2 - tb.e1))
    (d=d, e=o.e, N=(z.NE, z.NL, w * z.kR), lattice=norms(tb, d, o, A, L))
end

function build(a, e, x, mu, U, chi; n_back=3, flux=LiveFlux(a, x))
    t = Dict{String,Float64}()
    t0 = time(); flux = G.with_unbound_e(flux, e)
    Es, Ls, Qs, ps = G.separatrix_constants(flux, a, e, x); _, ru = G.separatrix_energy(a, Ls, Qs, ps / (1 + e), Es)
    rLR = photon_ring_radius(a, Ls, Qs)
    M = ITPModel(a, Float64(mu), flux, flux.equatorial, ru, rLR, (rLR + ru) / 2, G.horizons(a)[1], Es, Ls, Qs); t["model"] = time() - t0
    t0 = time(); w = anchor_window(M, chi); t["window (bisection)"] = time() - t0
    t0 = time(); T = trajectory_from_apocentre(M, G.anchor_state(M, G.anchor_offset(w, U), chi); n_back=n_back); t["legs + geodesic"] = time() - t0
    (T=T, M=M, w=w, t=t)
end

function part_lattice(a, e, x, n_back)
    mu, U, chi = 1e-5, 0.2, pi / 3
    t0 = time(); tb = LiveFlux(a, x); tm = time() - t0
    B = build(a, e, x, mu, U, chi; n_back=n_back, flux=tb); T = B.T
    @printf("a %.2f e %.2f x %+.2f n_back %d: LiveFlux %.2f s, %s; %d lattice nodes, %d torus averages\n", a, e, x, n_back, tm,
            join(("$k $(round(v; digits=2)) s" for (k, v) in B.t), ", "), count(!isnan, view(tb.nodes, 1, :, :)), tb.evaluations)
    y(λ) = λ >= T.λsplit ? T.forward(λ) : T.backward(λ)
    mE = mL = mK = 0.0; dmax = 0.0; n = 0
    for λ in range(T.λpast, T.λtaper; length=4000)
        r = exact_norms(tb, a, y(λ)); r === nothing && continue
        n += 1; dmax = max(dmax, r.d)
        mE = max(mE, abs(r.lattice[1] / r.N[1] - 1)); mL = max(mL, abs(r.lattice[2] / r.N[2] - 1))
        mK = max(mK, abs(r.lattice[3] - r.N[3]) / max(abs(r.N[3]), 1e-3))
    end
    @printf("   lattice against exact torus averages at %d states (d up to %.1e): N_E %.1e  N_L %.1e  k_R %.1e\n", n, dmax, mE, mL, mK)
    @printf("   t_LR %.9f phi_LR %.9f  window dE- %.9e dE+ %.9e\n", T.info["t_LR_raw"], T.info["phi_LR_raw"], B.w.dE_minus, B.w.dE_plus)
    # finer lattice: how much the trajectory depends on the lattice spacing
    T2 = itp_trajectory(a, e, x, mu, U, chi; n_back=n_back, flux=LiveFlux(a, x; hσ=0.00125, he=0.005))
    @printf("   half the lattice spacing: dt_LR %+.1e  dphi_LR %+.1e\n", T2.info["t_LR_raw"] - T.info["t_LR_raw"], T2.info["phi_LR_raw"] - T.info["phi_LR_raw"])
    # the tabulated model
    t0 = time(); grid = flux_grid(a, x; cache_dir=mktempdir()); tg = time() - t0
    Tg = itp_trajectory(a, e, x, mu, U, chi; n_back=n_back, flux=grid)
    @printf("   tabulated model (flux_grid, built in %.0f s): dt_LR %+.2e  dphi_LR %+.2e  (live - table)\n", tg,
            T.info["t_LR_raw"] - Tg.info["t_LR_raw"], T.info["phi_LR_raw"] - Tg.info["phi_LR_raw"])
end

function part_timing()
    for (k, (a, e, x)) in enumerate(((0.9, 0.85, 0.5), (0.9, 0.85, 0.5), (0.9, 0.85, 1.0), (0.7, 0.3, -0.6), (0.9, 0.85, 0.5)))
        nb = k == 5 ? 11 : 3
        t0 = time(); tb = LiveFlux(a, x); tm = time() - t0
        B = build(a, e, x, 1e-5, 0.2, pi / 3; n_back=nb, flux=tb)
        tot = tm + sum(values(B.t))
        @printf("%s a %.2f e %.2f x %+.2f n_back %2d: total %.2f s = LiveFlux %.2f + %s; %d nodes, %d torus averages\n", k == 1 ? "first call " : "           ",
                a, e, x, nb, tot, tm, join(("$k $(round(v; digits=2))" for (k, v) in B.t), " + "), count(!isnan, view(tb.nodes, 1, :, :)), tb.evaluations)
        t0 = time(); T = itp_trajectory(a, e, x, 1e-5, 0.2, pi / 3; n_back=nb); @printf("            itp_trajectory as a whole: %.2f s\n", time() - t0)
    end
end

part = ARGS[1]
part == "torus" && part_torus()
part == "timing" && part_timing()
part == "lattice" && part_lattice(parse(Float64, ARGS[2]), parse(Float64, ARGS[3]), parse(Float64, ARGS[4]), parse(Int, ARGS[5]))
