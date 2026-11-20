# Without the radial force (k_R = 0), how far is the torus-averaged Lz' from the mass shell, -(R_E E' + R_Q Q')/R_L,
# from the table flux F_L?  julia --project=<Fig. 1 env> dev/lflux_mismatch.jl <outdir>
using GenericITP, Printf
import GenericITP as G
out = ARGS[1]; a = 0.9; mu = 1e-5
function mismatch(tb, p, e, x; n1=2048, n2=64)
    E, L, Q = G.constants_pex(a, p, e, x); o = G.osculating_orbit(a, E, L, Q); r3, r4 = o.r3, o.r4; p, e = o.p, o.e
    A, bzp, bzm = G.polar_amplitude(a, E, L, Q); eq = abs(x) == 1
    FE, FL, FQ = fluxes(tb, G.separatrix_distance(tb, o)); rE, rL, rQ = -mu * FE, -mu * FL, -mu * FQ
    NE, NL, _ = norms(tb, G.separatrix_distance(tb, o), o, A, L)
    sw = 0.0; sp = 0.0
    for i in 1:n1, χ in (eq ? (0.0,) : [2pi * (j - 0.5) / n2 for j in 1:n2])
        ψ = 2pi * (i - 0.5) / n1; r = p / (1 + e * cos(ψ))
        ψd = sqrt(max((1 - E^2) * (r - r3) * (r - r4), 0.0)) * (1 + e * cos(ψ)) / sqrt(1 - e^2); ur = p * e * sin(ψ) / (1 + e * cos(ψ))^2 * ψd
        z = A * sin(χ); χd = eq ? 1.0 : sqrt(max(bzp - bzm * sin(χ)^2, 0.0)); uth = eq ? 0.0 : -A * cos(χ) * χd / sqrt(1 - z^2)
        Tt, Tp = G.dt_dphi(a, E, L, Q, r, 1 - z^2); sE, sL = G.loss_profiles(r, ur, acos(z), uth, Tt, Tp)
        RE, RL, RQ = G.RC(a, E, L, Q, r); w = 1 / (ψd * χd)
        dE = Tt * rE * sE / NE; dQ = eq ? 0.0 : Tt * rQ * sL / NL
        sw += w * Tt; sp += w * (-(RE * dE + RQ * dQ) / RL)
    end
    sp / (rL * sw) - 1
end
for x in (1.0, 0.5), es in (0.03, 0.05, 0.1)
    tb = FluxTable(joinpath(out, "small_e", @sprintf("tables_a0.9_e%.0e_x%.2f.toml", es, x)))
    for d in (0.01, 0.03, 0.1)
        @printf("x %.1f e %.2f d %.2f: <Lz'>_shell / F_L - 1 = %+.3e\n", x, es, d, mismatch(tb, G.KG.kerr_geo_separatrix(a, es, x) + d, es, x))
    end
end
