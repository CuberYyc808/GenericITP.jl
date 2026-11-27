# The tests of the window search one by one, and the law behind it: an orbit launched at a distance delta from an end of
# the window reaches its turning point (yes) or the top of the barrier (no) after tau = ln(1/delta)/(2 kappa) + const.
#   julia dev/live/window_trace.jl a e x mu chi
using GenericITP, Printf
import GenericITP as G
a, e, x, mu, chi = parse.(Float64, ARGS[1:5])
flux = G.with_unbound_e(LiveFlux(a, x), e)
Es, Ls, Qs, ps = G.separatrix_constants(flux, a, e, x); _, ru = G.separatrix_energy(a, Ls, Qs, ps / (1 + e), Es)
rLR = photon_ring_radius(a, Ls, Qs)
M = ITPModel(a, mu, flux, flux.equatorial, ru, rLR, (rLR + ru) / 2, G.horizons(a)[1], Es, Ls, Qs)
y1 = G.backward_leg(M, G.anchor_state(M, 0.0, chi), 1; dense=false).apocentres[1][2]; Dm = -G.energy_offset(M, y1[6], y1[7], y1[8])
κ2 = sqrt(2 * G.Rrr(a, Es, Ls, Qs, ru))
@printf("a %.2f e %.2f x %.2f mu %.0e: Dm %.6e, 2 kappa %.4f\n", a, e, x, mu, Dm, κ2)
function forward(dE)
    F = G.forward_leg(M, G.anchor_state(M, dE, chi); stop_at_pericentre=true, dense=false)
    (isempty(F.pericentres) ? (-1, F.sol.t[end]) : (1, F.pericentres[1]))..., length(F.sol.t)
end
function backward(dE)
    B = G.backward_leg(M, G.anchor_state(M, dE, chi), 1; stop_at_pericentre=true, dense=false)
    (isempty(B.pericentres) ? (-1, -B.sol.t[end]) : (1, -B.pericentres[1]))..., length(B.sol.t)
end
for (name, test, guess) in (("dE-", forward, -Dm / 2), ("dE+", backward, Dm / 2))
    R = Tuple{Float64,Int,Float64,Int,Float64}[]
    rec(dE) = (t0 = time(); (σ, τ, n) = test(dE); push!(R, (dE, σ, τ, n, time() - t0)); (σ, τ))
    t0 = time()
    edge = try G.window_end(rec, guess, 0.06Dm, κ2, 1e-6Dm)[1] catch err; println("$name: ", sprint(showerror, err)[1:min(end, 200)]); NaN end
    @printf("\n%s: end %.12e (%.6f of Dm), %d tests, %.2f s\n   x/Dm, offset from the end, outcome, tau, kappa2 tau + ln|offset|, ODE steps, seconds\n", name, edge, edge / Dm, length(R), time() - t0)
    for (dE, σ, τ, n, t) in R
        @printf("   %+.9f  %+.3e  %+d  %9.4f  %9.4f  %5d  %.3f\n", dE / Dm, dE - edge, σ, τ, κ2 * τ + log(abs(dE - edge)), n, t)
    end
    isnan(edge) && (edge = R[end][1])
    println("$name: a scan across the end")
    for k in -6:-0.5:-13.5, sgn in (-1, 1)
        dE = edge + sgn * 10.0^k * Dm / 4e-6
        t0 = time(); (σ, τ, n) = test(dE)
        @printf("   %+.3e  %+d  %9.4f  %9.4f  %5d  %.3f\n", dE - edge, σ, τ, κ2 * τ + log(abs(dE - edge)), n, time() - t0)
    end
    flush(stdout)
end
