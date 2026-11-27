# The anchor of the transition: the last apocentre (Sec. II C-D).
#
# Start from the separatrix orbit (a, e_s, x_s) with constants (E_s, L_s, Q_s). Keep L_s, Q_s and offset the energy by
# dE: the anchor is the apocentre (largest root of R, u_r = 0) of the geodesic (E_s + dE, L_s, Q_s), at lambda = 0, with
# polar phase chi_a. The window of offsets for which this apocentre is the LAST one is (dE_-, dE_+):
#   dE_- : below it the forward evolution turns at a pericentre before r_LR (not yet the last radial cycle);
#   dE_+ : above it the backward evolution crosses r_LR without an inner turning point (not reached by an inspiral).
# U_a = (dE_a - dE_-)/(dE_+ - dE_-) in (0, 1) labels the shape of the last radial cycle.

"Anchor state y = (r_a, 0, chi_a, 0, 0, E_s + dE, L_s, Q_s) at lambda = 0."
function anchor_state(M::ITPModel, dE, χa)
    E = M.Es + dE
    ra = maximum(real(z) for z in radial_roots_sorted(M.a, E, M.Ls, M.Qs) if abs(imag(z)) < 1e-10)
    [ra, 0.0, Float64(χa), 0.0, 0.0, E, M.Ls, M.Qs]
end

"dE = E - E_sep(Lz, Q) of a state, Eq. (10)."
energy_offset(M::ITPModel, E, L, Q) = E - separatrix_energy(M.a, L, Q, M.ru, E)[1]

"""
    anchor_window(M, χa; tol=1e-6) -> (Dm, dE_minus, dE_plus, tests)

Algorithm 1 of the paper. Dm = dE_cyc is the drift of dE over one radial cycle, from the anchor with dE = 0 back to the
previous apocentre. A test integrates from the anchor until an inner turning point (yes) or the top of the barrier (no),
forward for dE_- and backward for dE_+; an end of the window is where the outcome changes, yes below and no above. The
window is one cycle of drift wide and nearly centred on dE = 0: its ends are within a few per cent of -+Dm/2, where the
search starts. They are located to about `tol` Dm, in about six tests each (`window_end`).
"""
function anchor_window(M::ITPModel, χa; tol=1e-6)
    y1 = backward_leg(M, anchor_state(M, 0.0, χa), 1; dense=false).apocentres[1][2]
    Dm = -energy_offset(M, y1[6], y1[7], y1[8])
    κ2 = sqrt(2 * Rrr(M.a, M.Es, M.Ls, M.Qs, M.ru))                   # 2 kappa
    function forward(dE)                                               # + turns at a pericentre, - passes the barrier
        F = forward_leg(M, anchor_state(M, dE, χa); stop_at_pericentre=true, dense=false)
        isempty(F.pericentres) ? (-1, F.sol.t[end]) : (1, F.pericentres[1])
    end
    function backward(dE)                                              # + has a pericentre in its past, - comes over the barrier
        B = backward_leg(M, anchor_state(M, dE, χa), 1; stop_at_pericentre=true, dense=false)
        isempty(B.pericentres) ? (-1, -B.sol.t[end]) : (1, -B.pericentres[1])
    end
    dEm, n1 = window_end(forward, -Dm / 2, 0.06Dm, κ2, tol * Dm)
    dEp, n2 = window_end(backward, Dm / 2, 0.06Dm, κ2, tol * Dm)
    (Dm=Dm, dE_minus=dEm, dE_plus=dEp, tests=n1 + n2)
end

"""
    window_end(test, x, h, κ2, tol) -> (end of the window, number of tests)

The point near `x` where test(x) = (outcome, tau) changes from +1 (the orbit turns) below to -1 (it passes the barrier)
above. The search uses the time tau of the tests, not only their outcome.

The whirl-time law (Eq. 11). An orbit that passes the barrier a distance delta above the end approaches the unstable
orbit like e^(-kappa lambda), kappa = sqrt(R''(r_u)/2), and reaches the top of the barrier after a Mino time
tau = ln(1/delta)/(2 kappa) + const. So exp(-κ2 tau) is linear in x on the passing side. The first two passing tests,
at x + h (further up in doubling steps if that one turns) and one step above, give the zero x0 of this line; each
further test is placed ten times closer to x0 and moves x0 by ten times less than the one before. The search stops
when x0 moves by less than `tol`.

The end of the window. At x0 the orbit neither turns nor passes: it stays on the unstable orbit. That orbit drifts with
the radiation, and "turns" means r' = 0, not rest relative to the drifting barrier. For the linear motion about a
barrier that drifts at a constant rate, a turning test at a distance B below x0 has
    exp(-κ2 tau) = (sqrt(B + B_c) +- sqrt(B_c))^2
in the units where a passing test at a distance delta above x0 has exp(-κ2 tau) = delta. The sign is + when the barrier
drifts towards the incoming orbit (forward in time). An orbit that only follows the barrier has then turned: turning
points exist down to B = -B_c and the end of the window is x0 + B_c. With the sign - (backward in time) the end is x0.
One turning test, at the distance of the closest passing test, gives the sign and B_c. B_c/Dm is of the order of mu.

Within a few B_c of the end the orbit hovers on the unstable orbit, where the osculating orbit flips between bound and
plunging: the tests are slow there and their outcome is no longer monotone in x. The search stays outside this region.
A test that turns where the law says it passes is kept as a lower bound (the next test bisects); if the turning test
passes instead (the law does not hold at this scale, e.g. at very small e, or the tests are at the noise of the
integration), the end is bracketed by the outcome alone (`bisect_outcome`).
"""
function window_end(test, x, h, κ2, tol)
    n = Ref(0); f(x) = (n[] += 1; test(x))
    law(xa, τa, xb, τb) = (ρ = exp(-κ2 * (τb - τa)); xb - (xa - xb) * ρ / (1 - ρ))   # zero of the line through two tests
    lo = -Inf; τlo = NaN                                               # the highest test that turns
    xb = x + h; σ, τb = f(xb)
    while σ > 0                                                        # up to the first test that passes, in growing steps
        lo, τlo = xb, τb; h *= 2; xb += h; σ, τb = f(xb)
    end
    xa = xb + h; τa = f(xa)[2]                                         # xa > xb: the two closest tests that pass
    x0 = law(xa, τa, xb, τb)
    while xb - lo > tol
        xc = x0 + (xb - x0) / 10                                       # ten times closer to the zero
        if !(lo < xc < xb)
            isfinite(lo) || return (bisect_outcome(f, lo, xb, tol), n[])
            xc = (lo + xb) / 2
        end
        σ, τc = f(xc)
        if σ > 0
            lo, τlo = xc, τc
            continue
        end
        xa, τa, xb, τb = xb, τb, xc, τc
        x1 = law(xa, τa, xb, τb); moved = abs(x1 - x0); x0 = x1
        moved <= 10tol || continue
        Δ = xb - x0                                                    # x0 is known to tol: one turning test within Δ
        if lo < x0 - Δ
            xm = x0 - Δ; σ, τm = f(xm)
            σ > 0 || return (bisect_outcome(f, lo, xm, tol), n[])
            lo, τlo = xm, τm
        end
        B = x0 - lo; A = Δ * exp(-κ2 * (τlo - τb))                     # true and apparent distance of the turning test
        return (A > B ? x0 + (A - B)^2 / 4A : x0, n[])
    end
    ((lo + xb) / 2, n[])
end

"The change of the outcome of f between lo (turns; -Inf: not known yet) and hi (passes), bracketed to tol."
function bisect_outcome(f, lo, hi, tol)
    d = tol
    while !isfinite(lo)                                                # down from hi in steps growing tenfold
        d *= 10; x = hi - d
        f(x)[1] > 0 ? (lo = x) : (hi = x)
    end
    while hi - lo > tol
        x = (lo + hi) / 2
        f(x)[1] > 0 ? (lo = x) : (hi = x)
    end
    (lo + hi) / 2
end

"""
    read_window(file) -> (Dm, dE_minus, dE_plus)

A window computed earlier (TOML with keys Dm, m_lo, m_hi). A bisection of the outcome reproduces only to its own noise
(~1e-11 between machines); production pins the window so that one U_a is one anchor everywhere.
"""
function read_window(file)
    R = TOML.parsefile(file)
    (Dm=Float64(R["Dm"]), dE_minus=Float64(R["m_lo"]), dE_plus=Float64(R["m_hi"]))
end

"U_a -> dE_a."
anchor_offset(w, U) = w.dE_minus + U * (w.dE_plus - w.dE_minus)
