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

"dE = E - E_sep(Lz, Q) of a state, Eq. (6)."
energy_offset(M::ITPModel, E, L, Q) = E - separatrix_energy(M.a, L, Q, M.ru, E)[1]

"""
    anchor_window(M, χa; tol=1e-12) -> (Dm, dE_minus, dE_plus)

Algorithm 1 of the paper. Dm = dE_cyc is the drift of dE over one radial cycle, from the anchor with dE = 0 back to the
previous apocentre. dE_- is searched on [-Dm, 0] and dE_+ on [0, Dm]; each test integrates from the anchor until an
inner turning point (yes) or the top of the barrier (no), forward for dE_- and backward for dE_+, and the end of the
window is bracketed to `tol`. The search starts from brackets around -+Dm/2, where the ends are to a few per cent.

The search uses the time of the test, not only its outcome. An orbit launched at a distance delta from the end of the
window approaches the unstable orbit like e^(-kappa lambda), kappa = sqrt(R''(r_u)/2), and reaches its turning point
(yes) or the top of the barrier (no) after a Mino time tau = ln(1/delta)/(2 kappa) + const, with the same constant on
both sides (the saddle is symmetric). So s = +-exp(-2 kappa tau) is close to linear in dE through the end of the window,
and Brent's method on s reaches the bracket in about ten tests where bisection of the outcome takes log2(Dm/tol).
`tol` is at the noise of the tests: within ~1e-12 of the end the outcome of a test is no longer monotone in dE (the
integration tolerance, amplified by the whirl), so a tighter bracket carries no information.
"""
function anchor_window(M::ITPModel, χa; tol=1e-12)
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
    step = tol * max(1.0, abs(M.Es))
    # the window is one cycle of drift wide and nearly centred on dE = 0: its ends are within a few per cent of -+Dm/2
    _, dEm, n1 = window_end(forward, -0.54Dm, -0.46Dm, κ2, step; wide=(-Dm, 0.0))
    dEp, _, n2 = window_end(backward, 0.46Dm, 0.54Dm, κ2, step; wide=(0.0, Dm))
    (Dm=Dm, dE_minus=dEm, dE_plus=dEp, tests=n1 + n2)
end

"""
    window_end(test, x_yes, x_no, κ2, step; wide=(x_yes, x_no)) -> (x_yes, x_no, number of tests)

The point where test(x) = (sign, tau) changes sign, bracketed to `step`: Brent's method on s = sign exp(-κ2 (tau - tau_0)).
Returns the two ends of the final bracket, the last "yes" and the first "no". `x_yes`, `x_no` is the first bracket; an
end of it that fails its test is replaced by the corresponding end of `wide`.
"""
function window_end(test, x_yes, x_no, κ2, step; wide=(x_yes, x_no))
    τ0 = Ref(NaN); n = Ref(0)
    f(x) = ((σ, τ) = test(x); n[] += 1; isnan(τ0[]) && (τ0[] = τ); σ * exp(-κ2 * (τ - τ0[])))
    a, b = x_yes, x_no; fa, fb = f(a), f(b)
    fa > 0 || (a = wide[1]; fa = f(a))
    fb < 0 || (b = wide[2]; fb = f(b))
    (fa > 0 && fb < 0) || error("anchor window: the tests at the two ends of [$a, $b] do not differ")
    c, fc = a, fa; d = e = b - a
    for _ in 1:200
        if (fb > 0) == (fc > 0)
            c, fc = a, fa; d = e = b - a
        end
        if abs(fc) < abs(fb)
            a, b, c = b, c, b; fa, fb, fc = fb, fc, fb
        end
        tol1 = 2eps() * abs(b) + step / 2; xm = (c - b) / 2
        abs(xm) <= tol1 && break
        if abs(e) >= tol1 && abs(fa) > abs(fb)
            s = fb / fa
            if a == c
                p = 2xm * s; q = 1 - s
            else
                q = fa / fc; r = fb / fc
                p = s * (2xm * q * (q - r) - (b - a) * (r - 1)); q = (q - 1) * (r - 1) * (s - 1)
            end
            p > 0 ? (q = -q) : (p = -p)
            if 2p < min(3xm * q - abs(tol1 * q), abs(e * q))
                e = d; d = p / q
            else
                d = xm; e = d
            end
        else
            d = xm; e = d
        end
        a, fa = b, fb
        b += abs(d) > tol1 ? d : copysign(tol1, xm)
        fb = f(b)
    end
    fb > 0 ? (b, c, n[]) : (c, b, n[])
end

"""
    read_window(file) -> (Dm, dE_minus, dE_plus)

A window computed earlier (TOML with keys Dm, m_lo, m_hi). The bisection reproduces only to its own noise (~1e-12 of
Dm between machines); production pins the window so that one U_a is one anchor everywhere.
"""
function read_window(file)
    R = TOML.parsefile(file)
    (Dm=Float64(R["Dm"]), dE_minus=Float64(R["m_lo"]), dE_plus=Float64(R["m_hi"]))
end

"U_a -> dE_a."
anchor_offset(w, U) = w.dE_minus + U * (w.dE_plus - w.dE_minus)
