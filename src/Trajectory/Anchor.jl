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
    anchor_window(M, χa; tol=1e-15) -> (Dm, dE_minus, dE_plus)

Algorithm 1 of the paper. Dm = dE_cyc is the drift of dE over one radial cycle, from the anchor with dE = 0 back to the
previous apocentre. dE_- is bisected on [-Dm, 0] and dE_+ on [0, Dm]; each test integrates from the anchor until an
inner turning point (yes) or r_LR (no), forward for dE_- and backward for dE_+.
"""
function anchor_window(M::ITPModel, χa; tol=1e-15)
    y1 = backward_leg(M, anchor_state(M, 0.0, χa), 1; dense=false).apocentres[1][2]
    Dm = -energy_offset(M, y1[6], y1[7], y1[8])
    returns(dE) = !isempty(forward_leg(M, anchor_state(M, dE, χa); stop_at_pericentre=true, dense=false).pericentres)
    has_past(dE) = !isempty(backward_leg(M, anchor_state(M, dE, χa), 1; stop_at_pericentre=true, dense=false).pericentres)
    step = tol * max(1.0, abs(M.Es))
    lo, hi = -Dm, 0.0
    while hi - lo > step
        mid = (lo + hi) / 2; returns(mid) ? (lo = mid) : (hi = mid)
    end
    dEm = hi
    lo, hi = 0.0, Dm
    while hi - lo > step
        mid = (lo + hi) / 2; has_past(mid) ? (lo = mid) : (hi = mid)
    end
    (Dm=Dm, dE_minus=dEm, dE_plus=lo)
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
