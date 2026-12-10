# The radiation profile, Eqs. (12)-(22): a geodesic in Mino time driven by the orbit-averaged fluxes, distributed over
# the orbit by the Peters-Mathews loss profiles and constrained to stay on the mass shell.
#
# State y = (r, u_r, chi, t, phi, E, Lz, Q), u_r = dr/dlambda, cos(theta) = sqrt(z_-) sin(chi):
#   u_r' = R_r/2 + g,  chi' = sqrt(beta z_+ - beta z_- sin^2 chi),  t' = T_t,  phi' = T_phi,
#   E'   = -mu F_E sigma T_t s_E / N_E                          (Eq. 17)
#   Q'   = -mu F_Q sigma T_t s_L / N_L                          (Eq. 18, zero for equatorial orbits)
#   g    = k_R E' u_r                                           (radial force, Eq. 13)
#   Lz'  = (2 u_r g - R_E E' - R_Q Q') / R_L                    (mass shell u_r^2 = R kept exactly, Eq. 21)
# sigma(r) switches the force off between r_f = (r_u + r_LR)/2 and the light ring r_LR; inside r_LR the equations are
# the geodesic equations.

"Peters-Mathews instantaneous loss profiles (s_E, s_L), Eqs. (19)-(20), from the Mino-time state."
function loss_profiles(r, ur, th, uth, Tt, Tphi)
    rd = ur / Tt; thd = uth / Tt; phd = Tphi / Tt
    v2 = rd^2 + r^2 * thd^2 + r^2 * sin(th)^2 * phd^2
    ((12v2 - 11rd^2) / r^4, (2v2 - 3rd^2 + 2 / r) / r^3)
end

"Parameters of the forced geodesic: spin, mass ratio, tables, separatrix constants and the turn-off radii."
struct ITPModel{T}
    a::Float64
    mu::Float64
    tb::T                                  # LiveFlux (default), FluxTable (one separatrix point) or FluxTable2D (a grid in e)
    equatorial::Bool
    ru::Float64; rLR::Float64; rf::Float64; rH::Float64
    Es::Float64; Ls::Float64; Qs::Float64
end

# The tables depend on the osculating orbit through (d, e) only; LiveFlux also takes its inclination (A = sqrt(z_-), Lz)
# and, close to the separatrix, the constants themselves.
separatrix_distance(tb, o, A, E, L, Q) = separatrix_distance(tb, o)
fluxes(tb, d, o, A, L) = fluxes(tb, d, o)

function rhs!(du, y, M::ITPModel, λ)
    a = M.a; r, ur, χ, E, L, Q = y[1], y[2], y[3], y[6], y[7], y[8]
    A, bzp, bzm = polar_amplitude(a, E, L, Q); sχ = sin(χ); z = A * sχ; s2 = 1 - z^2
    χd = sqrt(max(bzp - bzm * sχ^2, 0.0))
    Tt, Tp = dt_dphi(a, E, L, Q, r, s2)
    du[1] = ur; du[3] = χd; du[4] = Tt; du[5] = Tp
    σ = smoothstep((r - M.rLR) / (M.rf - M.rLR))
    if σ == 0.0
        du[2] = Rr(a, E, L, Q, r) / 2; du[6] = 0.0; du[7] = 0.0; du[8] = 0.0
        return nothing
    end
    th = acos(z); uth = A == 0 ? 0.0 : -A * cos(χ) * χd / sin(th)
    sE, sL = loss_profiles(r, ur, th, uth, Tt, Tp)
    o = osculating_orbit(a, E, L, Q); d = separatrix_distance(M.tb, o, A, E, L, Q)
    FE, _, FQ = fluxes(M.tb, d, o, A, L)
    NE, NL, kR = norms(M.tb, d, o, A, L)
    rE = -M.mu * FE; rQ = -M.mu * FQ
    dE = Tt * rE * sE / NE * σ
    dQ = M.equatorial ? 0.0 : Tt * rQ * sL / NL * σ
    g = kR * rE * ur * Tt * sE / NE * σ
    RE, RL, RQ = RC(a, E, L, Q, r)
    du[2] = Rr(a, E, L, Q, r) / 2 + g; du[6] = dE; du[7] = (2ur * g - RE * dE - RQ * dQ) / RL; du[8] = dQ
    nothing
end

# Integrator tolerances of every trajectory leg (fixed, not a keyword). Do not tighten them in Float64: below reltol ~1e-14
# the error estimate of Vern9 sits at round-off and its step control collapses (a research driver at 1e-15 took 2e3 -> 2e5
# steps for the prograde ISCO of a = 0.9 and ran out of memory with the dense output); 100x tighter moves the a = 0.9 ISCO
# tail amplitude by <= 8e-5. More accuracy needs a wider float type (Double64), not a smaller reltol. The circular history is
# integrated in deviation variables (Circular.jl), where 1e-13 already gives a rounding floor of ~1e-10 M in t_LR.
# maxiters: a leg of a trajectory takes ~1e3-1e4 steps (12000 for a backward history of 9 cycles at e = 0.05); 1e6 dense Vern9
# steps hold ~1 GB, so a leg that needs more hovers on the unstable orbit and is stopped with an error (_check_leg)
const SOLVER = (reltol=1e-13, abstol=1e-14, maxiters=10^6)
# A test of the anchor window search (stop_at_pericentre) takes ~1e3 steps (1e4 at mu = 1e-3, 1e5 at e = 0.6, mu = 1e-2). More than WINDOW_MAXITERS
# means that it hovers on the unstable orbit and chatters between bound and plunging (the hover region, B_c/Dm ~ mu, is no
# longer small: mu too large), where the search would run for hours.
const WINDOW_MAXITERS = 10^6
function _check_leg(sol, M)
    sol.retcode == DE.ReturnCode.MaxIters && error("trajectory leg: more than $(SOLVER.maxiters) steps without reaching r_LR or the end of the history: the orbit hovers on the unstable orbit (mu = $(hasproperty(M, :mu) ? M.mu : "?")); the anchor window is not reliable here. Reduce mu, or this corner of (a, e, x) is not covered.")
    sol
end
function _check_window_test(sol, M)
    sol.retcode == DE.ReturnCode.MaxIters && error("anchor window search: a test hovers on the unstable orbit for more than $WINDOW_MAXITERS steps without turning or passing the barrier. At mu = $(M.mu) the hover region of the window search is no longer small: reduce mu.")
    sol
end

_cb(f, up, down) = DE.ContinuousCallback(f, up, down)

"""
    forward_leg(M, y0; stop_at_pericentre=false)

Integrate from the anchor towards the plunge. Records pericentres (u_r: - to +, R_r > 0) and the start of the turn-off
r_f; stops at the light ring. With stop_at_pericentre (window search) it stops at the first pericentre or when it passes
the top of the barrier (the minimum of R: R_r = 0 with R_rr > 0), `barrier`, whichever comes first.
"""
function forward_leg(M::ITPModel, y0; stop_at_pericentre=false, dense=true)
    pericentres = Float64[]; apocentres = Float64[]; λtaper = Ref(NaN); λbarrier = Ref(NaN)
    function pericentre!(i)
        if i.t > 1e-6 && Rr(M.a, i.u[6], i.u[7], i.u[8], i.u[1]) > 0
            push!(pericentres, i.t)
            stop_at_pericentre && DE.terminate!(i)
        end
    end
    apocentre!(i) = i.t > 1e-6 && push!(apocentres, i.t)
    barrier!(i) = _barrier!(i, M, λbarrier)
    callbacks = DE.CallbackSet(_cb((u, t, i) -> u[2], pericentre!, apocentre!),
                               _cb((u, t, i) -> u[1] - M.rLR, nothing, DE.terminate!),
                               _cb((u, t, i) -> u[1] - M.rf, nothing, i -> (λtaper[] = i.t)))
    stop_at_pericentre && (callbacks = DE.CallbackSet(callbacks, _cb((u, t, i) -> Rr(M.a, u[6], u[7], u[8], u[1]), barrier!, barrier!)))
    sol = DE.solve(DE.ODEProblem(rhs!, copy(y0), (0.0, 20000.0), M), DE.Vern9(); SOLVER..., callback=callbacks, dense=dense,
                   maxiters=stop_at_pericentre ? WINDOW_MAXITERS : SOLVER.maxiters)
    stop_at_pericentre ? _check_window_test(sol, M) : _check_leg(sol, M)
    (sol=sol, pericentres=pericentres, apocentres=apocentres, λtaper=λtaper[], λLR=sol.t[end], yLR=sol.u[end], barrier=λbarrier[])
end

# the top of the barrier, where the radial motion is slowest: R_r = 0 at the minimum of R (R_rr > 0)
function _barrier!(i, M::ITPModel, λbarrier)
    if abs(i.t) > 1e-6 && Rrr(M.a, i.u[6], i.u[7], i.u[8], i.u[1]) > 0
        λbarrier[] = i.t; DE.terminate!(i)
    end
    nothing
end

"""
    backward_leg(M, y0, n_apo; stop_at_pericentre=false)

Integrate from the anchor back into the inspiral through n_apo earlier apocentres (u_r = 0 with R_r < 0). With
stop_at_pericentre (window search) it stops at the previous pericentre or at the top of the barrier (`barrier`),
whichever comes first.
"""
function backward_leg(M::ITPModel, y0, n_apo; stop_at_pericentre=false, dense=true)
    apocentres = Tuple{Float64,Vector{Float64}}[]; pericentres = Float64[]; λbarrier = Ref(NaN)
    function turn!(i)
        abs(i.t) <= 1e-6 && return nothing              # the anchor itself
        if Rr(M.a, i.u[6], i.u[7], i.u[8], i.u[1]) < 0
            push!(apocentres, (i.t, copy(i.u)))
            length(apocentres) >= n_apo && DE.terminate!(i)
        else
            push!(pericentres, i.t)
            stop_at_pericentre && DE.terminate!(i)
        end
        nothing
    end
    barrier!(i) = _barrier!(i, M, λbarrier)
    turns = _cb((u, t, i) -> u[2], turn!, turn!)
    callbacks = stop_at_pericentre ? DE.CallbackSet(turns, _cb((u, t, i) -> u[1] - M.rLR, DE.terminate!, DE.terminate!),
                                                    _cb((u, t, i) -> Rr(M.a, u[6], u[7], u[8], u[1]), barrier!, barrier!)) :
                                     DE.CallbackSet(turns)
    sol = DE.solve(DE.ODEProblem(rhs!, copy(y0), (0.0, -20000.0), M), DE.Vern9(); SOLVER..., callback=callbacks, dense=dense,
                   maxiters=stop_at_pericentre ? WINDOW_MAXITERS : SOLVER.maxiters)
    stop_at_pericentre ? _check_window_test(sol, M) : _check_leg(sol, M)
    (sol=sol, apocentres=apocentres, pericentres=pericentres, barrier=λbarrier[])
end
