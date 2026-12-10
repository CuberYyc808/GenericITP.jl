# e = 0: transition from the ISSO (ISCO for x = +-1). There is no radial phase and no anchor window; the trajectory is
# fixed by the quasi-circular adiabatic branch it starts on (Ori-Thorne, Apte-Hughes).
#
#   E' = mu kE sigma(r),  Q' = mu kQ sigma(r),  Lz' = -(R_E E' + R_Q Q')/R_L (mass shell),  u_r' = R_r/2,
# kappa = (kE, kL, kQ) the GSN fluxes at the ISSO in Mino time (kQ from circularity), sigma the turn-off between
# r_f = (r_I + r_LR)/2 and r_LR. Start at Ori-Thorne time L0 on the adiabatic branch, put on the mass shell; the
# reference point is the last downward crossing of r_I, where the polar phase is chi_a.

struct ISSOData
    a::Float64; x::Float64; rI::Float64; E::Float64; L::Float64; Q::Float64; Gamma::Float64
    Edot::Float64; Ldot::Float64; Qdot::Float64
    kE::Float64; kL::Float64; kQ::Float64; A::Float64; B::Float64
    flux_modes::Int; flux_seconds::Float64
end

"""
    isso_data(a, x; flux_tol=1e-8, lmax=:auto)

ISSO constants and GSN fluxes (a minute of GSN time; see `isso_data_cached`). `lmax = :auto` lets GSN choose the cap of
the l sum and raise it while modes above the tolerance remain (a fixed lmax = 30, the earlier default, truncates the sum
for the prograde ISCO of a = 0.9, where the orbit is fast).
"""
function isso_data(a, x; flux_tol=1e-8, lmax=:auto)
    rI = KG.kerr_geo_isso(a, x); c = KG.kerr_geo_constants_of_motion(a, rI, 0.0, x); E, L, Q = c["E"], c["Lz"], c["Q"]
    t0 = time(); F = GSN.Teukolsky_pointparticle_flux(a, rI, 0.0, x; tol=flux_tol, lmax=lmax); tf = time() - t0
    Ed = F.infinity_energy_flux + F.horizon_energy_flux; Ld = F.infinity_angular_momentum_flux + F.horizon_angular_momentum_flux
    Qd = F.infinity_carter_constant_flux + F.horizon_carter_constant_flux
    Γ = KG.kerr_geo_frequencies(a, rI, 0.0, x; Time="Mino")["ϒt"]
    RE, RL, RQ = RC(a, E, L, Q, rI)
    kE = -Γ * Ed; kL = -Γ * Ld; kQ = -(RE * kE + RL * kL) / RQ
    g = RrC(a, E, L, Q, rI)
    A = -(24(E^2 - 1) * rI + 12) / 4; B = -(g[1] * kE + g[2] * kL + g[3] * kQ) / 2
    ISSOData(a, x, rI, E, L, Q, Γ, Ed, Ld, Qd, kE, kL, kQ, A, B, Int(F.total_modes), tf)
end

default_cache_dir() = get(ENV, "GENERICITP_CACHE", get(ENV, "GENERICPLUNGE_CACHE",
    joinpath(first(DEPOT_PATH), "scratchspaces", "e95f11ac-c991-4818-89b7-1e4f705f48c4", "isso")))

"`isso_data` cached as TOML in `cache_dir` (the file names of GenericPlunge.jl for a fixed lmax, so existing caches are reused)."
function isso_data_cached(a, x; cache_dir=default_cache_dir(), flux_tol=1e-8, lmax=:auto)
    f = joinpath(cache_dir, @sprintf("isso_a%.6f_x%+.6f_tol%.0e_l%s.toml", a, x, flux_tol, lmax === :auto ? "auto" : string(lmax)))
    if isfile(f)
        d = TOML.parsefile(f)
        return ISSOData((d[string(k)] for k in fieldnames(ISSOData))...)
    end
    I = isso_data(a, x; flux_tol=flux_tol, lmax=lmax)
    mkpath(cache_dir)
    open(io -> TOML.print(io, Dict(string(k) => getfield(I, k) for k in fieldnames(ISSOData))), f, "w")
    I
end

"Ori-Thorne scales of radius and Mino time."
ot_scales(I::ISSOData, μ) = (sx=μ^(2 / 5) * I.B^(2 / 5) * I.A^(-3 / 5), sl=μ^(-1 / 5) * (I.A * I.B)^(-1 / 5))

"Adiabatic branch of X'' = -X^2 - L (Apte & Hughes Eq. 3.21) for L << 0."
function ot_series(L)
    s = -L
    (sqrt(s) + 1 / (8s^2) - 49 / (128 * s^4.5) + 1225 / (256 * s^7),
     -1 / (2sqrt(s)) + 1 / (4s^3) - 9 * 49 / (256 * s^5.5) + 7 * 1225 / (256 * s^8))
end

struct CircularModel
    a::Float64; mu::Float64; equatorial::Bool
    kE::Float64; kL::Float64; kQ::Float64
    rI::Float64; rLR::Float64; rf::Float64; rH::Float64
end

function constant_rates(M::CircularModel, r, E, L, Q)
    σ = smoothstep((r - M.rLR) / (M.rf - M.rLR))
    σ == 0.0 && return (0.0, 0.0, 0.0)
    dE = M.mu * M.kE * σ; dQ = M.equatorial ? 0.0 : M.mu * M.kQ * σ
    RE, RL, RQ = RC(M.a, E, L, Q, r)
    (dE, -(RE * dE + RQ * dQ) / RL, dQ)
end

function rhs!(du, y, M::CircularModel, λ)
    a = M.a; r, ur, χ, E, L, Q = y[1], y[2], y[3], y[6], y[7], y[8]
    A, bzp, bzm = polar_amplitude(a, E, L, Q); sχ = sin(χ)
    Tt, Tp = dt_dphi(a, E, L, Q, r, 1 - (A * sχ)^2)
    dE, dL, dQ = constant_rates(M, r, E, L, Q)
    du[1] = ur; du[2] = Rr(a, E, L, Q, r) / 2; du[3] = sqrt(max(bzp - bzm * sχ^2, 0.0)); du[4] = Tt; du[5] = Tp
    du[6] = dE; du[7] = dL; du[8] = dQ
    nothing
end

# The history in deviation variables: the integrator carries (E, Lz, Q) - (E_I, Lz_I, Q_I), and u_r' = R_r/2 is evaluated as
# the Taylor series of R_r(r; E_I, Lz_I, Q_I) about r_I (exact: R_r is a cubic; its first two coefficients vanish at the
# ISSO and are taken in BigFloat) plus the exact differences in (E, Lz, Q). In absolute variables R_r is a cancellation of
# O(r^3) terms, and the rounding of E and Lz (1e-16 of ~1) times dR_r/dE ~ 1e3-5e3 is a noise of 1e-15-1e-13 in u_r' that
# sets the step size of the integrator (6e4 steps per run for the retrograde ISCO of a = 0.9, 2e3 for the prograde one).
# The equations are the same; only the rounding changes, and it becomes far smaller.
struct CircularDeviation
    M::CircularModel
    C0::NTuple{3,Float64}                       # (E_I, Lz_I, Q_I)
    c::NTuple{4,Float64}                        # R_r(r_I + s; C0) = c1 + s (c2 + s (c3 + s c4))
end
function CircularDeviation(M::CircularModel, I::ISSOData)
    a = M.a; E, L, Q, r = I.E, I.L, M.equatorial ? 0.0 : I.Q, I.rI
    c1 = Float64(Rr(big(a), big(E), big(L), big(Q), big(r))); c2 = Float64(Rrr(big(a), big(E), big(L), big(Q), big(r)))
    CircularDeviation(M, (E, L, Q), (c1, c2, 12(E^2 - 1) * r + 6, 4(E^2 - 1)))
end

"R_r at r for the constants C0 + (e, l, q)."
function _Rr_dev(D::CircularDeviation, r, e, l, q)
    a = D.M.a; E, L, _ = D.C0; c1, c2, c3, c4 = D.c; s = r - D.M.rI
    p = e * (2E + e); B0 = L - a * E; b = l - a * e
    (c1 + s * (c2 + s * (c3 + s * c4))) + 4p * r^3 + 2(a^2 * p - l * (2L + l) - q) * r + 2(b * (2B0 + b) + q)
end

function rhs!(du, y, D::CircularDeviation, λ)
    M = D.M; a = M.a; r, ur, χ = y[1], y[2], y[3]
    E = D.C0[1] + y[6]; L = D.C0[2] + y[7]; Q = D.C0[3] + y[8]
    A, bzp, bzm = polar_amplitude(a, E, L, Q); sχ = sin(χ)
    Tt, Tp = dt_dphi(a, E, L, Q, r, 1 - (A * sχ)^2)
    dE, dL, dQ = constant_rates(M, r, E, L, Q)
    du[1] = ur; du[2] = _Rr_dev(D, r, y[6], y[7], y[8]) / 2; du[3] = sqrt(max(bzp - bzm * sχ^2, 0.0)); du[4] = Tt; du[5] = Tp
    du[6] = dE; du[7] = dL; du[8] = dQ
    nothing
end

"A dense solution in deviation variables, called like the solution in absolute ones."
struct ShiftedSolution{S}
    sol::S
    C0::NTuple{3,Float64}
end
(S::ShiftedSolution)(λ) = (y = S.sol(λ); y[6] += S.C0[1]; y[7] += S.C0[2]; y[8] += S.C0[3]; y)

"Start on the adiabatic branch at Ori-Thorne time L0, on the mass shell: R = u_r^2 and R_r = 0 at fixed (E0, Q0)."
function circular_start(I::ISSOData, M::CircularModel; L0=-60.0)
    a = M.a; μ = M.mu; sc = ot_scales(I, μ); λ0 = sc.sl * L0; X0, _ = ot_series(L0)
    E0 = I.E + μ * I.kE * λ0; L = I.L + μ * I.kL * λ0; Q0 = M.equatorial ? 0.0 : I.Q + μ * I.kQ * λ0
    r0 = I.rI + sc.sx * X0
    for _ in 1:100                                  # circular radius of the Ori-Thorne constants
        dr = Rr(a, E0, L, Q0, r0) / Rrr(a, E0, L, Q0, r0); r0 -= dr; abs(dr) < 1e-15 * r0 && break
    end
    ur = 0.0
    for _ in 1:20                                   # (r, Lz) from R = u_r^2, R_r = 0; u_r the adiabatic drift velocity
        g = RrC(a, E0, L, Q0, r0); dE, dL, dQ = constant_rates(M, r0, E0, L, Q0)
        urn = -(g[1] * dE + g[2] * dL + g[3] * dQ) / Rrr(a, E0, L, Q0, r0)
        for _ in 1:60
            F1 = Rpot(a, E0, L, Q0, r0) - urn^2; F2 = Rr(a, E0, L, Q0, r0)
            J11 = F2; J12 = RC(a, E0, L, Q0, r0)[2]; J21 = Rrr(a, E0, L, Q0, r0); J22 = RrC(a, E0, L, Q0, r0)[2]
            det = J11 * J22 - J12 * J21
            d1 = (-F1 * J22 + J12 * F2) / det; d2 = (-J11 * F2 + J21 * F1) / det
            r0 += d1; L += d2
            (abs(d1) < 1e-15 * r0 && abs(d2) < 1e-16 * abs(L)) && break
        end
        done = abs(urn - ur) < 1e-18; ur = urn; done && break
    end
    (λ0=λ0, y0=[r0, ur, 0.0, 0.0, 0.0, E0, L, Q0])
end

"""
    add_epicycle!(y, M, A, phase)

Small eccentricity on the adiabatic branch: r -> r + A cos(phase), u_r -> u_r - A w sin(phase), with w = sqrt(-R_rr/2)
the epicyclic frequency in Mino time, and Lz re-solved from the mass shell R(r) = u_r^2 at fixed (E, Q). A = e r to
first order in e.
"""
function add_epicycle!(y, M::CircularModel, A, phase)
    a = M.a; r, ur, E, L, Q = y[1], y[2], y[6], y[7], y[8]
    w = sqrt(-Rrr(a, E, L, Q, r) / 2)
    r += A * cos(phase); ur -= A * w * sin(phase)
    for _ in 1:50
        dL = (Rpot(a, E, L, Q, r) - ur^2) / RC(a, E, L, Q, r)[2]; L -= dL
        abs(dL) < 1e-16 * abs(L) && break
    end
    y[1] = r; y[2] = ur; y[7] = L
    y
end

# M: a CircularDeviation (the constant-rate model; the state carries deviations from its C0) or an ITPModel (absolute)
function circular_run(M, λ0, y0, rI)
    C0 = M isa CircularDeviation ? M.C0 : (0.0, 0.0, 0.0); P = M isa CircularDeviation ? M.M : M
    crossings = Float64[]; apocentres = Float64[]; λtaper = Ref(NaN)
    apocentre!(i) = Rr(P.a, i.u[6] + C0[1], i.u[7] + C0[2], i.u[8] + C0[3], i.u[1]) < 0 && push!(apocentres, i.t)
    callbacks = DE.CallbackSet(_cb((u, t, i) -> u[1] - P.rLR, nothing, DE.terminate!),
                               _cb((u, t, i) -> u[1] - rI, nothing, i -> push!(crossings, i.t)),
                               _cb((u, t, i) -> u[1] - P.rf, nothing, i -> (λtaper[] = i.t)),
                               _cb((u, t, i) -> u[2], nothing, apocentre!))
    z0 = copy(y0); z0[6] -= C0[1]; z0[7] -= C0[2]; z0[8] -= C0[3]
    sol = DE.solve(DE.ODEProblem(rhs!, z0, (λ0, λ0 + 100abs(λ0)), M), DE.Vern9(); SOLVER..., callback=callbacks, dense=true)
    _check_leg(sol, M)
    yL = sol.u[end] .+ [0, 0, 0, 0, 0, C0[1], C0[2], C0[3]]
    (sol=M isa CircularDeviation ? ShiftedSolution(sol, C0) : sol, crossings=crossings, apocentres=apocentres, λtaper=λtaper[],
     λL=sol.t[end], yL=yL)
end

"Osculating eccentricity of the constants at Mino time λ (0 if the osculating orbit is not bound)."
function osculating_e(M, R, λ)
    y = R.sol(λ); o = osculating_orbit(M.a, y[6], y[7], y[8])
    o === nothing ? 0.0 : o.e
end

"Osculating eccentricity at the last apocentre before the turn-off (0 if there is none: the inward drift is faster than
the epicycle, e p < ~ s_x)."
function last_apocentre_e(M, R)
    A = filter(<(R.λtaper), R.apocentres)
    isempty(A) ? 0.0 : osculating_e(M, R, A[end])
end

"""
    isso_trajectory(a, x, mu, chi_a; e=0, phase=0, isso=isso_data_cached(a, x), L0=-60)

Transition from the ISSO of inclination x (ISCO for x = +-1). The reference point lambda_ref is the last downward
crossing of r_I, with polar phase chi_a there. The history starts at Ori-Thorne time L0.

Small eccentricity (the regular small-e branch): the same equations, with an epicycle of amplitude e r and radial phase
`phase` added to the start state (e is the eccentricity at the start of the history, Ori-Thorne time L0; the osculating
eccentricity of the constants is not used because the quasi-circular inspiral itself has an osculating e ~ 1e-4 from its
radial drift). The trajectory depends smoothly on e and is the circular one at e = 0. The natural small parameter is
e p / s_x, s_x ~ mu^(2/5) the Ori-Thorne width: below it the inward drift is faster than the epicycle and there are no
radial turning points near the plunge. `info["e_last_apocentre"]` is the eccentricity at the last apocentre when there
is one (the definition of e on the eccentric branch).

With `flux = LiveFlux(a, x)` the equations are those of the eccentric branch, with the same table fluxes F(d, e), loss
profiles and norms, so that the two branches share their flux model; without it (the default, used by the Letters) the
rates are the constant ISSO fluxes (Ori-Thorne).
"""
function isso_trajectory(a, x, mu, chi_a; e=0.0, phase=0.0, isso::ISSOData=isso_data_cached(a, x), L0=-60.0, flux=nothing)
    0 <= a < 1 || throw(ArgumentError("a = $a: the spin must satisfy 0 <= a < 1 (x < 0 for retrograde orbits)"))
    -1 <= x <= 1 || throw(ArgumentError("x = $x: the inclination x = cos(iota) must satisfy -1 <= x <= 1"))
    mu > 0 || throw(ArgumentError("mu = $mu: the mass ratio must be positive"))
    e >= 0 || throw(ArgumentError("e = $e: the eccentricity of the start state must be >= 0"))
    I = isso; eq = abs(x) == 1
    rLR = photon_ring_radius(a, I.L, I.Q)
    C = CircularModel(a, Float64(mu), eq, I.kE, I.kL, I.kQ, I.rI, rLR, (I.rI + rLR) / 2, horizons(a)[1])
    # with a table: the forced geodesic of the eccentric branch (fluxes F(d), loss profiles, norms; the table has k_R = 0)
    flux isa Union{FluxTable2D,LiveFlux} && (flux = with_unbound_e(flux, e))
    M = flux === nothing ? C : ITPModel(a, Float64(mu), flux, eq, I.rI, rLR, (I.rI + rLR) / 2, horizons(a)[1], I.E, I.L, I.Q)
    st = circular_start(I, C; L0=L0); y0 = copy(st.y0)
    A = e * st.y0[1]                                # epicycle amplitude: eccentricity e of the start state
    e > 0 && (y0 = add_epicycle!(y0, C, A, phase))
    Mrun = flux === nothing ? CircularDeviation(C, I) : M
    R = circular_run(Mrun, st.λ0, y0, I.rI)
    isempty(R.crossings) && error("the run from the ISSO start (Ori-Thorne time L0 = $L0) never crosses r_I = $(round(I.rI; digits=4)) inwards: at mu = $mu the start lies outside the Ori-Thorne transition expansion. Try a smaller |L0| or a smaller mu.")
    # chi_0 such that chi = chi_a at the reference point. r(lambda) and the constants do not depend on chi, which follows
    # chi' = sqrt(bzp) sqrt(1 - k2 sin^2 chi), k2 = bzm / bzp ~ 1e-2. Its uniform phase psi = chi - k2 sin(2 chi) / 8 (first order
    # in k2) advances by an amount that does not depend on chi_0, so chi_0 is corrected by a shift of psi_0: the error shrinks by
    # ~1e-5 per run (3-4 runs to 1e-10; a shift of chi itself gains only a factor ~k2 / 2 per run, 5-7 runs to 1e-9). The early
    # waveform of an inclined ISSO moves by ~10 times the error of chi_0; below ~3e-11 the map chi_0 -> chi_I carries the
    # noise of the integration, so 1e-10 is as far as the iteration can go.
    k2(y) = (pa = polar_amplitude(a, y[6], y[7], y[8]); pa[3] / pa[2])
    upsi(χ, m) = χ - m * sin(2χ) / 8
    for _ in 1:6
        yI = R.sol(R.crossings[end]); mI = k2(yI)
        d = mod(upsi(yI[3], mI) - upsi(chi_a, mI) + pi, 2pi) - pi
        abs(d) < 1e-10 && break
        m0 = k2(y0); ψ0 = upsi(y0[3], m0) - d; χ0 = ψ0
        for _ in 1:8; χ0 = ψ0 + m0 * sin(2χ0) / 8; end        # psi -> chi (a contraction by k2 / 4)
        y0[3] = χ0; R = circular_run(Mrun, st.λ0, y0, I.rI)
    end
    λI = R.crossings[end]; yL = R.yL; λL = R.λL
    H = handover(a, yL, eq)
    info = Dict{String,Any}("kind" => "circular", "a" => a, "e" => e, "e_last_apocentre" => last_apocentre_e(M, R),
        "epicycle_amplitude" => A, "phase" => phase, "x" => x, "mu" => mu, "chi_a" => chi_a, "L0" => L0,
        "r_ISSO" => I.rI, "kE" => I.kE, "kL" => I.kL, "kQ" => I.kQ, "lambda0" => st.λ0, "lambda_ref" => λI,
        "apocentres" => Float64[], "radial_apocentres" => R.apocentres, "turns_before_ref" => (R.sol(λI)[5] - y0[5]) / 2pi,
        "t_LR_raw" => yL[4], "phi_LR_raw" => yL[5], "E_LR" => H.E, "L_LR" => H.L, "Q_LR" => H.Q,
        "polar_match_error" => H.polar_error, "KG_case_id" => string(H.g.case_id))
    T = ITPTrajectory(a, M, R.sol, nothing, st.λ0, λL, R.λtaper, st.λ0, st.λ0, H.g, H.λKG,
                      H.dt, H.dphi, H.dv, H.dpsi, H.E, H.L, H.Q, yL[1], info)
    info["r_LR"] = photon_ring_radius(a, H.L, H.Q)
    info["lambda_LR"] = lambda_at_radius(T, info["r_LR"])
    T
end
