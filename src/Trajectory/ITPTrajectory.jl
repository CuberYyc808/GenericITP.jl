# The ITP trajectory: forced legs on both sides of the reference point, joined at the light ring to the closed-form
# KerrGeodesics plunge geodesic.
#
# Eccentric orbits (Sec. II D): reference = the last apocentre, lambda_a = 0. The forward leg runs to r_LR, where sigma = 0
# and the forced geodesic IS a geodesic, so the hand-over to KerrGeodesics is exact (no projection). The backward leg runs
# through n_back earlier apocentres. Coordinates t, phi, v, psi of the forced legs are shifted by constants so that they
# agree with the geodesic's conventions: v = t + r* and psi = phi + horizon_azimuth vanish on the future horizon.

struct ITPTrajectory{MT} <: AbstractSourceTrajectory
    a::Float64
    model::MT
    forward::Any; backward::Any              # dense solutions on [lambda_split, lambda_LR] and [lambda_past, lambda_split]
    λsplit::Float64
    λLR::Float64                             # end of the forced legs (r = r_LR of the separatrix constants)
    λtaper::Float64                          # start of the turn-off (r = r_f)
    λpast::Float64
    λlast::Float64                           # start of the final infall on the forward leg
    geodesic::GeodesicTrajectory
    λKG::Float64                             # Mino time of the hand-over on the geodesic
    dt::Float64; dphi::Float64; dv::Float64; dpsi::Float64
    E::Float64; L::Float64; Q::Float64       # constants of the plunge geodesic
    rLRstate::Float64
    info::Dict{String,Any}
end

lambda_horizon(T::ITPTrajectory) = T.λLR + (T.geodesic.lambdaH - T.λKG)
lambda_past(T::ITPTrajectory) = T.λpast
constants(T::ITPTrajectory) = (E=T.E, Lz=T.L, Q=T.Q)
"""
    landmarks(T::ITPTrajectory) -> (reference, taper_start, handover, light_ring, horizon)

Mino times where the source changes character (they become panel edges of the source nodes); apocentres are in T.info.
`handover` is the end of the forced legs, where the trajectory joins the free plunge geodesic (r = r_LR of the separatrix
constants). `light_ring` is the light ring of the final plunge constants, r = T.info["r_LR"]: the u_LR of the waveform
(wf.times.u_LR) is its retarded time. The two differ by O(mu) (7e-4 M in r at mu = 1e-3, e = 0.9).
"""
landmarks(T::ITPTrajectory) = (reference=T.info["lambda_ref"], taper_start=T.λtaper, handover=T.λLR, light_ring=T.info["lambda_LR"],
                               horizon=lambda_horizon(T))
"(E, Lz, Q) at Mino time λ: evolving under radiation reaction on the forced legs, the plunge constants after the handover."
function constants(T::ITPTrajectory, λ::Real)
    λ > T.λLR && return constants(T)
    y = (λ >= T.λsplit || T.backward === nothing) ? T.forward(λ) : T.backward(λ)
    (E=y[6], Lz=y[7], Q=y[8])
end
"Mino times of the apocentres of the history, earliest first; for an eccentric trajectory the last one is the anchor, lambda = 0."
apocentres(T::ITPTrajectory) = T.info["apocentres"]
"The anchor window (Dm, dE_minus, dE_plus) of a trajectory, to pass as `window` to `itp_trajectory` for other U_a or n_back."
anchor_window(T::ITPTrajectory) = (Dm=T.info["Dm"], dE_minus=T.info["dE_minus"], dE_plus=T.info["dE_plus"])

"""
    lambda_at_radius(T::ITPTrajectory, r) -> lambda

Mino time at radius r on the final infall: from the last apocentre (the anchor, lambda = 0) down to the horizon. Radii
above the anchor apocentre or inside the horizon are refused.
"""
function lambda_at_radius(T::ITPTrajectory, r)
    rtop = T.forward(T.λlast)[1]; rp = horizons(T.a)[1]
    rp < r <= rtop || throw(DomainError(r, "r = $r is not on the final infall of the trajectory ($rp < r <= $rtop)"))
    r <= T.rLRstate && return T.λLR + (lambda_at_radius(T.geodesic, r) - T.λKG)
    lo, hi = T.λlast, T.λLR                  # final infall of the forward leg: r decreases monotonically
    for _ in 1:200
        mid = (lo + hi) / 2; T.forward(mid)[1] > r ? (lo = mid) : (hi = mid)
        hi - lo < 1e-14 * max(1.0, abs(mid)) && break
    end
    (lo + hi) / 2
end

"Polar angle and its Mino velocity on a forced leg; d sqrt(z_-)/dlambda follows from (E', Lz', Q')."
function polar_state(a, χ, E, L, Q, dE, dL, dQ)
    A, bzp, bzm = polar_amplitude(a, E, L, Q); sχ = sin(χ)
    χd = sqrt(max(bzp - bzm * sχ^2, 0.0)); th = acos(A * sχ)
    A == 0 && return (th, 0.0)
    β = a^2 * (1 - E^2); b = L^2 + Q + β; s = sqrt(max(b^2 - 4β * Q, 0.0)); zm = A^2
    dzm = (2a^2 * E * zm * (1 - zm) * dE - 2L * zm * dL + (1 - zm) * dQ) / s     # implicit derivative of beta z^2 - b z + Q = 0
    (th, -(dzm / (2A) * sχ + A * cos(χ) * χd) / sin(th))
end

function _state(T::ITPTrajectory, y, λ)
    a = T.a; r, ur, χ, t, φ, E, L, Q = y
    du = zeros(8); rhs!(du, y, T.model, λ)
    th, uth = polar_state(a, χ, E, L, Q, du[6], du[7], du[8])
    rp, rm = horizons(a); Δ = r^2 - 2r + a^2; P = E * (r^2 + a^2) - a * L; sn = sin(th)
    rs = rstar_of_r(a, r); v = t + rs + T.dv; psi = φ + horizon_azimuth(a, r) + T.dpsi; N = (P + ur) / Δ
    SourceState(r, r - rp, rs, v, psi, v - 2rs, t + T.dt, φ + T.dphi, th, ur, uth, N,
                complex(uth, sn * (a * E - L / sn^2)), (r^2 + a^2) * N + a * (L - a * E * sn^2))
end

function source_state(T::ITPTrajectory, λ::Real)
    λH = lambda_horizon(T)
    T.λpast - 8eps(abs(T.λpast)) <= λ <= λH + 8eps(λH) ||
        throw(DomainError(λ, "lambda = $λ is outside the trajectory [lambda_past, lambda_H] = [$(T.λpast), $λH]"))
    if λ > T.λLR
        # on the geodesic, measured from the horizon end so that nodes at lambda_H - e^s never round past it
        gap = lambda_horizon(T) - λ
        return source_state(T.geodesic, T.geodesic.lambdaH - max(gap, 4eps(T.geodesic.lambdaH)))
    end
    sol = (λ >= T.λsplit || T.backward === nothing) ? T.forward : T.backward
    _state(T, sol(λ), λ)
end

"Hand-over at r_LR: the plunge geodesic through the final state yL and the offsets of t, phi, v, psi."
function handover(a, yL, equatorial)
    E, L, Q = yL[6], yL[7], (equatorial ? 0.0 : yL[8])
    th, uth = polar_state(a, yL[3], E, L, Q, 0.0, 0.0, 0.0)
    o = plunge_geodesic(a, E, L, Q, yL[1], th, uth)
    s = source_state(o.traj, o.lambda)
    (g=o.traj, λKG=o.lambda, E=E, L=L, Q=Q, polar_error=o.polar_error,
     dt=s.t - yL[4], dphi=s.phi - yL[5], dv=s.v - (yL[4] + rstar_of_r(a, yL[1])), dpsi=s.psi - (yL[5] + horizon_azimuth(a, yL[1])))
end

"""
    trajectory_from_apocentre(M, y0; n_back=3) -> ITPTrajectory

The forced geodesic of model M through the apocentre state y0 = (r_a, 0, chi, t, phi, E, Lz, Q) at lambda = 0: forward to
the light ring and the KerrGeodesics plunge, backward through n_back apocentres. This is also how an external inspiral
hands over: at an apocentre the osculating constants are the adiabatic ones (route a of the matching).
"""
function trajectory_from_apocentre(M::ITPModel, y0; n_back::Integer=3)
    a = M.a
    F = forward_leg(M, y0)
    B = backward_leg(M, y0, n_back)
    length(B.apocentres) >= n_back || error("the backward history reached $(length(B.apocentres)) of n_back = $n_back apocentres: going back in time the orbit gains energy and becomes unbound (E -> 1). The mass ratio mu = $(M.mu) is too large for this orbit: reduce mu or n_back.")
    H = handover(a, F.yLR, M.equatorial)
    λlast = isempty(F.pericentres) ? 0.0 : F.pericentres[end]
    shell(y) = abs(y[2]^2 - Rpot(a, y[6], y[7], y[8], y[1]))
    info = Dict{String,Any}("kind" => "eccentric", "a" => a, "mu" => M.mu, "n_back" => n_back, "E_s" => M.Es, "L_s" => M.Ls,
        "Q_s" => M.Qs, "r_u" => M.ru, "r_LR_taper" => M.rLR, "r_a" => y0[1], "E_a" => y0[6],
        "lambda_ref" => 0.0, "apocentres" => vcat(reverse([l for (l, _) in B.apocentres]), 0.0), "pericentres" => reverse(B.pericentres),
        "forward_pericentres" => F.pericentres, "t_LR_raw" => F.yLR[4], "phi_LR_raw" => F.yLR[5], "chi_LR_raw" => F.yLR[3],
        "E_LR" => H.E, "L_LR" => H.L, "Q_LR" => H.Q, "mass_shell_LR" => shell(F.yLR), "mass_shell_first_apo" => shell(B.apocentres[end][2]),
        "polar_match_error" => H.polar_error, "KG_case_id" => string(H.g.case_id))
    T = ITPTrajectory(a, M, F.sol, B.sol, 0.0, F.λLR, F.λtaper, B.sol.t[end], λlast, H.g, H.λKG,
                      H.dt, H.dphi, H.dv, H.dpsi, H.E, H.L, H.Q, F.yLR[1], info)
    info["r_LR"] = photon_ring_radius(a, H.L, H.Q)
    info["lambda_LR"] = lambda_at_radius(T, info["r_LR"])
    T
end

"Separatrix constants (E_s, L_s, Q_s, p_s) of (a, e, x): those stored in a one-point table, KerrGeodesics for a grid."
function separatrix_constants(flux::FluxTable, a, e, x)
    so = flux.separatrix
    @assert flux.a == a && Float64(so["e_s"]) == e && Float64(so["x_s"]) == x "the flux table is for a different separatrix point"
    (Float64(so["E_s"]), Float64(so["L_s"]), Float64(so["Q_s"]), Float64(so["p_s"]))
end
function separatrix_constants(flux::Union{FluxTable2D,LiveFlux}, a, e, x)
    ps = KG.kerr_geo_separatrix(a, e, x)
    (constants_pex(a, ps, e, x)..., ps)
end

"""
    itp_trajectory(a, e, x, mu, U_a, chi_a; n_back=3, window=nothing)

ITP trajectory of the six parameters (Sec. II D): spin a, eccentricity e and inclination x = cos(I) of the separatrix
orbit the inspiral approaches, mass ratio mu, and the two phases of the last radial cycle, U_a in (0, 1) and the polar
phase chi_a at the last apocentre (the anchor, lambda = 0).

  n_back   number of apocentres before the anchor that the backward integration runs through (the length of the history).
  window   the anchor window (Dm, dE_minus, dE_plus) of Algorithm 1, which U_a refers to. `nothing` searches it
           (`anchor_window`, most of the run time). It depends on (a, e, x, mu, chi_a) only: for other U_a or n_back pass
           the one of an earlier trajectory, `window=anchor_window(T)`.

The fluxes come from the publication table and the norms of the radiation profile are evaluated along the trajectory
(`LiveFlux`); nothing is built beforehand. `T.info` holds the anchor window, the apocentres, the light-ring values, the
separatrix crossing and the run times (`seconds_window`, `seconds_legs`).

Internal: the keyword `flux` replaces the flux model, for the regression tests against the production code (a `FluxTable`
of the separatrix point (a, e, x), which also fixes the separatrix constants) and for the grid model `flux_grid(a, x)`.
"""
function itp_trajectory(a, e, x, mu, U_a, chi_a; n_back::Integer=3, window=nothing, flux=nothing)
    e > 0 || throw(ArgumentError("e = $e: circular orbits (e = 0) start from the ISSO, use isso_trajectory(a, x, mu, chi_a)"))
    e < 1 || throw(ArgumentError("e = $e: the separatrix orbit must be bound, 0 < e < 1"))
    0 <= a < 1 || throw(ArgumentError("a = $a: the spin must satisfy 0 <= a < 1 (x < 0 for retrograde orbits)"))
    -1 <= x <= 1 || throw(ArgumentError("x = $x: the inclination x = cos(iota) must satisfy -1 <= x <= 1"))
    mu > 0 || throw(ArgumentError("mu = $mu: the mass ratio must be positive"))
    0 < U_a < 1 || throw(ArgumentError("U_a = $U_a: the phase of the last radial cycle must satisfy 0 < U_a < 1"))
    if flux === nothing                           # the default: the publication table, checked before any lookup
        check_coverage(default_fluxes(), a, e, x)
        flux = LiveFlux(a, x)
    end
    flux isa Union{FluxTable2D,LiveFlux} && (flux = with_unbound_e(flux, e))
    Es, Ls, Qs, ps = separatrix_constants(flux, a, e, x)
    _, ru = separatrix_energy(a, Ls, Qs, ps / (1 + e), Es)
    rLR = photon_ring_radius(a, Ls, Qs)
    # Eq. (21) divides by R_L = -2r (2aE + Lz (r - 2)), which vanishes at r_0 = 2 - 2aE/Lz: on retrograde orbits of small
    # |x| this radius lies on the trajectory (outside the light ring) and the model has no Lz' there
    r0 = 2 - 2a * Es / Ls
    (Ls < 0 && r0 > rLR) && error("near-polar retrograde orbit: dR/dLz vanishes at r = $(round(r0; digits=3)) > r_LR = $(round(rLR; digits=3)), where the mass-shell equation for Lz' (Eq. 21) is singular; not covered by the model")
    M = ITPModel(a, Float64(mu), flux, flux.equatorial, ru, rLR, (rLR + ru) / 2, horizons(a)[1], Es, Ls, Qs)
    t0 = time(); w = window === nothing ? anchor_window(M, chi_a) : window; tw = time() - t0
    # Algorithm 1 gives a window one cycle of drift wide, nearly centred on dE = 0; anything else (the hover region of the
    # tests, e.g. the corner a = 0.99, e = 0.9 of the table) is not a valid window
    -w.Dm < w.dE_minus < 0 < w.dE_plus < w.Dm || error("anchor window (Dm, dE_minus, dE_plus) = ($(w.Dm), $(w.dE_minus), $(w.dE_plus)) " *
        "fails -Dm < dE_minus < 0 < dE_plus < Dm: the window search did not converge for this (a, e, x, mu); not covered")
    dEa = anchor_offset(w, U_a)
    t0 = time(); T = trajectory_from_apocentre(M, anchor_state(M, dEa, chi_a); n_back=n_back)
    merge!(T.info, Dict{String,Any}("e" => e, "x" => x, "U_a" => U_a, "chi_a" => chi_a, "p_s" => ps,
        "Dm" => w.Dm, "dE_minus" => w.dE_minus, "dE_plus" => w.dE_plus, "dE_a" => dEa,
        "seconds_window" => tw, "seconds_legs" => time() - t0, "window_tests" => get(w, :tests, 0)))
    T.info["crossing"] = crossing(T)
    flux isa LiveFlux && (T.info["norm_nodes"] = count(!isnan, view(flux.nodes, 1, :, :)); T.info["torus_averages"] = flux.evaluations)
    T
end

"""
    cycle_fluxes(T::ITPTrajectory) -> Vector of (cycle, d, dE_rel, dL_rel)

Per radial cycle of the backward history (cycle 1 = the one that ends at the anchor): the energy and angular momentum
lost between consecutive apocentres over the BL time between them, against the table flux at the mean separatrix
distance of the two apocentres; dE_rel = <E'>/(-mu F_E) - 1. On the adiabatic side this is the non-adiabatic
O((Delta d / d)^2) difference, ~ 5e-3 / k^2 for cycle k.
"""
function cycle_fluxes(T::ITPTrajectory)
    M = T.model; A = reverse(T.info["apocentres"])          # anchor first, then further back
    y(λ) = λ >= T.λsplit ? T.forward(λ) : T.backward(λ)
    amp(s) = polar_amplitude(M.a, s[6], s[7], s[8])[1]
    dist(s) = separatrix_distance(M.tb, osculating_orbit(M.a, s[6], s[7], s[8]), amp(s), s[6], s[7], s[8])
    rows = NamedTuple[]
    for k in 1:length(A)-1
        s1, s0 = y(A[k]), y(A[k+1])
        d = (dist(s1) + dist(s0)) / 2
        F = fluxes(M.tb, d, osculating_orbit(M.a, s1[6], s1[7], s1[8]), amp(s1), s1[7]); Δt = s1[4] - s0[4]
        push!(rows, (cycle=k, d=d, dE_rel=(s1[6] - s0[6]) / Δt / (-M.mu * F[1]) - 1, dL_rel=(s1[7] - s0[7]) / Δt / (-M.mu * F[2]) - 1))
    end
    rows
end
