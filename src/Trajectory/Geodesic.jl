# Kerr plunge geodesics from KerrGeodesics 0.5.0 (any Q >= 0).
# lambda = 0 at the radial turning point of the KerrGeodesics plunge member, lambda_H > 0 at the future horizon. The leg
# lambda < 0 (outgoing, before the turning point) is the time reverse of the "mirror" member: same constants, polar state at
# lambda = 0 time-reversed. This is the V5 / plunge_ext construction (validated against V5 to 4.5e-11).

# the Float64 coordinate engine inside a KerrGeodesics closure (gives the horizon-regular gap r - r_+)
function _find_coords(x, depth=0)
    x isa KG.EngineCoordinates && return x
    depth >= 7 && return nothing
    (x isa Function || x isa NamedTuple || x isa Tuple) || return nothing
    for i in 1:fieldcount(typeof(x))
        out = _find_coords(getfield(x, i), depth + 1); out === nothing || return out
    end
    nothing
end

struct GeodesicTrajectory{TM,TMm,TC} <: AbstractSourceTrajectory
    a::Float64; E::Float64; L::Float64; Q::Float64
    member::TM            # KerrGeodesics plunge member
    mirror::TMm           # member used for lambda < 0
    coords::TC
    lambdaH::Float64
    rplus::Float64; rminus::Float64
    case_id::Symbol
    polar_phase::Float64
    mirror_phase::Float64
end

function _mirror_member(a, E, L, Q, M, case_id, u0)
    iszero(Q) && return (M, u0)
    T = M.Trajectory; V = M.Velocity; th0 = T.theta(0.0); ut0 = V.utheta(0.0); P = M.Status.polar.period_u
    for cand in (P - u0, -u0, 2P - u0, P / 2 - u0, 1.5P - u0)
        Mm = KG.kerr_geo_plunge_component(a, E, L, Q; case_id=case_id, polar_phase=cand)
        abs(Mm.Trajectory.theta(0.0) - th0) < 1e-11 && abs(Mm.Velocity.utheta(0.0) + ut0) < 1e-9 * max(1, abs(ut0)) && return (Mm, cand)
    end
    error("mirror polar phase not found")
end

"""
    GeodesicTrajectory(a, E, Lz, Q; case_id=nothing, polar_phase=0.0)

Plunge geodesic through the KerrGeodesics plunge component of (E, Lz, Q). `polar_phase` is KerrGeodesics' polar phase u0.
"""
function GeodesicTrajectory(a, E, L, Q; case_id=nothing, polar_phase=0.0)
    M = KG.kerr_geo_plunge_component(a, E, L, Q; case_id=case_id, polar_phase=polar_phase)
    id = M.CaseId
    Mm, um = _mirror_member(a, E, L, Q, M, id, polar_phase)
    coords = _find_coords(M.Trajectory.v); coords === nothing && error("KerrGeodesics coordinate engine not found")
    rp, rm = horizons(a)
    GeodesicTrajectory(Float64(a), Float64(E), Float64(L), Float64(Q), M, Mm, coords, Float64(M.Domain.horizon_lambda), rp, rm, id, Float64(polar_phase), Float64(um))
end

lambda_horizon(g::GeodesicTrajectory) = g.lambdaH
lambda_past(g::GeodesicTrajectory) = -g.lambdaH
constants(g::GeodesicTrajectory) = (E=g.E, Lz=g.L, Q=g.Q)
landmarks(g::GeodesicTrajectory) = (turning_point=0.0, horizon=g.lambdaH)
"Mino time lambda >= 0 (infalling leg) at radius r."
lambda_at_radius(g::GeodesicTrajectory, r) = g.member.Trajectory.lambda_of_radius(r)

function source_state(g::GeodesicTrajectory, λ::Real)
    q = abs(Float64(λ)); q < g.lambdaH || error("lambda = $λ beyond the horizon (lambda_H = $(g.lambdaH))")
    T = g.member.Trajectory; V = g.member.Velocity
    st = KG._radial_state(g.coords.r_of, q)
    if st === nothing
        r = T.r(q); ur = V.ur(q); gap = r - g.rplus; rs = T.rstar(q)
    else
        gap = st.gap; h = st.chart; r = h.horizon[1] + (h.horizon[2] + gap); ur = st.velocity; rs = KG._relative_rstar(st)
    end
    a, E, L, Q = g.a, g.E, g.L, g.Q
    P = E * (r^2 + a^2) - a * L; B = L - a * E
    if λ >= 0
        th = T.theta(q); uth = V.utheta(q); v = T.v(q); psi = T.psi(q)
        t = q == 0 ? 0.0 : T.t(q); phi = q == 0 ? 0.0 : T.phi(q)
        N = (r^2 + B^2 + Q) / (P - ur)                 # (P + u^r)/Delta without the cancellation (u^r <= 0)
    else
        Tm = g.mirror.Trajectory; Vm = g.mirror.Velocity
        ur = -ur; th = Tm.theta(q); uth = -Vm.utheta(q)
        tq = T.t(q); tm = Tm.t(q)
        v = T.v(q) - tq - tm; psi = T.psi(q) - T.phi(q) - Tm.phi(q); t = -tm; phi = -Tm.phi(q)
        N = (P + ur) / (gap * (r - g.rminus))
    end
    sn = sin(th)
    Mb = complex(uth, sn * (a * E - L / sn^2))
    dvdl = (r^2 + a^2) * N + a * (L - a * E * sn^2)
    SourceState(r, gap, rs, v, psi, v - 2rs, t, phi, th, ur, uth, N, Mb, dvdl)
end

"""
    plunge_geodesic(a, E, L, Q, r, theta, utheta) -> (traj, lambda, polar_error)

The KerrGeodesics plunge member through an infalling state (u_r < 0) at radius r and polar angle theta with polar
velocity utheta: the component holding r, and the polar phase chosen so that the member passes (r, theta, utheta) at
Mino time lambda (> 0, measured from its radial turning point).
"""
function plunge_geodesic(a, E, L, Q, r, th, uth)
    id = KG.kerr_geo_select_component(KG.kerr_geo_classify(a, E, L, Q); initial_radius=r).CaseId
    g0 = GeodesicTrajectory(a, E, L, Q; case_id=id, polar_phase=0.0)
    λ = lambda_at_radius(g0, r)
    iszero(Q) && return (traj=g0, lambda=λ, polar_error=0.0)
    # cos(theta) = sqrt(z_-) sn(omega (lambda + u0) / omega, k): try the two branches of the inverse and quarter-period
    # shifts, then polish u0 by a secant on the polar residual
    P = g0.member.Status.polar; Kq = P.period_u / 2
    sz = abs(uth) < 1e-14 ? 0 : (uth > 0 ? -1 : 1)          # sign of d(cos theta)/dlambda
    s = clamp(cos(th) / sqrt(polar_roots_z(a, E, L, Q).zminus), -1.0, 1.0)
    Fs = Elliptic.F(asin(s), P.modulus)
    member(u0) = GeodesicTrajectory(a, E, L, Q; case_id=id, polar_phase=u0)
    error_of(st) = abs(st.theta - th) + (sz == 0 ? abs(st.utheta) : abs(st.utheta - uth)) / max(1, abs(uth))
    up = sz >= 0
    best = nothing
    for urel in (up ? Fs : 2Kq - Fs, up ? 2Kq - Fs : Fs), shift in (0.0, Kq, -Kq, 2Kq)
        u0 = mod(urel - P.omega * λ + shift, 4Kq)
        g = member(u0); err = error_of(source_state(g, λ))
        (best === nothing || err < best.err) && (best = (g=g, err=err, u0=u0))
        err < 1e-10 && break
    end
    if best.err >= 1e-10
        f(u0) = (st = source_state(member(u0), λ); sz == 0 ? st.utheta : st.theta - th)
        u1 = best.u0; u2 = best.u0 + 1e-6 * Kq; f1 = f(u1); f2 = f(u2)
        for _ in 1:30
            f2 == f1 && break
            u3 = u2 - f2 * (u2 - u1) / (f2 - f1); u1, f1 = u2, f2; u2 = u3; f2 = f(u2)
            abs(f2) < 1e-14 && break
        end
        g = member(mod(u2, 4Kq)); err = error_of(source_state(g, λ))
        err < best.err && (best = (g=g, err=err, u0=mod(u2, 4Kq)))
    end
    (traj=best.g, lambda=λ, polar_error=best.err)
end
