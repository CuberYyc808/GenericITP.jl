# Building a FluxTable for a new separatrix point (a, e_s, x_s), the Julia version of the Python export (pathnorm.py,
# sepfix.py, export_path_tables.py of the inspiral-matching study).
#
#   1. GSN orbit-averaged fluxes F_k(d) on the fixed-e family (p_s(e_s) + d, e_s, x_s), k = E, L, Q (Cluster: minutes per node),
#      and the flux F_u of the unstable spherical orbit at r_u (the whirl limit).
#   2. Rates: not-a-knot cubic spline of F_k in ln d; below the first node F = F_u - G/(ln(1/d) + c), with G and c from
#      value and slope continuity at the first node.
#   3. The adiabatic path into (e_s, x_s): dC/dt = F(d(C)) backwards in time from d_min; as a curve C(d) it does not
#      depend on mu.
#   4. Norms on the path (torus averages, Eqs. 17-18 and 22), their first-order dependence on (e, x) off the path, and the
#      matching law N = N_u - G_N/(ln(1/d) + c_E) below d_min.

"Cubic spline through (x, y) as a PPoly; left end :notaknot or a first derivative, right end :notaknot or :natural."
function cubic_spline(x::Vector{Float64}, y::Vector{Float64}; left=:notaknot, right=:notaknot)
    n = length(x); h = diff(x); A = zeros(n, n); b = zeros(n)            # unknowns: second derivatives M_i
    for i in 2:n-1
        A[i, i-1] = h[i-1]; A[i, i] = 2(h[i-1] + h[i]); A[i, i+1] = h[i]
        b[i] = 6((y[i+1] - y[i]) / h[i] - (y[i] - y[i-1]) / h[i-1])
    end
    if left === :notaknot                                              # third derivative continuous at x_2
        A[1, 1] = h[2]; A[1, 2] = -(h[1] + h[2]); A[1, 3] = h[1]
    else                                                               # S'(x_1) = left
        A[1, 1] = 2h[1]; A[1, 2] = h[1]; b[1] = 6((y[2] - y[1]) / h[1] - left)
    end
    if right === :notaknot
        A[n, n-2] = h[n-1]; A[n, n-1] = -(h[n-2] + h[n-1]); A[n, n] = h[n-2]
    else                                                               # natural: S''(x_n) = 0
        A[n, n] = 1.0
    end
    M = A \ b
    c = zeros(4, n - 1)
    for i in 1:n-1
        c[1, i] = (M[i+1] - M[i]) / (6h[i]); c[2, i] = M[i] / 2
        c[3, i] = (y[i+1] - y[i]) / h[i] - h[i] * (2M[i] + M[i+1]) / 6; c[4, i] = y[i]
    end
    PPoly(copy(x), c)
end

"GSN orbit-averaged fluxes (infinity + horizon) of the geodesic (a, p, e, x): (F_E, F_L, F_Q) per unit mass ratio."
function gsn_fluxes(a, p, e, x; tol=1e-6, kw...)
    F = GSN.Teukolsky_pointparticle_flux(a, p, e, x; tol=tol, kw...)
    (F.infinity_energy_flux + F.horizon_energy_flux, F.infinity_angular_momentum_flux + F.horizon_angular_momentum_flux,
     F.infinity_carter_constant_flux + F.horizon_carter_constant_flux)
end

"""
    torus_norms(tb, mu, E, L, Q; source=nothing) -> (N_E, N_L, k_R, p, e, a_E, a_Q, a_R, rates)

`torus_average` on the osculating orbit of (E, Lz, Q) with the fluxes of the table `tb` at its separatrix distance, or
with `source(d, e)`, the fluxes of the orbit itself. k_R balances <Lz'> against the Lz and Q fluxes together, so both
must belong to the same orbit: with the table's fluxes (those of e_s) on an orbit of another e, k_R absorbs the mismatch,
~ (1 - x^2) at a = 0.
"""
function torus_norms(tb::FluxTable, mu, E, L, Q; source=nothing, kw...)
    o = osculating_orbit(tb.a, E, L, Q); d = separatrix_distance(tb, o)
    torus_average(tb.a, tb.equatorial, mu, E, L, Q, source === nothing ? fluxes(tb, d) : source(d, o.e); orbit=o, kw...)
end

"""
    torus_average(a, equatorial, mu, E, L, Q, F; orbit=osculating_orbit(a, E, L, Q), n1=nothing, n2=16)

Torus averages of the loss profiles on the bound orbit (E, Lz, Q), N = <s T_t>/<T_t> (Eqs. 17-18), and the radial-force
constant k_R that makes the averaged Lz' of the mass shell (Eq. 21) equal to the flux (Eq. 22), with the fluxes
F = (F_E, F_L, F_Q) of that orbit. Returns (N_E, N_L, k_R, p, e, a_E, a_Q, a_R, rates), where
k_R = (r_L + (r_E/N_E) a_E + (r_Q/N_L) a_Q) / (2 (r_E/N_E) a_R), a_E = <R_E T_t s_E/R_L>/<T_t>, a_Q = <R_Q T_t s_L/R_L>/<T_t>,
a_R = <u_r^2 T_t s_E/R_L>/<T_t> and r_k = -mu F_k.

The averages are over Mino time. Radial direction: uniform nodes in the Mino-time phase, u = K q_r/pi, with
r = (r1 g + r3 h)/(g + h), g = r2 - r3, h = (r1 - r2) cn^2(u | k^2), k^2 = (r1 - r2)(r3 - r4)/((r1 - r3)(r2 - r4))
(r1 > r2 > r3 > r4 the roots of R; u = 0 pericentre, u = K apocentre), and u_r^2 = R(r) from the factorized potential.
In this variable the whirl near the separatrix (r2 -> r3, k -> 1) is spread out: the integrand stays analytic in a strip
of width ~ 1/ln(1/(r2 - r3)), so the midpoint sums converge exponentially with a few tens of nodes at any distance from
the separatrix (uniform nodes in psi, r = p/(1 + e cos psi), need ~ 1/sqrt(d) nodes). `n1` is the number of nodes on the
half period; `nothing` sets it from the nearest singularity of the integrand (r -> infinity at u = K + i y,
sn^2(y | 1 - k^2) = (r2 - r4)/(r1 - r4), and the zero of R_L when it lies between r3 and r2), for an error ~ e^-40.
Polar direction: `n2` uniform nodes in chi (cos theta = sqrt(z_-) sin chi), weight 1/chi'.
"""
function torus_average(a, equatorial, mu, E, L, Q, F; orbit=osculating_orbit(a, E, L, Q), n1=nothing, n2=16)
    o = orbit; r1, r2, r3, r4 = o.r1, o.r2, o.r3, o.r4
    A, bzp, bzm = polar_amplitude(a, E, L, Q)
    FE, FL, FQ = F; rE, rL, rQ = -mu * FE, -mu * FL, -mu * FQ
    g = r2 - r3; m1 = (r1 - r4) * g / ((r1 - r3) * (r2 - r4))           # complementary parameter 1 - k^2
    an, ratios = landen(m1); K = pi / (2an)
    nr = n1 === nothing ? radial_nodes(a, E, L, r1, r2, r3, r4, K) : n1
    nχ = equatorial ? 1 : n2
    S2 = ones(nχ); XW = ones(nχ); UTH2 = zeros(nχ)                    # sin^2 theta, 1/chi', u_theta^2 at the polar nodes
    if !equatorial
        for j in 1:nχ
            sχ, cχ = sincos(2pi * (j - 0.5) / nχ); χd2 = max(bzp - bzm * sχ^2, 0.0)
            S2[j] = 1 - (A * sχ)^2; XW[j] = 1 / sqrt(χd2); UTH2[j] = A^2 * cχ^2 * χd2 / S2[j]
        end
    end
    sw = 0.0; sE_ = 0.0; sL_ = 0.0; aE = 0.0; aQ = 0.0; aR = 0.0
    for i in 1:nr
        sn, cn = sn_cn(K * (i - 0.5) / nr, an, ratios)
        h = (r1 - r2) * cn^2; den = g + h
        r = (r1 * g + r3 * h) / den
        ur2 = (1 - E^2) * ((r1 - r3) * h / den) * (g * (r1 - r2) * sn^2 / den) * ((r1 - r3) * g / den) * (r - r4)   # R(r)
        RE, RL, RQ = RC(a, E, L, Q, r)
        Δ = r^2 - 2r + a^2; ra2 = r^2 + a^2; P = E * ra2 - a * L
        for j in 1:nχ
            s2 = S2[j]
            Tt = ra2 * P / Δ - a * (a * E * s2 - L); Tp = a * P / Δ - (a * E - L / s2)
            rd2 = ur2 / Tt^2; v2 = rd2 + r^2 * (UTH2[j] + s2 * Tp^2) / Tt^2
            sE = (12v2 - 11rd2) / r^4; sL = (2v2 - 3rd2 + 2 / r) / r^3
            w = Tt * XW[j]
            sw += w; sE_ += w * sE; sL_ += w * sL
            aE += w * RE * sE / RL; aQ += w * RQ * sL / RL; aR += w * ur2 * sE / RL
        end
    end
    NE = sE_ / sw; NL = sL_ / sw; aE /= sw; aQ /= sw; aR /= sw
    kR = (rL + (rE / NE) * aE + (equatorial ? 0.0 : (rQ / NL) * aQ)) / (2rE / NE * aR)
    (NE=NE, NL=NL, kR=kR, p=o.p, e=o.e, aE=aE, aQ=aQ, aR=aR, rates=(rE, rL, rQ))
end

"Descending Landen (AGM) sequence of the complementary parameter m1 = 1 - m: (a_n, [c_i/a_i]); K(m) = pi/(2 a_n)."
function landen(m1)
    a = 1.0; b = sqrt(m1); c = sqrt(max(1 - m1, 0.0)); ratios = Float64[]
    while abs(c) > eps() * a && length(ratios) < 40
        a, b, c = (a + b) / 2, sqrt(a * b), (a - b) / 2
        push!(ratios, c / a)
    end
    (a, ratios)
end

"sn(u | m) and cn(u | m) from the Landen sequence of `landen` (Abramowitz & Stegun 16.4)."
function sn_cn(u, a, ratios)
    phi = ldexp(a * u, length(ratios))
    for i in length(ratios):-1:1
        phi = (phi + asin(ratios[i] * sin(phi))) / 2
    end
    sincos(phi)
end

# nodes on the half period for an error ~ e^-40: 20 K/(pi y), y the distance of the nearest singularity in u
function radial_nodes(a, E, L, r1, r2, r3, r4, K)
    y = asin(sqrt((r2 - r4) / (r1 - r4)))                    # r -> infinity (lower bound of y)
    r0 = 2 - 2a * E / L                                      # R_L = -2r (2aE + Lz (r - 2)) = 0
    r3 < r0 < r2 && (y = min(y, atan(sqrt((r2 - r0) * (r1 - r3) / ((r0 - r3) * (r1 - r2))))))   # on u = i y
    clamp(ceil(Int, 20K / (pi * y)), 8, 4096)
end

"""
    circular_norms(a, equatorial, r, E, L, Q) -> (NE, NL, kR=0, p=r, e=0)

The norms on a circular (spherical) orbit of radius r: u_r = 0, only the polar average remains. N is even in e, so this
is the e = 0 value to O(e^2).
"""
function circular_norms(a, equatorial, r, E, L, Q; n2=4096)
    A, bzp, bzm = polar_amplitude(a, E, L, Q)
    sw = 0.0; s1 = 0.0; s2 = 0.0
    for χ in (equatorial ? (0.0,) : [2pi * (j - 0.5) / n2 for j in 1:n2])
        z = A * sin(χ); χd = equatorial ? 1.0 : sqrt(max(bzp - bzm * sin(χ)^2, 0.0))
        uth = equatorial ? 0.0 : -A * cos(χ) * χd / sqrt(1 - z^2)
        Tt, Tp = dt_dphi(a, E, L, Q, r, 1 - z^2); sE, sL = loss_profiles(r, 0.0, acos(z), uth, Tt, Tp)
        w = Tt / χd; sw += w; s1 += w * sE; s2 += w * sL
    end
    (NE=s1 / sw, NL=s2 / sw, kR=0.0, p=r, e=0.0)
end

"First-order x dependence of the circular norms at fixed radius (the e correction vanishes: N is even in e)."
function circular_x_correction(a, x_s, ps, dd, ld; hx=1e-5)
    lnN(r, x) = (z = circular_norms(a, false, r, constants_pex(a, r, 0.0, x)...); (log(z.NE), log(z.NL), 0.0))
    cx = [(up = lnN(ps + d, x_s + hx); dn = lnN(ps + d, x_s - hx); ntuple(j -> (up[j] - dn[j]) / 2hx, 3)) for d in dd]
    zero_ = cubic_spline(ld, zeros(length(dd)))
    NormCorrection(log(3e-4), log(2e-3), zero_, cubic_spline(ld, fill(Float64(x_s), length(dd))), (zero_, zero_, zero_),
                   ntuple(j -> cubic_spline(ld, [v[j] for v in cx]), 3))
end

"Constants (E, Lz, Q) of the geodesic (a, p, e, x) from KerrGeodesics."
function constants_pex(a, p, e, x)
    c = KG.kerr_geo_constants_of_motion(a, p, e, x)
    (Float64(c["E"]), Float64(c["Lz"]), abs(x) == 1 ? 0.0 : Float64(c["Q"]))
end

"x of the orbit with constants (E, Lz, Q): sign(Lz) sqrt(1 - z_-)."
inclination_x(a, E, L, Q) = sign(L) * sqrt(max(1 - polar_amplitude(a, E, L, Q)[1]^2, 0.0))

"""
    adiabatic_path(tb, dmin, dmax, nd; source=nothing) -> (d, C)

The adiabatic path into the separatrix point of `tb`: dC/ds = F(d(C)) (or `source(d, e)` of the orbit itself, when
given) from C(p_s + dmin, e_s, x_s), sampled at nd
log-spaced separatrix distances from dmin up to dmax. For a nearly circular separatrix point the fixed-e fluxes drive the
backward path to e = 0 before dmax; the path then ends there (eccentricity 1e-6) and the table covers d up to that point.
At high e and spin the path becomes unbound (E = 1) before dmax and ends there likewise.
"""
function adiabatic_path(tb::FluxTable, dmin, dmax, nd; source=nothing)
    so = tb.separatrix; a = tb.a
    C0 = collect(constants_pex(a, separatrix_p(tb, Float64(so["e_s"])) + dmin, Float64(so["e_s"]), Float64(so["x_s"])))
    dist(C) = separatrix_distance(tb, osculating_orbit(a, C[1], C[2], C[3]))
    ecc(C) = (o = osculating_orbit(a, C[1], C[2], C[3]); o === nothing ? -1.0 : o.e)
    flux(C) = source === nothing ? fluxes(tb, dist(C)) : source(dist(C), max(ecc(C), 0.0))
    # past E = 1 (high e and spin: the backward path becomes unbound before d_max) the path stops
    function rhs!(dC, C, p, s)
        C[1] >= 1 && (dC .= 0.0; return nothing)
        F = flux(C); dC[1] = F[1]; dC[2] = F[2]; dC[3] = tb.equatorial ? 0.0 : F[3]; nothing
    end
    if Float64(so["e_s"]) == 0                       # e_s = 0: the path is the circular (spherical) family at x_s itself
        d = exp.(range(log(dmin), log(dmax); length=nd))
        return d, [collect(constants_pex(a, separatrix_p(tb, 0.0) + dk, 0.0, Float64(so["x_s"]))) for dk in d]
    end
    circular = false
    reach = DE.ContinuousCallback((C, s, i) -> dist(C) - dmax * (1 + 1e-7), DE.terminate!)
    bound = DE.ContinuousCallback((C, s, i) -> 1 - 1e-9 - C[1], DE.terminate!)
    cb = circular ? DE.CallbackSet(reach, bound) : DE.CallbackSet(reach, bound, DE.ContinuousCallback((C, s, i) -> ecc(C) - 1e-6, nothing, DE.terminate!))
    sol = DE.solve(DE.ODEProblem(rhs!, C0, (0.0, 1e6)), DE.Vern9(); reltol=1e-12, abstol=1e-15, callback=cb)
    ok(s) = (C = sol(s); C[1] < 1 - 1e-8 && dist(C) > 0 && (circular || ecc(C) > 2e-6))
    send = sol.t[end]
    if !ok(send)                              # the last valid point: bisect back from the end
        lo, hi = 0.0, send
        for _ in 1:100; mid = (lo + hi) / 2; ok(mid) ? (lo = mid) : (hi = mid); end
        send = lo
    end
    dend = min(dmax, dist(sol(send)) * 0.999)
    d = exp.(range(log(dmin), log(dend); length=nd))
    path = Vector{Vector{Float64}}(undef, nd); path[1] = C0
    for k in 2:nd
        lo, hi = 0.0, send
        for _ in 1:200
            mid = (lo + hi) / 2; dist(sol(mid)) < d[k] ? (lo = mid) : (hi = mid)
            hi - lo < 1e-13 * hi && break
        end
        path[k] = sol((lo + hi) / 2)
    end
    d, path
end

"First-order dependence of the norms on (e, x) off the adiabatic path: e at fixed d (p moving with p_s(e)), x at fixed (p, e)."
function norm_correction(tb0, mu, a, x_s, eq, dd, ld, path, tn, radial_force; source=nothing)
    nd = length(dd)
    ep = [z.e for z in tn]; xp = [eq ? 1.0 : inclination_x(a, C...) for C in path]
    lnN(p, e, x) = (z = torus_norms(tb0, mu, constants_pex(a, p, e, x)...; source=source); (log(z.NE), log(z.NL), z.kR))
    function node(k)                           # (c_e, c_x) at path node k; the nodes run in parallel
        d, p, e, x = dd[k], tn[k].p, ep[k], xp[k]
        he = min(1e-3, e / 2)
        if he > 1e-7
            up = lnN(KG.kerr_geo_separatrix(a, e + he, x_s) + d, e + he, x); dn = lnN(KG.kerr_geo_separatrix(a, e - he, x_s) + d, e - he, x)
            cek = ntuple(j -> (up[j] - dn[j]) / 2he, 3)
        else                                   # (nearly) circular: one-sided
            he = 1e-6
            up = lnN(KG.kerr_geo_separatrix(a, e + he, x_s) + d, e + he, x); dn = lnN(KG.kerr_geo_separatrix(a, e, x_s) + d, e, x)
            cek = ntuple(j -> (up[j] - dn[j]) / he, 3)
        end
        eq && return (cek, (0.0, 0.0, 0.0))
        hx = 1e-5; up = lnN(p, e, x + hx); dn = lnN(p, e, x - hx)
        (cek, ntuple(j -> (up[j] - dn[j]) / 2hx, 3))
    end
    cc = fetch.([Threads.@spawn(node(k)) for k in 1:nd])
    ce = [c[1] for c in cc]; cx = [c[2] for c in cc]
    if !radial_force                           # no radial force: k_R and its corrections are zero (k_R is 0/0 at e = 0)
        ce = [(v[1], v[2], 0.0) for v in ce]; cx = [(v[1], v[2], 0.0) for v in cx]
    end
    NormCorrection(log(3e-4), log(2e-3), cubic_spline(ld, ep), cubic_spline(ld, xp),
        ntuple(j -> cubic_spline(ld, [v[j] for v in ce]), 3), ntuple(j -> cubic_spline(ld, [v[j] for v in cx]), 3))
end

"""
    NormData

The norms of a one-point table at its nodes ld = ln d (d from d_min to the end of the adiabatic path): N_E, N_L, k_R, the
matching law below d_min (Nu, G, c) and the node values of the (e, x) correction (e_path, x_path, c_e (3), c_x (3)), or
`nothing` for an equatorial circular table. With the rates of the table it determines the FluxTable (`assemble_table`);
the precomputed norm table stores it for every grid point.
"""
struct NormData
    ld::Vector{Float64}
    NE::Vector{Float64}; NL::Vector{Float64}; kR::Vector{Float64}
    Nu::NTuple{2,Float64}; GN::NTuple{2,Float64}; cN::Float64
    corr::Union{Nothing,NTuple{8,Vector{Float64}}}     # e_path, x_path, c_e E/L/R, c_x E/L/R
    averages::Union{Nothing,NTuple{3,Vector{Float64}}} # a_E, a_Q, a_R (torus_norms), from which k_R follows with the rates
end
NormData(ld, NE, NL, kR, Nu, GN, cN, corr) = NormData(ld, NE, NL, kR, Nu, GN, cN, corr, nothing)

"The cheap part of a one-point table: separatrix constants, p_s(e) grid, rate splines and separatrix law."
function table_rates(a, e_s, x_s, d_nodes, F_nodes, F_u; separatrix=nothing, eg=nothing, pg=nothing, G_sep=nothing)
    eq = abs(x_s) == 1
    if separatrix === nothing
        ps = KG.kerr_geo_separatrix(a, e_s, x_s); Es, Ls, Qs = constants_pex(a, ps, e_s, x_s)
        sep = Dict{String,Any}("e_s" => e_s, "x_s" => x_s, "p_s" => ps, "E_s" => Es, "L_s" => Ls, "Q_s" => Qs)
    else                                       # reproduce an existing table: its separatrix constants and p_s(e) grid
        sep = separatrix
    end
    if eg === nothing
        eg = collect(range(max(e_s - 0.05, 0.0), e_s + 0.1; length=61)); pg = [KG.kerr_geo_separatrix(a, e, x_s) for e in eg]
    end
    xr = log.(Float64.(d_nodes)); rate = ntuple(k -> cubic_spline(xr, Float64[F[k] for F in F_nodes]), 3)
    Lj = -xr[1]; G = zeros(3); c = zeros(3)
    for k in 1:3
        F_u[k] == 0 && continue
        Fj = rate[k].c[4, 1]; sj = rate[k].c[3, 1]                     # value and slope dF/dln d at the first node
        G[k] = G_sep === nothing ? (F_u[k] - Fj)^2 / (-sj) : G_sep[k]; c[k] = G[k] / (F_u[k] - Fj) - Lj
    end
    (a=a, eq=eq, sep=sep, eg=eg, pg=pg, rate=rate, seplaw=SepLaw(Tuple(Float64.(F_u)), Tuple(G), Tuple(c)))
end

"The FluxTable of the rates `R` (`table_rates`) and the norms `N`."
function assemble_table(R, N::NormData; radial_force=true, file="", correction=nothing)
    ld = N.ld; L1 = -ld[1]; cN = N.cN; GN = N.GN
    normlaw = NormLaw(N.Nu, GN, (cN, cN))
    norm = (cubic_spline(ld, N.NE; left=-GN[1] / (L1 + cN)^2, right=:natural),
            cubic_spline(ld, N.NL; left=-GN[2] / (L1 + cN)^2, right=:natural),
            cubic_spline(ld, radial_force ? N.kR : zeros(length(ld)); left=0.0, right=:natural))
    corr = correction !== nothing ? correction : N.corr === nothing ? nothing : NormCorrection(log(3e-4), log(2e-3), cubic_spline(ld, N.corr[1]), cubic_spline(ld, N.corr[2]),
        ntuple(j -> cubic_spline(ld, N.corr[2+j]), 3), ntuple(j -> cubic_spline(ld, N.corr[5+j]), 3))
    FluxTable(R.a, R.eq, R.sep, R.eg, R.pg, R.rate, 0.05, norm, R.seplaw, normlaw, corr, file; averages=N.averages)
end

"The NormData of a FluxTable (node values of its splines)."
function NormData(tb::FluxTable)
    nodes(p) = vcat(p.c[4, :], p(p.x[end]))
    C = tb.correction
    corr = C === nothing ? nothing : (nodes(C.epath), nodes(C.xpath), nodes.(C.ce)..., nodes.(C.cx)...)
    NormData(copy(tb.norm[1].x), nodes(tb.norm[1]), nodes(tb.norm[2]), nodes(tb.norm[3]), tb.normlaw.Nu, tb.normlaw.G,
             tb.normlaw.c[1], corr, tb.averages)
end

"""
    build_flux_table(a, e_s, x_s, d_nodes, F_nodes, F_u; mu=1e-5, dmin=1e-4, dmax=0.3, nd=40, file="")

FluxTable of the separatrix point (a, e_s, x_s) from GSN fluxes `F_nodes` (one (F_E, F_L, F_Q) per node of the fixed-e
family at distances `d_nodes`) and the flux `F_u` of the unstable spherical orbit (see `gsn_fluxes`). `mu` enters only
the radial-force constant k_R, which is independent of it at linear order. k_R grows like 1/e^2 as e -> 0 (the radial
force is the only freedom left to fix <Lz'> and it acts through u_r^2 ~ e^2); `radial_force=false` sets it to zero, so
that Lz' follows from the mass shell alone, as on the e = 0 branch. `source(d, e)`, the fluxes of any orbit near the
separatrix (as `fluxes(FluxSlice, d, e)`), makes the adiabatic path and the torus averages use the fluxes of the orbit
itself instead of those of the fixed-e family.
"""
function build_flux_table(a, e_s, x_s, d_nodes, F_nodes, F_u; mu=1e-5, dmin=1e-4, dmax=0.3, nd=40, file="",
                          separatrix=nothing, eg=nothing, pg=nothing, G_sep=nothing, radial_force=true, source=nothing)
    R = table_rates(a, e_s, x_s, d_nodes, F_nodes, F_u; separatrix=separatrix, eg=eg, pg=pg, G_sep=G_sep)
    eq = R.eq; sep = R.sep; ps, Es, Ls, Qs = (Float64(sep[k]) for k in ("p_s", "E_s", "L_s", "Q_s"))
    flat = ntuple(k -> PPoly([log(dmin), log(dmax)], reshape([0.0, 0.0, 0.0, 1.0], 4, 1)), 3)   # norms 1 while the path is built
    tb0 = FluxTable(a, eq, sep, R.eg, R.pg, R.rate, 0.05, flat, R.seplaw, nothing, nothing, file)
    # norms on the path
    dd, path = adiabatic_path(tb0, dmin, dmax, nd; source=source); ld = log.(dd)
    if e_s == 0                                 # circular family: polar averages; N is even in e, so only the x correction
        tn = [circular_norms(a, eq, ps + dd[k], path[k]...) for k in 1:nd]
        corr = eq ? nothing : circular_x_correction(a, x_s, ps, dd, ld)
    else
        tn = fetch.([Threads.@spawn(torus_norms(tb0, mu, C...; source=source)) for C in path])   # nodes in parallel
        corr = norm_correction(tb0, mu, a, x_s, eq, dd, ld, path, tn, radial_force; source=source)
    end
    # matching law of the norms below d_min: shape on the unstable orbit at r_u
    ru = e_s == 0 ? ps : separatrix_energy(a, Ls, Qs, ps / (1 + e_s), Es)[2]    # e_s = 0: r_u is the ISSO (triple root)
    A, bzp, bzm = polar_amplitude(a, Es, Ls, Qs)
    if eq
        Tt, Tp = dt_dphi(a, Es, Ls, Qs, ru, 1.0); Nu = loss_profiles(ru, 0.0, pi / 2, 0.0, Tt, Tp)
    else
        sw = 0.0; s1 = 0.0; s2 = 0.0
        for j in 1:4096
            χ = 2pi * (j - 0.5) / 4096; z = A * sin(χ); χd = sqrt(max(bzp - bzm * sin(χ)^2, 0.0))
            Tt, Tp = dt_dphi(a, Es, Ls, Qs, ru, 1 - z^2)
            sE, sL = loss_profiles(ru, 0.0, acos(z), -A * cos(χ) * χd / sqrt(1 - z^2), Tt, Tp); w = Tt / χd
            sw += w; s1 += w * sE; s2 += w * sL
        end
        Nu = (s1 / sw, s2 / sw)
    end
    L1 = -ld[1]; cN = R.seplaw.c[1]
    GN = ((Nu[1] - tn[1].NE) * (L1 + cN), (Nu[2] - tn[1].NL) * (L1 + cN))
    av = e_s == 0 ? nothing : ([z.aE for z in tn], [z.aQ for z in tn], [z.aR for z in tn])
    N = NormData(ld, [z.NE for z in tn], [z.NL for z in tn], [z.kR for z in tn], Tuple(Float64.(Nu)), GN, cN, nothing, av)
    assemble_table(R, N; radial_force=radial_force, file=file, correction=corr)
end

_pp_dict(p::PPoly) = Dict("x" => p.x, "c" => [p.c[k, :] for k in 1:4])

"Write a FluxTable in the TOML layout that `FluxTable(file)` reads."
function write_flux_table(file, tb::FluxTable)
    D = Dict{String,Any}("a" => tb.a, "x0_table" => Float64(tb.separatrix["x_s"]),
        "rates" => Dict("blend_D" => tb.blend, "ppoly" => Dict("E" => _pp_dict(tb.rate[1]), "L" => _pp_dict(tb.rate[2]), "Q" => _pp_dict(tb.rate[3]))),
        "norms" => merge(Dict{String,Any}("ppoly" => Dict("NE" => _pp_dict(tb.norm[1]), "NL" => _pp_dict(tb.norm[2]), "kR" => _pp_dict(tb.norm[3]))),
                         tb.averages === nothing ? Dict{String,Any}() :
                         Dict{String,Any}("averages" => Dict("aE" => tb.averages[1], "aQ" => tb.averages[2], "aR" => tb.averages[3]))),
        "separatrix" => Dict("e" => tb.eg, "p_s" => tb.pg), "separatrix_orbit" => tb.separatrix)
    L = tb.seplaw; L === nothing || (D["sep_law"] = Dict("Fu" => collect(L.Fu), "G" => collect(L.G), "c" => collect(L.c), "d_join" => exp(tb.x1)))
    N = tb.normlaw; N === nothing || (D["norm_law"] = Dict("Nu" => collect(N.Nu), "G" => collect(N.G), "c" => collect(N.c), "d_join" => exp(tb.nx1)))
    C = tb.correction
    C === nothing || (D["norm_correction"] = Dict("dlo" => exp(C.xlo), "dhi" => exp(C.xhi), "ppoly" => Dict(
        "e_path" => _pp_dict(C.epath), "x_path" => _pp_dict(C.xpath), "dlnNE_de" => _pp_dict(C.ce[1]), "dlnNL_de" => _pp_dict(C.ce[2]),
        "dkR_de" => _pp_dict(C.ce[3]), "dlnNE_dx" => _pp_dict(C.cx[1]), "dlnNL_dx" => _pp_dict(C.cx[2]), "dkR_dx" => _pp_dict(C.cx[3]))))
    open(io -> TOML.print(io, D), file, "w")
    file
end
