# The flux model evaluated along the trajectory (the default of itp_trajectory): nothing is built beforehand.
#
# Fluxes (Eq. 15): the publication table at the osculating orbit, F(d, e) on the slice of (a, x_s) plus the first order in
#   x - x_s (slices at x_s +- h_x); d = p - p_s(e, x) with p_s linear in x - x_s. Past the separatrix (no bound osculating
#   orbit) d = 0 and e = e_unbound, the eccentricity of the trajectory's separatrix point.
#   Between d = 0 and the first node d_1 = 1e-4 the table has no data, and its polynomial in 1/(ln(1/d) + 5) is off there
#   (the deficit 1 - F/F_u by 1e-3 at d = 1e-6 and by tens of per cent at 1e-10). There the fluxes follow the whirl law of
#   Eq. (numerics_sep_law) through the two nodes, F = F_u - (F_u - F(d_1)) (l_1 + C)/(l + C), l = ln(1/d), with the
#   constant C of the radial period, the same as for the norms below (it reproduces the GSN nodes at d = 3e-4 to 3e-5).
#   Below d = 1e-5 the deficit is switched off towards F_u at d = 1e-7 (`whirl_onset`), where d is rounding.
# Norms (Eqs. 17-22): N_E, N_L and k_R are torus averages on the osculating orbit (`torus_average`), exact to the
#   quadrature error. They change by O(mu) per radial cycle, so they are not recomputed at every integrator step: they are
#   evaluated at the nodes of a lattice in (sigma, e) around the trajectory, each node once, when the trajectory first comes
#   near it, and interpolated in between (Catmull-Rom cubics, C^1). A trajectory touches a few hundred nodes (a fraction of
#   a millisecond each), and all its legs (the bisection of the anchor window, the backward and forward legs) share them.
#   The lattice lives in the model of one trajectory call.
#
#   sigma = 1/(ln(1/d) + 5), the d coordinate of the flux table: nodes sigma_1 + i h_sigma, sigma_1 that of d_1 = 1e-4,
#     the first node of the flux table off the separatrix, down to d_f ~ 1e-6. Closer to the separatrix the averages are
#     those of the whirl, N = N_u - G/(ln(1/d) + C) (cf. Eq. numerics_sep_law), with N_u the profile on the unstable
#     spherical orbit and (G, C) from the two innermost nodes; d <= 0 gives N_u. (The torus averages follow this law to
#     1e-6 for d < 1e-5.)
#     k_R keeps its d_1 value for d < d_1: it balances the Lz flux against the E and Q fluxes, and between d = 0 and its
#     first node the table does not resolve the three fluxes consistently enough for that (k_R from the interpolated
#     fluxes drifts like ln(1/d)).
#   e: nodes j h_e; the averages are even in e (node -j = node j). k_R ~ 1/e^2 as e -> 0, so e^2 k_R is interpolated, and
#     k_R is multiplied by S((e - e1)/(e2 - e1)): zero below e1, where Lz' follows from the mass shell alone as at e = 0.
#   x: first order in x - x_s at fixed (d, e), from the nodes' orbits at x_s +- h_x (each with its own separatrix and
#     fluxes).

mutable struct LiveFlux
    a::Float64; x_s::Float64; equatorial::Bool
    S::FluxSlice; Sup::FluxSlice; Sdn::FluxSlice     # slices at x_s and x_s +- hx
    dA::Union{Nothing,Array{Float64,3}}; dlnFu::Union{Nothing,Matrix{Float64}}   # x derivatives of the node values of S
    hx::Float64
    ps::PPoly; psx::PPoly                            # p_s(e) at x_s and its x derivative
    cs::PPoly                                        # d = c(e) sqrt(E_sep - E) next to the separatrix, at x_s
    e_unbound::Float64
    hσ::Float64; he::Float64
    imin::Int                                        # innermost sigma node, d_f ~ 1e-6
    law::Bool                                        # whirl law for the fluxes inside d_1 (false: the table's polynomial)
    wc::Dict{Int,Float64}                            # j => C of the whirl law
    e1::Float64; e2::Float64
    nodes::Array{Float64,3}                          # [:, i - imin + 1, j + 1]: ln N_E, ln N_L, e^2 k_R and their x derivatives; NaN = not yet evaluated
    whirl::Dict{Int,NTuple{2,Float64}}               # j => N_u (E, L) of the unstable orbit
    psep::Dict{NTuple{2,Int},Float64}                # (j, k) => p_s(e_j, x_s + k hx)
    evaluations::Int                                 # torus averages done
end

live_sigma(d) = d > 0 ? 1 / (log(1 / d) + 5) : 0.0
const LIVE_S1 = live_sigma(1e-4)                    # sigma of the first d node of the flux table
const LIVE_SMAX = 0.25                              # the lattice ends at d = e ~ 2.7 (the flux table at d = 1)
_node_sigma(tb, i) = LIVE_S1 + i * tb.hσ

"""
    LiveFlux(a, x; fluxes=default_fluxes(), hσ=0.002, he=0.01, e1=0.02, e2=0.05, law=true)

The flux model of spin a and inclination x evaluated along the trajectory (see the header of LiveNorms.jl): fluxes from
the publication table, norms from torus averages on a lattice with spacings `hσ` in sigma = 1/(ln(1/d) + 5) and `he` in e;
k_R is switched on between e1 and e2. `law=false` takes the table's own interpolation in d inside its first node.
"""
function LiveFlux(a, x; fluxes::SeparatrixFluxes=default_fluxes(), hσ=0.002, he=0.01, e1=0.02, e2=0.05, law=true)
    eq = abs(x) == 1; hx = eq ? 0.0 : min(1e-3, (1 - abs(x)) / 2)
    eg = collect(range(0.0, 0.96; length=97)); sep(xx) = [KG.kerr_geo_separatrix(a, e, xx) for e in eg]
    S = FluxSlice(fluxes, a, x); Sup = eq ? S : FluxSlice(fluxes, a, x + hx); Sdn = eq ? S : FluxSlice(fluxes, a, x - hx)
    imin = -round(Int, (LIVE_S1 - live_sigma(1e-6)) / hσ)
    ps = sep(x)
    LiveFlux(Float64(a), Float64(x), eq, S, Sup, Sdn, eq ? nothing : (Sup.A .- Sdn.A) ./ 2hx, eq ? nothing : (Sup.lnFu .- Sdn.lnFu) ./ 2hx, hx,
             cubic_spline(eg, ps), cubic_spline(eg, eq ? zeros(length(eg)) : (sep(x + hx) .- sep(x - hx)) ./ 2hx),
             cubic_spline(eg[2:end], [_sqrt_slope(a, ps[k], eg[k], x) for k in 2:length(eg)]),   # e = 0: no whirl
             0.0, hσ, he, imin, law, Dict{Int,Float64}(), e1, e2,
             fill(NaN, 6, ceil(Int, (LIVE_SMAX - LIVE_S1) / hσ) - imin + 4, ceil(Int, 1 / he) + 4), Dict{Int,NTuple{2,Float64}}(),
             Dict{NTuple{2,Int},Float64}(), 0)
end

with_unbound_e(tb::LiveFlux, e) = (tb.e_unbound = Float64(e); tb)

# x - x_s of the orbit with polar amplitude A = sqrt(z_-)
_dx(tb::LiveFlux, o, A, L) = (tb.equatorial || o === nothing) ? 0.0 : sign(L) * sqrt(max(1 - A^2, 0.0)) - tb.x_s

# d = p - p_s(e, x). Inside the first node of the flux table d comes from the energy offset instead: d = c(e) sqrt(E_sep - E)
# there (r_2 - r_3 ~ d, E_sep - E ~ (r_2 - r_3)^2). E_sep(Lz, Q), the top of the barrier (R = R_r = 0), is a well-conditioned
# solve, while the near double root r_2, r_3 of R carries an error of ~sqrt(eps) times the scale of R: d from the roots
# is rounding below ~1e-7 at e = 0.9, d from E_sep - E is good to ~1e-4 at d = 1e-6. Where E > E_sep the orbit is past
# the separatrix: d = 0.
function separatrix_distance(tb::LiveFlux, o, A, E, L, Q)
    o === nothing && return -1.0
    d = o.p - tb.ps(o.e) - tb.psx(o.e) * _dx(tb, o, A, L)
    d < D_NODES[2] || return d
    δ = barrier_energy(tb.a, E, L, Q, (o.r2 + o.r3) / 2) - E
    δ > 0 ? tb.cs(o.e) * sqrt(δ) : 0.0
end

# c(e) = d / sqrt(E_sep - E) at the separatrix point p_s(e, x), from the orbit at p_s + h
function _sqrt_slope(a, ps, e, x)
    h = 1e-5; E, L, Q = constants_pex(a, ps + h, e, x)
    h / sqrt(barrier_energy(a, E, L, Q, (ps + h) / (1 + e)) - E)
end

# The deficit of the whirl law is switched off below d = 1e-5, smoothly in ln d and fully at d = 1e-7. The law reaches F_u
# only like 1/ln(1/d) and would leave half of the deficit at the last bound orbit the arithmetic resolves (the bound or
# unbound verdict of the near double root r_2, r_3 is rounding up to d ~ 1e-7 at e = 0.9): a jump of the force there,
# across which an orbit that hovers on the unstable orbit chatters (1e4-1e5 integrator steps). An orbit spends a
# negligible time at d < 1e-5 unless it hovers there, and then F_u is its flux.
whirl_onset(d) = smoothstep(log(d / 1e-7) / log(100.0))

function fluxes(tb::LiveFlux, d, o, A, L)
    e = o === nothing ? tb.e_unbound : o.e; d1 = D_NODES[2]; w = NaN
    if tb.law && 0 < d < d1                       # the whirl law between d = 0 and the first node
        C = _whirl_C(tb, e); w = (log(1 / d1) + C) / (log(1 / d) + C) * whirl_onset(d)
    end
    slice_fluxes(tb.S, max(d, 0.0), e, tb.dA, tb.dlnFu, _dx(tb, o, A, L), w)
end

_node_e(tb::LiveFlux, j) = j == 0 ? 1e-4 : j * tb.he               # the e = 0 node just off the circular orbit
_psep(tb::LiveFlux, j, k) = get!(() -> KG.kerr_geo_separatrix(tb.a, _node_e(tb, j), tb.x_s + k * tb.hx), tb.psep, (j, k))

# the torus averages on the orbit (p_s(e, x) + d, e, x) with its own fluxes: ln N_E, ln N_L, e^2 k_R
function _orbit_average(tb::LiveFlux, S::FluxSlice, j, k, d)
    a = tb.a; e = _node_e(tb, j); x = tb.x_s + k * tb.hx; p = _psep(tb, j, k) + d
    E, L, Q = constants_pex(a, p, e, x)
    r1 = p / (1 - e); r2 = p / (1 + e)                               # the other two roots from Vieta (no eigenvalue noise)
    s = 2 / (1 - E^2) - r1 - r2; q = a^2 * Q / ((1 - E^2) * r1 * r2)
    r3 = (s + sqrt(max(s^2 - 4q, 0.0))) / 2; r4 = q / r3
    z = torus_average(a, tb.equatorial, 1.0, E, L, Q, fluxes(S, d, e); orbit=(p=p, e=e, r1=r1, r2=r2, r3=r3, r4=r4))
    tb.evaluations += 1
    (log(z.NE), log(z.NL), e^2 * z.kR)
end

# lattice node (i >= imin, j >= 0): the averages at (sigma_1 + i h_sigma, e_j, x_s) and their x derivatives at fixed
# (d, e); the k_R entries of the nodes inside d_1 (i < 0) are those of node 0
function _node(tb::LiveFlux, i, j)
    N = tb.nodes; I = i - tb.imin + 1; J = j + 1
    isnan(N[1, I, J]) || return ntuple(k -> N[k, I, J], 6)
    d = exp(5 - 1 / _node_sigma(tb, i))
    v = _orbit_average(tb, tb.S, j, 0, d)
    w = if tb.equatorial
        (v..., 0.0, 0.0, 0.0)
    else
        up = _orbit_average(tb, tb.Sup, j, 1, d); dn = _orbit_average(tb, tb.Sdn, j, -1, d)
        (v..., ntuple(k -> (up[k] - dn[k]) / (2 * tb.hx), 3)...)
    end
    i < 0 && (n0 = _node(tb, 0, j); w = (w[1], w[2], n0[3], w[4], w[5], n0[6]))
    for k in 1:6; N[k, I, J] = w[k]; end
    w
end

# N_u (E, L): the loss profiles on the unstable spherical orbit of the separatrix point (e_j, x_s)
function _whirl(tb::LiveFlux, j)
    get!(tb.whirl, j) do
        a = tb.a; e = j == 0 ? 0.0 : j * tb.he
        ps = j == 0 ? KG.kerr_geo_separatrix(a, 0.0, tb.x_s) : _psep(tb, j, 0); Es, Ls, Qs = constants_pex(a, ps, e, tb.x_s)
        ru = j == 0 ? ps : separatrix_energy(a, Ls, Qs, ps / (1 + e), Es)[2]     # e = 0: the ISSO (triple root)
        z = circular_norms(a, tb.equatorial, ru, Es, Ls, Qs)
        (z.NE, z.NL)
    end
end

# the node quantities of the e node j inside the innermost node: the whirl law through N_u and the two innermost nodes
function _whirl_column(tb::LiveFlux, j, σ)
    σf = _node_sigma(tb, tb.imin); n0 = _node(tb, tb.imin, j); Nu = _whirl(tb, j)
    σ <= 0 && return (log(Nu[1]), log(Nu[2]), n0[3], n0[4], n0[5], n0[6])
    n1 = _node(tb, tb.imin + 1, j); ℓ = 1 / σ - 5; ℓ0 = 1 / σf - 5; ℓ1 = 1 / (σf + tb.hσ) - 5
    lnN = ntuple(2) do k
        D0 = Nu[k] - exp(n0[k]); D1 = Nu[k] - exp(n1[k])               # deficits at nodes 0 and 1: D = G/(l + C)
        w = (D1 == D0 || D1 / (D1 - D0) <= 0) ? σ / σf : (D1 * (ℓ0 - ℓ1) / (D1 - D0)) / (ℓ + (D1 * ℓ1 - D0 * ℓ0) / (D0 - D1))
        log(Nu[k] - D0 * w * whirl_onset(exp(5 - 1 / σ)))
    end
    (lnN[1], lnN[2], n0[3], n0[4], n0[5], n0[6])
end

# C of the whirl law at the e node j, from the N_E of the two innermost nodes and N_u (NaN where there is no whirl: e -> 0)
function _whirl_Cnode(tb::LiveFlux, j)
    j = abs(j)
    haskey(tb.wc, j) && return tb.wc[j]
    σf = _node_sigma(tb, tb.imin); ℓ0 = 1 / σf - 5; ℓ1 = 1 / (σf + tb.hσ) - 5; Nu = _whirl(tb, j)[1]
    D0 = Nu - exp(_node(tb, tb.imin, j)[1]); D1 = Nu - exp(_node(tb, tb.imin + 1, j)[1])
    C = (D1 * ℓ1 - D0 * ℓ0) / (D0 - D1)
    tb.wc[j] = (isfinite(C) && C > 0 && abs(D0) > 1e-6 * Nu) ? C : NaN
end

function _whirl_C(tb::LiveFlux, e)
    u = e / tb.he; j = floor(Int, u)
    catmull_rom(_whirl_Cnode(tb, j - 1), _whirl_Cnode(tb, j), _whirl_Cnode(tb, j + 1), _whirl_Cnode(tb, j + 2), u - j)
end

"Catmull-Rom cubic through y1, y2 (values at t = 0, 1) with neighbours y0, y3."
catmull_rom(y0, y1, y2, y3, t) = y1 + t * ((y2 - y0) / 2 + t * ((y0 - 2.5y1 + 2y2 - y3 / 2) + t * (1.5 * (y1 - y2) + (y3 - y0) / 2)))

# the node quantities of the e node j at sigma
function _column(tb::LiveFlux, j, σ)
    j = abs(j)                                                        # even in e
    σf = _node_sigma(tb, tb.imin)
    σ < σf && return _whirl_column(tb, j, σ)
    u = (min(σ, LIVE_SMAX) - LIVE_S1) / tb.hσ; i = max(floor(Int, u), tb.imin); t = u - i
    y0 = i == tb.imin ? _whirl_column(tb, j, σf - tb.hσ) : _node(tb, i - 1, j)
    y1 = _node(tb, i, j); y2 = _node(tb, i + 1, j); y3 = _node(tb, i + 2, j)
    v = ntuple(k -> catmull_rom(y0[k], y1[k], y2[k], y3[k], t), 6)
    σ < LIVE_S1 ? (v[1], v[2], y1[3], v[4], v[5], y1[6]) : v             # k_R of d_1 inside d_1 (the nodes there carry it)
end

function norms(tb::LiveFlux, d, o, A, L)
    e = o === nothing ? tb.e_unbound : o.e; dx = _dx(tb, o, A, L); σ = live_sigma(d)
    u = e / tb.he; j = floor(Int, u); t = u - j
    # the stencil needs the nodes up to (j + 2) h_e < 1: a larger e is an osculating orbit close to unbound (E -> 1), which
    # the history of a highly eccentric orbit reaches when mu is large (E grows by O(mu) per cycle backwards)
    (j + 2) * tb.he < 1 || throw(DomainError(e, "the osculating eccentricity reached e = $(round(e; digits=4)) (d = $(round(d; sigdigits=3))): the orbit is close to unbound, beyond the flux model (e < $(1 - 2tb.he)). The mass ratio is too large for this orbit: reduce mu or n_back."))
    c0 = _column(tb, j - 1, σ); c1 = _column(tb, j, σ); c2 = _column(tb, j + 1, σ); c3 = _column(tb, j + 2, σ)
    v = ntuple(k -> catmull_rom(c0[k], c1[k], c2[k], c3[k], t), 6)
    kR = e <= tb.e1 ? 0.0 : smoothstep((e - tb.e1) / (tb.e2 - tb.e1)) * (v[3] + v[6] * dx) / e^2
    (exp(v[1] + v[4] * dx), exp(v[2] + v[5] * dx), kR)
end
