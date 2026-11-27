# The flux model evaluated along the trajectory (the default of itp_trajectory): nothing is built beforehand.
#
# Fluxes (Eq. 16): the publication table at the osculating orbit, F(d, e) on the slice of (a, x_s) plus the first order in
#   x - x_s (slices at x_s +- h_x); d = p - p_s(e, x) with p_s linear in x - x_s. Past the separatrix (no bound osculating
#   orbit) d = 0 and e = e_unbound, the eccentricity of the trajectory's separatrix point.
# Norms (Eqs. 21-25): N_E, N_L and k_R are torus averages on the osculating orbit (`torus_average`), exact to the
#   quadrature error. They change by O(mu) per radial cycle, so they are not recomputed at every integrator step: they are
#   evaluated at the nodes of a lattice in (sigma, e) around the trajectory, each node once, when the trajectory first comes
#   near it, and interpolated in between (Catmull-Rom cubics, C^1). A trajectory touches a few hundred nodes (a fraction of
#   a millisecond each), and all its legs (the bisection of the anchor window, the backward and forward legs) share them.
#   The lattice lives in the model of one trajectory call.
#
#   sigma = 1/(ln(1/d) + 5), the d coordinate of the flux table: nodes sigma_f + i h_sigma, sigma_f that of d_f = 1e-6.
#     Closer to the separatrix the averages are those of the whirl, N = N_u - G/(ln(1/d) + C) (cf. Eq. numerics_sep_law),
#     with N_u the profile on the unstable spherical orbit and (G, C) from the two innermost nodes; d <= 0 gives N_u.
#     k_R keeps its d_f value there (it multiplies u_r, which vanishes on the whirl).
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
    e_unbound::Float64
    hσ::Float64; he::Float64
    e1::Float64; e2::Float64
    nodes::Dict{NTuple{2,Int},NTuple{6,Float64}}     # (i, j) => ln N_E, ln N_L, e^2 k_R and their x derivatives
    whirl::Dict{Int,NTuple{2,Float64}}               # j => N_u (E, L) of the unstable orbit
    psep::Dict{NTuple{2,Int},Float64}                # (j, k) => p_s(e_j, x_s + k hx)
    evaluations::Int                                 # torus averages done
end

const LIVE_DF = 1e-6
live_sigma(d) = d > 0 ? 1 / (log(1 / d) + 5) : 0.0
const LIVE_SF = live_sigma(LIVE_DF)

"""
    LiveFlux(a, x; fluxes=default_fluxes(), hσ=0.0025, he=0.01, e1=0.02, e2=0.05)

The flux model of spin a and inclination x evaluated along the trajectory (see the header of LiveNorms.jl): fluxes from
the publication table, norms from torus averages on a lattice with spacings `hσ` in sigma = 1/(ln(1/d) + 5) and `he` in e;
k_R is switched on between e1 and e2.
"""
function LiveFlux(a, x; fluxes::SeparatrixFluxes=default_fluxes(), hσ=0.0025, he=0.01, e1=0.02, e2=0.05)
    eq = abs(x) == 1; hx = eq ? 0.0 : min(1e-3, (1 - abs(x)) / 2)
    eg = collect(range(0.0, 0.96; length=97)); sep(xx) = [KG.kerr_geo_separatrix(a, e, xx) for e in eg]
    S = FluxSlice(fluxes, a, x); Sup = eq ? S : FluxSlice(fluxes, a, x + hx); Sdn = eq ? S : FluxSlice(fluxes, a, x - hx)
    LiveFlux(Float64(a), Float64(x), eq, S, Sup, Sdn, eq ? nothing : (Sup.A .- Sdn.A) ./ 2hx, eq ? nothing : (Sup.lnFu .- Sdn.lnFu) ./ 2hx, hx,
             cubic_spline(eg, sep(x)), cubic_spline(eg, eq ? zeros(length(eg)) : (sep(x + hx) .- sep(x - hx)) ./ 2hx),
             0.0, hσ, he, e1, e2, Dict{NTuple{2,Int},NTuple{6,Float64}}(), Dict{Int,NTuple{2,Float64}}(),
             Dict{NTuple{2,Int},Float64}(), 0)
end

with_unbound_e(tb::LiveFlux, e) = (tb.e_unbound = Float64(e); tb)

# x - x_s of the orbit with polar amplitude A = sqrt(z_-)
_dx(tb::LiveFlux, o, A, L) = (tb.equatorial || o === nothing) ? 0.0 : sign(L) * sqrt(max(1 - A^2, 0.0)) - tb.x_s

separatrix_distance(tb::LiveFlux, o, A, L) = o === nothing ? -1.0 : o.p - tb.ps(o.e) - tb.psx(o.e) * _dx(tb, o, A, L)

fluxes(tb::LiveFlux, d, o, A, L) = slice_fluxes(tb.S, max(d, 0.0), o === nothing ? tb.e_unbound : o.e, tb.dA, tb.dlnFu, _dx(tb, o, A, L))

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

# lattice node (i >= 0, j >= 0): the averages at (sigma_f + i h_sigma, e_j, x_s) and their x derivatives at fixed (d, e)
function _node(tb::LiveFlux, i, j)
    get!(tb.nodes, (i, j)) do
        d = exp(5 - 1 / (LIVE_SF + i * tb.hσ))
        v = _orbit_average(tb, tb.S, j, 0, d)
        tb.equatorial && return (v..., 0.0, 0.0, 0.0)
        up = _orbit_average(tb, tb.Sup, j, 1, d); dn = _orbit_average(tb, tb.Sdn, j, -1, d)
        (v..., ntuple(k -> (up[k] - dn[k]) / (2 * tb.hx), 3)...)
    end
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

# the node quantities of the e node j closer to the separatrix than sigma_f: the whirl law through N_u and nodes 0, 1
function _whirl_column(tb::LiveFlux, j, σ)
    n0 = _node(tb, 0, j); Nu = _whirl(tb, j)
    σ <= 0 && return (log(Nu[1]), log(Nu[2]), n0[3], n0[4], n0[5], n0[6])
    n1 = _node(tb, 1, j); ℓ = 1 / σ - 5; ℓ0 = 1 / LIVE_SF - 5; ℓ1 = 1 / (LIVE_SF + tb.hσ) - 5
    lnN = ntuple(2) do k
        D0 = Nu[k] - exp(n0[k]); D1 = Nu[k] - exp(n1[k])               # deficits at nodes 0 and 1: D = G/(l + C)
        w = (D1 == D0 || D1 / (D1 - D0) <= 0) ? σ / LIVE_SF : (D1 * (ℓ0 - ℓ1) / (D1 - D0)) / (ℓ + (D1 * ℓ1 - D0 * ℓ0) / (D0 - D1))
        log(Nu[k] - D0 * w)
    end
    (lnN[1], lnN[2], n0[3], n0[4], n0[5], n0[6])
end

"Catmull-Rom cubic through y1, y2 (values at t = 0, 1) with neighbours y0, y3."
catmull_rom(y0, y1, y2, y3, t) = y1 + t * ((y2 - y0) / 2 + t * ((y0 - 2.5y1 + 2y2 - y3 / 2) + t * (1.5 * (y1 - y2) + (y3 - y0) / 2)))

# the node quantities of the e node j at sigma
function _column(tb::LiveFlux, j, σ)
    j = abs(j)                                                        # even in e
    σ < LIVE_SF && return _whirl_column(tb, j, σ)
    u = (σ - LIVE_SF) / tb.hσ; i = floor(Int, u); t = u - i
    y0 = i == 0 ? _whirl_column(tb, j, LIVE_SF - tb.hσ) : _node(tb, i - 1, j)
    y1 = _node(tb, i, j); y2 = _node(tb, i + 1, j); y3 = _node(tb, i + 2, j)
    ntuple(k -> catmull_rom(y0[k], y1[k], y2[k], y3[k], t), 6)
end

function norms(tb::LiveFlux, d, o, A, L)
    e = o === nothing ? tb.e_unbound : o.e; dx = _dx(tb, o, A, L); σ = live_sigma(d)
    u = e / tb.he; j = floor(Int, u); t = u - j
    c0 = _column(tb, j - 1, σ); c1 = _column(tb, j, σ); c2 = _column(tb, j + 1, σ); c3 = _column(tb, j + 2, σ)
    v = ntuple(k -> catmull_rom(c0[k], c1[k], c2[k], c3[k], t), 6)
    kR = e <= tb.e1 ? 0.0 : smoothstep((e - tb.e1) / (tb.e2 - tb.e1)) * (v[3] + v[6] * dx) / e^2
    (exp(v[1] + v[4] * dx), exp(v[2] + v[5] * dx), kR)
end
