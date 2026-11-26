# Orbit-averaged fluxes and force normalisations along the transition, read from a table file.
#
# One table belongs to one separatrix point (a, e_s, x_s). Every quantity is a function of the distance to the separatrix
# d = p - p_s(e) of the osculating orbit, stored as a cubic spline in ln d (SciPy PPoly layout):
#   [rates]  F_E, F_L, F_Q(d): GSN orbit-averaged fluxes (infinity + horizon) per unit mass ratio, BL time;
#   [norms]  N_E, N_L, k_R(d): torus averages of the loss profiles and the radial-force constant of Eq. (25),
#            computed on the adiabatic path that reaches (e_s, x_s).
# Below the first rate node (the whirl) the fluxes follow F = F_u - G/(ln(1/d) + c), which reaches the flux F_u of the
# unstable spherical orbit at d -> 0 ([sep_law]); the norms follow the same law ([norm_law]). Beyond the last node the
# splines are continued with a tanh of width blend_D. [norm_correction] adds the first-order dependence of the norms on
# (e, x) off the adiabatic path. Tables without these optional blocks behave as before they existed.

"SciPy PPoly: S(x) = sum_k c[k, i] (x - x_i)^(4 - k), k = 1..4, on [x_i, x_(i+1)]; extrapolates with the end pieces."
struct PPoly
    x::Vector{Float64}
    c::Matrix{Float64}
end
PPoly(d::AbstractDict) = (x = Float64.(d["x"]); c = d["c"]; PPoly(x, [Float64(c[k][i]) for k in 1:4, i in 1:length(x)-1]))
function (p::PPoly)(x::Real)
    i = clamp(searchsortedlast(p.x, x), 1, length(p.x) - 1); h = x - p.x[i]
    p.c[4, i] + h * (p.c[3, i] + h * (p.c[2, i] + h * p.c[1, i]))
end
slope(p::PPoly, i, h) = p.c[3, i] + h * (2p.c[2, i] + 3h * p.c[1, i])

"F_k(d) = Fu_k - G_k / (ln(1/d) + c_k) for k = E, L, Q; d <= 0 (no bound orbit) gives Fu_k."
struct SepLaw
    Fu::NTuple{3,Float64}; G::NTuple{3,Float64}; c::NTuple{3,Float64}
end
"N_k(d) = Nu_k - G_k / (ln(1/d) + c_k) for k = E, L; d <= 0 gives Nu_k (the profile on the unstable orbit)."
struct NormLaw
    Nu::NTuple{2,Float64}; G::NTuple{2,Float64}; c::NTuple{2,Float64}
end
"ln N(d, e, x) = ln N_path(d) + w(d) [c_e(d) (e - e_path(d)) + c_x(d) (x - x_path(d))] for N_E, N_L; additive for k_R."
struct NormCorrection
    xlo::Float64; xhi::Float64
    epath::PPoly; xpath::PPoly
    ce::NTuple{3,PPoly}; cx::NTuple{3,PPoly}
end

struct FluxTable
    a::Float64
    equatorial::Bool
    separatrix::Dict{String,Any}          # e_s, x_s, p_s, E_s, L_s, Q_s
    eg::Vector{Float64}; pg::Vector{Float64}   # p_s(e) near e_s, for d of the osculating orbit
    rate::NTuple{3,PPoly}
    blend::Float64
    x1::Float64; xN::Float64              # first and last ln d of the rate nodes
    f1::NTuple{3,Float64}; d1::NTuple{3,Float64}; fN::NTuple{3,Float64}; dN::NTuple{3,Float64}
    norm::NTuple{3,PPoly}
    nx1::Float64; nxN::Float64
    seplaw::Union{Nothing,SepLaw}
    normlaw::Union{Nothing,NormLaw}
    correction::Union{Nothing,NormCorrection}
    file::String
    averages::Union{Nothing,NTuple{3,Vector{Float64}}}   # node values of the torus averages a_E, a_Q, a_R that k_R is made of
end

_t3(v) = (Float64(v[1]), Float64(v[2]), Float64(v[3]))
_t2(v) = (Float64(v[1]), Float64(v[2]))

"""
    FluxTable(file)

Read a table file (TOML: `a`, `x0_table`, `[rates]`, `[norms]`, `[separatrix]`, `[separatrix_orbit]` and the optional
`[sep_law]`, `[norm_law]`, `[norm_correction]`).
"""
function FluxTable(file::AbstractString)
    T = TOML.parsefile(file)
    R = T["rates"]
    rate = (PPoly(R["ppoly"]["E"]), PPoly(R["ppoly"]["L"]), PPoly(R["ppoly"]["Q"]))
    N = T["norms"]
    norm = (PPoly(N["ppoly"]["NE"]), PPoly(N["ppoly"]["NL"]), PPoly(N["ppoly"]["kR"]))
    seplaw = haskey(T, "sep_law") ? SepLaw(_t3(T["sep_law"]["Fu"]), _t3(T["sep_law"]["G"]), _t3(T["sep_law"]["c"])) : nothing
    normlaw = haskey(T, "norm_law") ? NormLaw(_t2(T["norm_law"]["Nu"]), _t2(T["norm_law"]["G"]), _t2(T["norm_law"]["c"])) : nothing
    correction = nothing
    if haskey(T, "norm_correction")
        C = T["norm_correction"]; P = C["ppoly"]
        correction = NormCorrection(log(Float64(C["dlo"])), log(Float64(C["dhi"])), PPoly(P["e_path"]), PPoly(P["x_path"]),
            (PPoly(P["dlnNE_de"]), PPoly(P["dlnNL_de"]), PPoly(P["dkR_de"])), (PPoly(P["dlnNE_dx"]), PPoly(P["dlnNL_dx"]), PPoly(P["dkR_dx"])))
    end
    FluxTable(Float64(T["a"]), abs(Float64(T["x0_table"])) == 1, T["separatrix_orbit"],
        Float64.(T["separatrix"]["e"]), Float64.(T["separatrix"]["p_s"]), rate, Float64(R["blend_D"]),
        norm, seplaw, normlaw, correction, String(file);
        averages=haskey(N, "averages") ? (Float64.(N["averages"]["aE"]), Float64.(N["averages"]["aQ"]), Float64.(N["averages"]["aR"])) : nothing)
end

"Table from its parts; the end values and slopes of the rate splines are derived here."
function FluxTable(a, equatorial, separatrix, eg, pg, rate::NTuple{3,PPoly}, blend, norm::NTuple{3,PPoly}, seplaw, normlaw,
                   correction, file; averages=nothing)
    x = rate[1].x; n = length(x); h = x[n] - x[n-1]
    FluxTable(a, equatorial, separatrix, eg, pg, rate, blend, x[1], x[n],
        ntuple(k -> rate[k].c[4, 1], 3), ntuple(k -> rate[k].c[3, 1], 3),
        ntuple(k -> rate[k](x[n]), 3), ntuple(k -> slope(rate[k], n - 1, h), 3),
        norm, norm[1].x[1], norm[1].x[end], seplaw, normlaw, correction, file, averages)
end

"p_s(e), linear in the table's e grid."
function separatrix_p(tb::FluxTable, e)
    i = clamp(searchsortedlast(tb.eg, e), 1, length(tb.eg) - 1)
    tb.pg[i] + (e - tb.eg[i]) / (tb.eg[i+1] - tb.eg[i]) * (tb.pg[i+1] - tb.pg[i])
end

"d = p - p_s(e) of the osculating orbit o (from `osculating_orbit`); -1 when there is no bound orbit."
separatrix_distance(tb::FluxTable, o) = o === nothing ? -1.0 : o.p - separatrix_p(tb, o.e)

function _rate(tb::FluxTable, k, x)
    if x < tb.x1
        tb.seplaw === nothing && return tb.f1[k] + tb.d1[k] * tb.blend * tanh((x - tb.x1) / tb.blend)
        return tb.seplaw.Fu[k] - tb.seplaw.G[k] / (tb.seplaw.c[k] - x)     # ln(1/d) = -x
    end
    x > tb.xN && return tb.fN[k] + tb.dN[k] * tb.blend * tanh((x - tb.xN) / tb.blend)
    tb.rate[k](x)
end

"""
    fluxes(tb, d) -> (F_E, F_L, F_Q)

Orbit-averaged losses per unit mass ratio at separatrix distance d (BL time).
"""
function fluxes(tb::FluxTable, d)
    if d <= 0
        tb.seplaw === nothing && return ntuple(k -> tb.f1[k] - tb.d1[k] * tb.blend, 3)
        return tb.seplaw.Fu
    end
    x = log(d)
    ntuple(k -> _rate(tb, k, x), 3)
end

"The fluxes of a one-point table do not depend on the eccentricity of the osculating orbit o."
fluxes(tb::FluxTable, d, o) = fluxes(tb, d)

"""
    norms(tb, d, o, A, Lz) -> (N_E, N_L, k_R)

Normalisations of the loss profiles on the osculating orbit o at distance d; A = sqrt(z_-) gives x of the orbit.
"""
function norms(tb::FluxTable, d, o, A, L)
    nl = tb.normlaw
    if nl !== nothing && (d <= 0 || log(d) < tb.nx1)
        kR = tb.norm[3](tb.nx1)                 # k_R multiplies u_r, which vanishes on the whirl: first-node value
        d <= 0 && return (nl.Nu[1], nl.Nu[2], kR)
        ℓ = -log(d)
        return (nl.Nu[1] - nl.G[1] / (ℓ + nl.c[1]), nl.Nu[2] - nl.G[2] / (ℓ + nl.c[2]), kR)
    end
    x = d > 0 ? log(max(d, 1e-4)) : tb.nx1
    x = min(x, tb.nxN)
    NE, NL, kR = tb.norm[1](x), tb.norm[2](x), tb.norm[3](x)
    C = tb.correction
    (C === nothing || o === nothing) && return (NE, NL, kR)
    w = smoothstep((x - C.xlo) / (C.xhi - C.xlo))
    w == 0.0 && return (NE, NL, kR)
    de = o.e - C.epath(x)
    dx = tb.equatorial ? 0.0 : sign(L) * sqrt(max(1 - A^2, 0.0)) - C.xpath(x)
    (NE * exp(w * (C.ce[1](x) * de + C.cx[1](x) * dx)), NL * exp(w * (C.ce[2](x) * de + C.cx[2](x) * dx)),
     kR + w * (C.ce[3](x) * de + C.cx[3](x) * dx))
end
