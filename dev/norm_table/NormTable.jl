# The precomputed norms of the flux model (data/separatrix_norms.csv, data/separatrix_norms_laws.csv): for every (a, x)
# of the publication flux table and every e node of `flux_grid`, the NormData of its one-point table (N_E, N_L, the
# torus averages a_E, a_Q, a_R on the adiabatic path, the matching law below d_min and the (e, x) correction).
# `flux_grid(a, x)` interpolates them to (a, x) instead of building the tables (the torus averages take minutes).
#
# Interpolation, as the fluxes (SeparatrixFluxes.jl): x within a branch at each spin, then a (barycentric in -ln(1 - a)
# prograde, sqrt(1 - a) retrograde, prograde patches split at A_BREAKS), with the a = 0 node from symmetry (at a = 0 the
# norms do not depend on x: the a = 0, x = 1 table with x_path = x and c_x = 0). Node k of a table sits at
# ln d = ln d_min + (k - 1)/(nd - 1) (ln d_end - ln d_min); the nodes are interpolated one by one.
# Interpolated quantities: ln N_E, ln N_L, a_E, a_Q, 1/a_R, the correction, ln d_end, ln Nu, G, c. k_R is not
# interpolated: it is a ratio, k_R = (r_L + (r_E/N_E) a_E + (r_Q/N_L) a_Q) / (2 (r_E/N_E) a_R), steep where a_R is large,
# and it is recomputed from the interpolated averages with the rates of the flux table at (d, e_path) of each node.
#
# Where the torus averages are singular. On retrograde orbits R_L = dR/dLz = -2r (2aE + Lz (r - 2)) vanishes at
# r_0 = 2 - 2aE/Lz, which moves into the orbit as x -> 0 (near-polar orbits): there Lz' of the mass shell (Eq. 24) and the
# averages with 1/R_L have a pole. Grid tables with r_0 >= SINGULAR_RATIO r_p (r_p the pericentre of the separatrix
# orbit) are left out of the x interpolation; for a target (a, x) inside that zone, and for an e node whose grid tables
# end before d_max (the e_s = 0.9 paths of high prograde spins that reach E = 1), flux_grid builds the table itself.

const NORM_COLUMNS = ("NE", "NL", "kR", "e_path", "x_path", "ce_E", "ce_L", "ce_R", "cx_E", "cx_L", "cx_R", "aE", "aQ", "aR")
const NORM_DMIN = 1e-4
const SINGULAR_RATIO = 0.8

"The norms of one grid table: d_end, the matching law, r_0/r_p and the node values (nd x 14, columns NORM_COLUMNS)."
struct NormNode
    dend::Float64
    Nu::NTuple{2,Float64}; GN::NTuple{2,Float64}; cN::Float64
    ratio::Float64
    V::Matrix{Float64}
end

struct NormTable
    data::Dict{Char,Dict{Float64,Dict{Float64,Dict{Float64,NormNode}}}}   # branch => a => x => e_s
    es::Vector{Float64}
    dmax::Float64
    file::String
end

default_norm_file() = joinpath(dirname(dirname(@__DIR__)), "data", "separatrix_norms.csv")

function NormTable(file::AbstractString=default_norm_file())
    key(f) = (f[1][1], parse(Float64, f[2]), parse(Float64, f[3]), parse(Float64, f[4]))
    rows = Dict{NTuple{4,Any},Vector{Vector{Float64}}}()
    for line in eachline(file)
        (startswith(line, '#') || startswith(line, "branch")) && continue
        f = split(line, ','); push!(get!(rows, key(f), Vector{Float64}[]), parse.(Float64, f[7:end]))   # f[5] = k, f[6] = ln d
    end
    data = Dict{Char,Dict{Float64,Dict{Float64,Dict{Float64,NormNode}}}}()
    for line in eachline(replace(file, ".csv" => "_laws.csv"))
        (startswith(line, '#') || startswith(line, "branch")) && continue
        f = split(line, ','); br, a, x, e = key(f); v = parse.(Float64, f[5:end])
        node = NormNode(v[1], (v[2], v[3]), (v[4], v[5]), v[6], v[7], permutedims(reduce(hcat, rows[(br, a, x, e)])))
        get!(get!(get!(data, br, Dict()), a, Dict()), x, Dict())[e] = node
    end
    P = data['P']; es = sort(collect(keys(first(values(first(values(P)))))))
    NormTable(data, es, maximum(n.dend for A in values(P) for X in values(A) for n in values(X)), String(file))
end

# the interpolated quantities as one vector: ln d_end, ln Nu (2), G (2), c, then the columns (ln N_E, ln N_L, 1/a_R)
function _norm_vector(n::NormNode)
    W = copy(n.V); W[:, 1] .= log.(W[:, 1]); W[:, 2] .= log.(W[:, 2]); W[:, 14] .= [r == 0 ? 0.0 : 1 / r for r in W[:, 14]]
    vcat(log(n.dend), log.(collect(n.Nu)), collect(n.GN), n.cN, vec(W))
end
function _norm_node(v, nd)
    W = reshape(v[7:end], nd, length(NORM_COLUMNS)); W[:, 1] .= exp.(W[:, 1]); W[:, 2] .= exp.(W[:, 2])
    W[:, 14] .= [r == 0 ? 0.0 : 1 / r for r in W[:, 14]]
    NormNode(exp(v[1]), (exp(v[2]), exp(v[3])), (v[4], v[5]), v[6], NaN, W)
end

# interpolation through (xs, ys) at x: barycentric polynomial or (method = :spline) not-a-knot cubic spline
_interp(xs, ys, x, method) = length(xs) == 1 ? ys[1] : method === :spline && length(xs) >= 4 ? cubic_spline(xs, ys)(x) : barycentric(xs, ys, x)

"""
    norm_node(NT, a, x, e_s; ratio=SINGULAR_RATIO, xmethod=:poly) -> NormNode or nothing

The interpolated norms of (a, x) at the e node e_s; `nothing` when a grid table that would enter ends before d_max.
"""
function norm_node(NT::NormTable, a, x, e_s; ratio=SINGULAR_RATIO, xmethod=:poly)
    br = x >= 0 ? 'P' : 'R'
    As = sort(collect(keys(NT.data[br])))
    vals = Vector{Vector{Float64}}(undef, length(As))
    for (j, aa) in enumerate(As)
        X = NT.data[br][aa]
        xs = sort(filter(xx -> X[xx][e_s].ratio < ratio, collect(keys(X))))
        any(xx -> X[xx][e_s].dend < NT.dmax - 1e-6, xs) && return nothing
        V = [_norm_vector(X[xx][e_s]) for xx in xs]
        vals[j] = [_interp(xs, [v[i] for v in V], x, xmethod) for i in eachindex(V[1])]
    end
    z = NT.data['Z'][0.0][1.0][e_s]; nd = size(z.V, 1)
    Z = copy(z.V); Z[:, 5] .= x; Z[:, 9:11] .= 0.0                       # a = 0: x_path = x, no x dependence
    As = vcat(0.0, As); vals = vcat([_norm_vector(NormNode(z.dend, z.Nu, z.GN, z.cN, 0.0, Z))], vals)
    P = a_patches(As, br); u = a_coordinate(a, br)
    _norm_node([P(u, k -> vals[k][i]) for i in eachindex(vals[1])], nd)
end

"""
    NormData(n::NormNode, e_s, x, S::FluxSlice) -> NormData

The NormData of an interpolated node, with k_R recomputed from the averages and the rates S(d, e_path) at each node
(equatorial circular tables carry no correction; e_s = 0 tables have k_R = 0).
"""
function NormData(n::NormNode, e_s, x, S)
    nd = size(n.V, 1); ld = collect(range(log(NORM_DMIN), log(n.dend); length=nd))
    corr = (e_s == 0 && abs(x) == 1) ? nothing : ntuple(j -> n.V[:, 3+j], 8)
    kR = zeros(nd)
    if e_s > 0
        for k in 1:nd
            FE, FL, FQ = fluxes(S, exp(ld[k]), n.V[k, 4]); NE, NL, aE, aQ, aR = n.V[k, 1], n.V[k, 2], n.V[k, 12], n.V[k, 13], n.V[k, 14]
            kR[k] = (-FL - (FE / NE) * aE - (abs(x) == 1 ? 0.0 : (FQ / NL) * aQ)) / (-2FE / NE * aR)
        end
    end
    NormData(ld, n.V[:, 1], n.V[:, 2], kR, n.Nu, n.GN, n.cN, corr, (n.V[:, 12], n.V[:, 13], n.V[:, 14]))
end

"r_0/r_p of the separatrix orbit (a, e_s, x): where R_L vanishes relative to the pericentre (see the header)."
function singular_ratio(a, e_s, x)
    p = KG.kerr_geo_separatrix(a, e_s, x); E, L, _ = constants_pex(a, p, e_s, x)
    (2 - 2a * E / L) / (p / (1 + e_s))
end

"Whether (a, x) lies inside the spin range of the norm table's branch."
in_norm_table(NT::NormTable, a, x) = (br = x >= 0 ? 'P' : 'R'; 0 <= a <= maximum(keys(NT.data[br])) && abs(x) <= 1)
