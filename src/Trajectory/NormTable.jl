# The precomputed norms of the flux model (data/separatrix_norms.csv, data/separatrix_norms_laws.csv): for every (a, x)
# of the publication flux table and every e node of `flux_grid`, the NormData of its one-point table (N_E, N_L, k_R on
# the adiabatic path, the matching law below d_min and the (e, x) correction). `flux_grid(a, x)` interpolates them to
# (a, x) instead of building the tables (the torus averages take minutes per (a, x)).
#
# Interpolation, as the fluxes (SeparatrixFluxes.jl): x within a branch at each spin (barycentric on its Radau nodes),
# then a (barycentric in -ln(1 - a) prograde, sqrt(1 - a) retrograde, prograde patches split at A_BREAKS), with the
# a = 0 node from symmetry: at a = 0 the norms do not depend on x, so the a = 0 (x = 1) table is used with x_path = x and
# c_x = 0. Interpolated: ln N_E, ln N_L, k_R and the correction node by node (node k sits at
# ln d = ln d_min + (k - 1)/(nd - 1) (ln d_end - ln d_min)), ln d_end, ln Nu, G and c of the matching law.

const NORM_COLUMNS = ("NE", "NL", "kR", "e_path", "x_path", "ce_E", "ce_L", "ce_R", "cx_E", "cx_L", "cx_R")
const NORM_DMIN = 1e-4

"The norms of one grid table: d_end, the matching law and the node values (nd x 11, columns NORM_COLUMNS)."
struct NormNode
    dend::Float64
    Nu::NTuple{2,Float64}; GN::NTuple{2,Float64}; cN::Float64
    V::Matrix{Float64}
end

struct NormTable
    data::Dict{Char,Dict{Float64,Dict{Float64,Dict{Float64,NormNode}}}}   # branch => a => x => e_s
    es::Vector{Float64}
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
        node = NormNode(v[1], (v[2], v[3]), (v[4], v[5]), v[6], permutedims(reduce(hcat, rows[(br, a, x, e)])))
        get!(get!(get!(data, br, Dict()), a, Dict()), x, Dict())[e] = node
    end
    es = sort(collect(keys(data['P'][first(keys(data['P']))][first(keys(first(values(data['P']))))])))
    NormTable(data, es, String(file))
end

# the interpolated quantities of a node as one vector: ln d_end, ln Nu (2), G (2), c, then the columns (ln N_E, ln N_L, rest)
function _norm_vector(n::NormNode)
    W = copy(n.V); W[:, 1] .= log.(W[:, 1]); W[:, 2] .= log.(W[:, 2])
    vcat(log(n.dend), log.(collect(n.Nu)), collect(n.GN), n.cN, vec(W))
end
function _norm_node(v, nd)
    W = reshape(v[7:end], nd, length(NORM_COLUMNS)); W[:, 1] .= exp.(W[:, 1]); W[:, 2] .= exp.(W[:, 2])
    NormNode(exp(v[1]), (exp(v[2]), exp(v[3])), (v[4], v[5]), v[6], W)
end

"The interpolated NormNode of (a, x) at the e node e_s."
function norm_node(NT::NormTable, a, x, e_s; xmin=0.0)
    br = x >= 0 ? 'P' : 'R'
    As = sort(collect(keys(NT.data[br])))
    vals = map(As) do aa
        xs = sort(filter(xx -> abs(xx) >= xmin, collect(keys(NT.data[br][aa])))); V = [_norm_vector(NT.data[br][aa][xx][e_s]) for xx in xs]
        length(xs) == 1 ? V[1] : [barycentric(xs, [v[i] for v in V], x) for i in eachindex(V[1])]
    end
    z = NT.data['Z'][0.0][1.0][e_s]; nd = size(z.V, 1)
    Z = copy(z.V); Z[:, 5] .= x; Z[:, 9:11] .= 0.0                       # a = 0: x_path = x, no x dependence
    As = vcat(0.0, As); vals = vcat([_norm_vector(NormNode(z.dend, z.Nu, z.GN, z.cN, Z))], vals)
    P = a_patches(As, br); u = a_coordinate(a, br)
    _norm_node([P(u, k -> vals[k][i]) for i in eachindex(vals[1])], nd)
end

"NormData of a NormNode; e_s = 0 equatorial tables carry no correction."
function NormData(n::NormNode, e_s, x)
    nd = size(n.V, 1); ld = collect(range(log(NORM_DMIN), log(n.dend); length=nd))
    corr = (e_s == 0 && abs(x) == 1) ? nothing : ntuple(j -> n.V[:, 3+j], 8)
    NormData(ld, n.V[:, 1], n.V[:, 2], n.V[:, 3], n.Nu, n.GN, n.cN, corr)
end

"Whether (a, x) lies inside the spin range of the norm table's branch."
in_norm_table(NT::NormTable, a, x) = (br = x >= 0 ? 'P' : 'R'; 0 <= a <= maximum(keys(NT.data[br])) && abs(x) <= 1)
