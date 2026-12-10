# The publication table of orbit-averaged GSN fluxes near the separatrix (separatrix_fluxes.csv next to this file: the
# totals, infinity + horizon, on the grid nodes, `branch,a,x,e,d,Edot,Ldot,Qdot,tol`, losses positive; the raw GSN points
# and the validation set are published separately) and its interpolation.
#
# Grid: prograde (x > 0) and retrograde (x < 0) branches plus a = 0 (x = 1, other x by symmetry); per spin 7 or 12 Radau
# nodes in x; Chebyshev-Lobatto nodes in sqrt(e) on two patches, [0, 0.700067] (10 nodes) and [0.700067, 0.9] (4 nodes);
# prograde spins Lobatto in -ln(1 - a) on [0, 0.950213] and [0.950213, 0.99], retrograde spins Lobatto in sqrt(1 - a);
# d = p - p_sep(a, e, x) at D_NODES (d = 0 is the unstable spherical orbit, F_u). Fluxes are infinity + horizon, losses
# positive.
# Interpolation (barycentric, one direction at a time, within the patch that holds the point):
#   d: in s = 1/(ln(1/d) + 5), patches [0, 0.3] and [0.3, 1], with d = 0 (s = 0) as a node;   e: in sqrt(e), of the deficit 1 - F/F_u (ln F_u for F_u);
#   x: ln E, L/E and Q;   a: in -ln(1 - a) (prograde) or sqrt(1 - a) (retrograde), ln E, L/E and Q; a = 0 from symmetry.
# A patch boundary is used only where the table has nodes beyond it (without the high-spin nodes the prograde spins
# form one patch). `separatrix_fluxes` follows the order d -> e -> x -> a. A trajectory has fixed (a, x), so `FluxSlice`
# does the x and a directions once, on the (e, d) node values; it then costs two short interpolations per call.

const D_NODES = (0.0, 1e-4, 3e-4, 1e-3, 3e-3, 0.01, 0.03, 0.05, 0.1, 0.15, 0.2, 0.3, 0.5, 1.0)
const D_BREAKS = (0.3,)                # d patches [0, 0.3] (12 nodes) and [0.3, 1] (3 nodes)
const E_BREAKS = (0.700067,)           # e patches [0, 0.700067], [0.700067, 0.9]
const A_BREAKS = (0.950213,)           # prograde spin patches [0, 0.950213], [0.950213, 0.99]
d_coordinate(d) = d <= 0 ? 0.0 : 1 / (log(1 / d) + 5)
e_coordinate(e) = sqrt(e)
a_coordinate(a, branch) = branch == 'R' ? sqrt(1 - a) : -log(1 - a)

"Barycentric weights of the nodes X."
function barycentric_weights(X)
    map(eachindex(X)) do j
        w = 1.0
        for k in eachindex(X)
            k == j || (w /= X[j] - X[k])
        end
        w
    end
end

"Barycentric Lagrange interpolation at t through the nodes X (weights w) with values y(j) (the node value when t is a node)."
function barycentric(X, w, t, y)
    for j in eachindex(X)
        abs(X[j] - t) <= 1e-13 && return y(j)
    end
    num = 0.0; den = 0.0
    for j in eachindex(X)
        c = w[j] / (t - X[j]); num += c * y(j); den += c
    end
    num / den
end
barycentric(X, Y, t) = barycentric(X, barycentric_weights(X), t, j -> Y[j])

"""
    Patches(X, B)

Piecewise barycentric interpolation through the sorted nodes X, split at the nodes nearest to the boundaries B (all in
the interpolation coordinate; a boundary node belongs to both neighbours). A boundary at or beyond the last node is ignored.
"""
struct Patches
    X::Vector{Float64}
    ranges::Vector{UnitRange{Int}}
    w::Vector{Vector{Float64}}
end
function Patches(X, B)
    X = collect(Float64, X); cuts = Int[]
    for b in B
        i = argmin(abs.(X .- b))
        1 < i < length(X) && push!(cuts, i)
    end
    edges = vcat(1, sort(unique(cuts)), length(X))
    ranges = [edges[k]:edges[k+1] for k in 1:length(edges)-1]
    Patches(X, ranges, [barycentric_weights(X[r]) for r in ranges])
end
function (P::Patches)(t, y)
    k = 1
    while k < length(P.ranges) && t > P.X[last(P.ranges[k])]
        k += 1
    end
    r = P.ranges[k]
    barycentric(view(P.X, r), P.w[k], t, j -> y(r[j]))
end

const D_PATCHES = Patches(d_coordinate.(D_NODES), collect(Float64, d_coordinate.(D_BREAKS)))
e_patches(es) = Patches(e_coordinate.(es), collect(Float64, e_coordinate.(E_BREAKS)))
a_patches(As, br) = Patches(a_coordinate.(As, br), br == 'P' ? collect(Float64, a_coordinate.(A_BREAKS, br)) : Float64[])

struct SeparatrixFluxes
    # branch => a => x => e => the values (E, L, Q) at D_NODES
    data::Dict{Char,Dict{Float64,Dict{Float64,Dict{Float64,Vector{NTuple{3,Float64}}}}}}
    file::String
    tag::String                        # content hash of the file (names the cached tables built from it)
end

default_flux_file() = joinpath(@__DIR__, "separatrix_fluxes.csv")

function SeparatrixFluxes(file::AbstractString=default_flux_file())
    data = Dict{Char,Dict{Float64,Dict{Float64,Dict{Float64,Vector{NTuple{3,Float64}}}}}}()
    for line in eachline(file)
        (startswith(line, '#') || startswith(line, "branch")) && continue
        f = split(line, ',')
        br = f[1][1]; a, x, e, d = parse.(Float64, f[2:5]); v = (parse(Float64, f[6]), parse(Float64, f[7]), parse(Float64, f[8]))
        cell = get!(get!(get!(get!(data, br, Dict()), a, Dict()), x, Dict()), e, fill((NaN, NaN, NaN), length(D_NODES)))
        cell[findfirst(==(d), D_NODES)] = v
    end
    SeparatrixFluxes(data, String(file), string(hash(read(file)); base=16))
end

const _FLUXES = Ref{Union{Nothing,SeparatrixFluxes}}(nothing)
"The publication flux table (separatrix_fluxes.csv), read once per session."
default_fluxes() = (_FLUXES[] === nothing && (_FLUXES[] = SeparatrixFluxes()); _FLUXES[]::SeparatrixFluxes)

"""
    check_coverage(S::SeparatrixFluxes, a, e, x)

Stops with an error before any table lookup or integration when (a, e, x) lies outside the flux table: a above its
largest spin, e above its largest eccentricity, or |x| below its smallest inclination on the branch of x (x = 0, the
polar orbit, is not in the table).
"""
function check_coverage(S::SeparatrixFluxes, a, e, x)
    amax = maximum(maximum(keys(S.data[br])) for br in ('P', 'R'))
    emax = maximum(maximum(keys(cell)) for br in ('P', 'R') for A in values(S.data[br]) for cell in values(A))
    xP = minimum(minimum(keys(A)) for A in values(S.data['P'])); xR = maximum(maximum(keys(A)) for A in values(S.data['R']))
    a <= amax || throw(DomainError(a, "a = $a is outside the flux table (a <= $amax)"))
    e <= emax || throw(DomainError(e, "e = $e is outside the flux table (e <= $emax)"))
    (x >= xP || x <= xR) || throw(DomainError(x, "x = $x is outside the flux table: near-polar orbits are not covered (x >= $xP prograde, x <= $xR retrograde)"))
    nothing
end

# d direction at one grid point
_flux_d(V::Vector{NTuple{3,Float64}}, d) = d <= 0 ? V[1] : ntuple(i -> D_PATCHES(d_coordinate(d), j -> V[j][i]), 3)

# e direction: F_u by its logarithm, F through the deficit 1 - F/F_u
function _flux_e(es, Fu, F, e, d)
    P = e_patches(es); t = e_coordinate(e)
    ntuple(3) do i
        all(f -> f[i] == 0, Fu) && return 0.0
        fu = exp(P(t, k -> log(abs(Fu[k][i])))) * sign(Fu[1][i])
        d <= 0 && return fu
        fu * (1 - P(t, k -> 1 - F[k][i] / Fu[k][i]))
    end
end

# x direction within a branch: ln E, L/E, Q
function _flux_x(xs, V, x)
    length(xs) == 1 && return V[1]
    E = exp(barycentric(xs, [log(abs(v[1])) for v in V], x))
    (E, barycentric(xs, [v[2] / v[1] for v in V], x) * E, barycentric(xs, [v[3] for v in V], x))
end

# a direction, with the a = 0 node from symmetry (E independent of x, Lz = x L, Q = 2 (1 - x^2) L_orbit L)
function _flux_a(br, As, vals, z, a, e, x, d)
    if z !== nothing
        p = 6 + 2e + d; Lorb = p / sqrt(p - 3 - e^2)
        As = vcat(0.0, As); vals = vcat([(z[1], x * z[2], 2(1 - x^2) * Lorb * z[2])], vals)
    end
    P = a_patches(As, br); u = a_coordinate(a, br)
    E = exp(P(u, k -> log(abs(vals[k][1]))))
    (E, P(u, k -> vals[k][2] / vals[k][1]) * E, P(u, k -> vals[k][3]))
end

"""
    separatrix_fluxes(S, a, e, x, d) -> (Edot, Ldot, Qdot)

Orbit-averaged fluxes at separatrix distance d >= 0 (d = 0: unstable spherical orbit), order d -> e -> x -> a. Points
outside the table (a, e, |x| or d beyond its nodes, `check_coverage`) are refused: the table is not extrapolated.

Accuracy against 400 direct GSN points off the grid (test/full): Edot median 3e-5, 90% below 1e-4 (relative). Ldot and
Qdot pass through zero (Ldot near polar retrograde orbits, Qdot at x = +-1), where a relative error means little: they
are measured against the flux scale |Edot| + |Ldot|: median 2e-5, 90% below 3e-4. The largest errors (up to 8% of the
scale) are at near-polar retrograde points, |x| < 0.11, which itp_trajectory does not reach (docs: Range of validity);
e.g. V259 (a = 0.65, e = 0.63, x = -0.11) has Ldot -2.16e-4 from the table and -1.16e-4 from GSN, 86% relative.
"""
function separatrix_fluxes(S::SeparatrixFluxes, a, e, x, d)
    check_coverage(S, a, e, x)
    0 <= d <= D_NODES[end] || throw(DomainError(d, "d = $d is outside the flux table (0 <= d <= $(D_NODES[end]))"))
    br = x >= 0 ? 'P' : 'R'
    atx(b, aa, xx) = (C = S.data[b][aa][xx]; es = sort(collect(keys(C)));
                      _flux_e(es, [C[ee][1] for ee in es], [_flux_d(C[ee], d) for ee in es], e, d))
    vals = map(sort(collect(keys(S.data[br])))) do aa
        xs = sort(collect(keys(S.data[br][aa]))); _flux_x(xs, [atx(br, aa, xx) for xx in xs], x)
    end
    z = haskey(S.data, 'Z') ? atx('Z', 0.0, 1.0) : nothing
    _flux_a(br, sort(collect(keys(S.data[br]))), vals, z, a, e, x, d)
end

"""
    FluxSlice(S, a, x)

The table at fixed (a, x): the x and a directions done on every (e, d) node; `fluxes(slice, d, e)` then interpolates
in d and e. Beyond the last d node the values are continued with the tanh blend of the one-point tables.
"""
struct FluxSlice
    a::Float64; x::Float64
    es::Vector{Float64}
    V::Vector{Vector{NTuple{3,Float64}}}     # per e node, the values at D_NODES
    Pe::Patches                              # sqrt(e) patches of the e nodes
    A::Array{Float64,3}                      # the same values as A[d node, e node, component]
    lnFu::Matrix{Float64}                    # ln |F_u| [component, e node]
    sgn::NTuple{3,Float64}                   # sign of each component
    zero::NTuple{3,Bool}                     # component identically zero (the Carter flux of an equatorial orbit)
end
function FluxSlice(a, x, es, V)
    A = [V[k][j][i] for j in 1:length(D_NODES), k in eachindex(es), i in 1:3]
    zero = ntuple(i -> all(v -> v[1][i] == 0, V), 3)
    lnFu = [zero[i] ? 0.0 : log(abs(V[k][1][i])) for i in 1:3, k in eachindex(es)]
    FluxSlice(a, x, es, V, e_patches(es), A, lnFu, ntuple(i -> sign(V[1][1][i]), 3), zero)
end

function FluxSlice(S::SeparatrixFluxes, a, x)
    br = x >= 0 ? 'P' : 'R'
    As = sort(collect(keys(S.data[br])))
    es = sort(collect(keys(S.data[br][As[1]][first(keys(S.data[br][As[1]]))])))
    V = map(es) do e
        map(1:length(D_NODES)) do k
            d = D_NODES[k]
            vals = map(As) do aa
                xs = sort(collect(keys(S.data[br][aa]))); _flux_x(xs, [S.data[br][aa][xx][e][k] for xx in xs], x)
            end
            z = haskey(S.data, 'Z') ? S.data['Z'][0.0][1.0][e][k] : nothing
            _flux_a(br, As, vals, z, a, e, x, d)
        end
    end
    FluxSlice(Float64(a), Float64(x), es, V)
end

# normalized barycentric weights of the patch that holds t, as a tuple over all nodes (zero outside), and the patch
function patch_weights(P::Patches, t, ::Val{N}) where {N}
    k = 1
    while k < length(P.ranges) && t > P.X[last(P.ranges[k])]
        k += 1
    end
    r = P.ranges[k]; w = P.w[k]; X = P.X; r0 = first(r)
    for j in r
        abs(X[j] - t) <= 1e-13 && return (ntuple(i -> i == j ? 1.0 : 0.0, Val(N)), j:j)
    end
    den = 0.0
    for j in r
        den += w[j-r0+1] / (t - X[j])
    end
    _weights(Val(N), r, w, X, t, den)
end
# (a function of its own: a variable updated in a loop must not be captured by the closure)
_weights(::Val{N}, r, w, X, t, den) where {N} = (ntuple(i -> first(r) <= i <= last(r) ? w[i-first(r)+1] / (t - X[i]) / den : 0.0, Val(N)), r)

const E_NODES_MAX = 16

"""
    fluxes(S::FluxSlice, d, e) -> (F_E, F_L, F_Q)
    slice_fluxes(S, d, e, dA, dlnFu, dx)

The fluxes of the slice at separatrix distance d and eccentricity e (e beyond the last node takes the last node).
`slice_fluxes` evaluates the slice with its node values shifted by dx times their x derivatives (dA, dlnFu, as the
fields A, lnFu; `nothing` for no shift): the slice of x + dx to first order in dx. With a weight w (not NaN) and d inside
the first node d_1 it returns (1 - w) F_u + w F(d_1) instead of the polynomial in the d coordinate (the whirl law, see
LiveNorms.jl).
"""
fluxes(S::FluxSlice, d, e) = slice_fluxes(S, d, e, nothing, nothing, 0.0)

function slice_fluxes(S::FluxSlice, d, e, dA, dlnFu, dx, w=NaN)
    dmax = D_NODES[end]
    if d > dmax                                  # tanh continuation in ln d (blend width 0.05), as the one-point tables
        F0 = slice_fluxes(S, dmax, e, dA, dlnFu, dx); h = 1e-4; F1 = slice_fluxes(S, dmax * exp(-h), e, dA, dlnFu, dx)
        t = 0.05 * tanh((log(d) - log(dmax)) / 0.05)
        return ntuple(i -> F0[i] + (F0[i] - F1[i]) / h * t, 3)
    end
    we, re = patch_weights(S.Pe, e_coordinate(clamp(e, 0.0, S.es[end])), Val(E_NODES_MAX))
    wd, rd = d <= 0 ? (ntuple(j -> j == 1 ? 1.0 : 0.0, Val(length(D_NODES))), 1:1) :
             isnan(w) ? patch_weights(D_PATCHES, d_coordinate(d), Val(length(D_NODES))) :
                        (ntuple(j -> j == 1 ? 1 - w : j == 2 ? w : 0.0, Val(length(D_NODES))), 1:2)
    A = S.A; lnFu = S.lnFu
    ntuple(3) do i
        S.zero[i] && return 0.0
        lf = 0.0; deficit = 0.0                  # ln F_u and the deficit 1 - F/F_u, interpolated in e
        for k in re
            Fu = A[1, k, i]; l = lnFu[i, k]
            if dA !== nothing
                Fu += dx * dA[1, k, i]; l += dx * dlnFu[i, k]
            end
            lf += we[k] * l
            if d > 0
                Fd = 0.0
                for j in rd
                    Fd += wd[j] * (dA === nothing ? A[j, k, i] : A[j, k, i] + dx * dA[j, k, i])
                end
                deficit += we[k] * (1 - Fd / Fu)
            end
        end
        S.sgn[i] * exp(lf) * (1 - deficit)
    end
end
