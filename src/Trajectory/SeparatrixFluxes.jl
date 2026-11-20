# The publication table of orbit-averaged GSN fluxes near the separatrix (data/separatrix_fluxes.csv, 18,700 points,
# 2026-11-20) and its interpolation.
#
# Grid: prograde (x > 0) and retrograde (x < 0) branches, 9 spins each plus a = 0 (x = 1, by symmetry), per spin 7 or 12
# Radau nodes in x, 10 Chebyshev-Lobatto nodes in e (sqrt(e)) up to 0.7, and d = p - p_sep(a, e, x) at
# 0 (the unstable spherical orbit, F_u), 1e-4, ..., 0.3. Fluxes are infinity + horizon, losses positive.
# Interpolation (barycentric, one direction at a time), as the Python reference prodflux.py:
#   d: in s = 1/(ln(1/d) + 5), with d = 0 (s = 0) as a node;   e: in e^0.4, of the deficit 1 - F/F_u (ln F_u for F_u);
#   x: ln E, L/E and Q;   a: in -ln(1 - a) (prograde) or sqrt(1 - a) (retrograde), ln E, L/E and Q; a = 0 from symmetry.
# `separatrix_fluxes` follows the reference order d -> e -> x -> a. A trajectory has fixed (a, x), so `FluxSlice` does the
# x and a directions once, on the (e, d) node values; it then costs two short interpolations per call. The two orders differ
# by the interpolation error, ~1e-6.

const D_NODES = (0.0, 1e-4, 1e-3, 3e-3, 0.01, 0.03, 0.05, 0.1, 0.2, 0.3)
d_coordinate(d) = d <= 0 ? 0.0 : 1 / (log(1 / d) + 5)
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

const D_COORDS = d_coordinate.(D_NODES)
const D_WEIGHTS = Tuple(barycentric_weights(D_COORDS))

struct SeparatrixFluxes
    # branch => a => x => e => the 10 values (E, L, Q) at D_NODES
    data::Dict{Char,Dict{Float64,Dict{Float64,Dict{Float64,Vector{NTuple{3,Float64}}}}}}
    file::String
end

default_flux_file() = joinpath(dirname(dirname(@__DIR__)), "data", "separatrix_fluxes.csv")

function SeparatrixFluxes(file::AbstractString=default_flux_file())
    data = Dict{Char,Dict{Float64,Dict{Float64,Dict{Float64,Vector{NTuple{3,Float64}}}}}}()
    for line in eachline(file)
        (startswith(line, '#') || startswith(line, "branch")) && continue
        f = split(line, ',')
        br = f[1][1]; a, x, e, d = parse.(Float64, f[2:5]); v = (parse(Float64, f[6]), parse(Float64, f[7]), parse(Float64, f[8]))
        cell = get!(get!(get!(get!(data, br, Dict()), a, Dict()), x, Dict()), e, fill((NaN, NaN, NaN), length(D_NODES)))
        cell[findfirst(==(d), D_NODES)] = v
    end
    SeparatrixFluxes(data, String(file))
end

# d direction at one grid point
function _flux_d(V::Vector{NTuple{3,Float64}}, d)
    d <= 0 && return V[1]
    X = d_coordinate.(D_NODES); s = d_coordinate(d)
    ntuple(i -> barycentric(X, [v[i] for v in V], s), 3)
end

# e direction: F_u by its logarithm, F through the deficit 1 - F/F_u
function _flux_e(es, Fu, F, e, d)
    X = es .^ 0.4; t = e^0.4
    ntuple(3) do i
        all(f -> f[i] == 0, Fu) && return 0.0
        fu = exp(barycentric(X, [log(abs(f[i])) for f in Fu], t)) * sign(Fu[1][i])
        d <= 0 && return fu
        fu * (1 - barycentric(X, [1 - F[k][i] / Fu[k][i] for k in eachindex(es)], t))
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
    U = [a_coordinate(aa, br) for aa in As]; u = a_coordinate(a, br)
    E = exp(barycentric(U, [log(abs(v[1])) for v in vals], u))
    (E, barycentric(U, [v[2] / v[1] for v in vals], u) * E, barycentric(U, [v[3] for v in vals], u))
end

"""
    separatrix_fluxes(S, a, e, x, d) -> (Edot, Ldot, Qdot)

Orbit-averaged fluxes at separatrix distance d >= 0 (d = 0: unstable spherical orbit), reference order d -> e -> x -> a.
"""
function separatrix_fluxes(S::SeparatrixFluxes, a, e, x, d)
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
in d and e. Beyond the last node (d > 0.3) the values are continued with the tanh blend of the one-point tables.
"""
struct FluxSlice
    a::Float64; x::Float64
    es::Vector{Float64}
    V::Vector{Vector{NTuple{3,Float64}}}     # per e node, the 10 values at D_NODES
    Xe::Vector{Float64}; we::Vector{Float64} # e^0.4 of the e nodes and their barycentric weights
end
FluxSlice(a, x, es, V) = (Xe = es .^ 0.4; FluxSlice(a, x, es, V, Xe, barycentric_weights(Xe)))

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

function fluxes(S::FluxSlice, d, e)
    dmax = D_NODES[end]
    if d > dmax                                  # tanh continuation in ln d (blend width 0.05), as the one-point tables
        F0 = fluxes(S, dmax, e); h = 1e-4; F1 = fluxes(S, dmax * exp(-h), e)
        t = 0.05 * tanh((log(d) - log(dmax)) / 0.05)
        return ntuple(i -> F0[i] + (F0[i] - F1[i]) / h * t, 3)
    end
    # as _flux_d and _flux_e on the slice, with the weights precomputed and no allocation
    t = clamp(e, 0.0, S.es[end])^0.4; sd = d_coordinate(d); V = S.V
    ntuple(3) do i
        all(v -> v[1][i] == 0, V) && return 0.0
        fu = exp(barycentric(S.Xe, S.we, t, k -> log(abs(V[k][1][i])))) * sign(V[1][1][i])
        d <= 0 && return fu
        Fd(k) = barycentric(D_COORDS, D_WEIGHTS, sd, j -> V[k][j][i])
        fu * (1 - barycentric(S.Xe, S.we, t, k -> 1 - Fd(k) / V[k][1][i]))
    end
end
