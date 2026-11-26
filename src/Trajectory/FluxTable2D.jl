# One model from e = 0 to large e: the one-point tables of several separatrix points e_s (same a, x) interpolated in e.
#
# Fluxes, F_k(d, e): at fixed d, the values F_k^(i)(d) of the tables at their e_s^(i), interpolated at the osculating e.
# Norms, N_k(d, e): the tables' norms are built on their adiabatic paths, so at fixed d the node of table i sits at its
#   path eccentricity e_path^(i)(d) (with the table's own x correction); interpolated at the osculating e. The tables'
#   e corrections are not used: the e dependence comes from the grid.
# Both are interpolated in s = e^2 (the orbit averages are even in e) with a C^1 cubic Hermite (Fritsch-Carlson slopes).
# The radial-force constant k_R, which grows like 1/e^2 on the one-point tables, is interpolated over the tables with
# e_s >= e_kR only and multiplied by w(e) = S((e - e1)/(e2 - e1)), the C-infinity step S: zero below e1, so that the model
# is the circular one (Lz' from the mass shell) as e -> 0; the error this leaves in <Lz'> is O(e^2).

struct FluxTable2D
    a::Float64
    equatorial::Bool
    x_s::Float64
    tables::Vector{FluxTable}         # sorted by e_s; the first is e_s = 0
    es::Vector{Float64}
    eg::Vector{Float64}; pg::Vector{Float64}    # p_s(e) for d = p - p_s(e)
    kR_tables::Vector{Int}            # tables that enter k_R
    e1::Float64; e2::Float64          # k_R switched on between e1 and e2
    e_unbound::Float64                # e used where the osculating orbit is not bound (past the separatrix)
    source::Union{Nothing,FluxSlice}  # fluxes from the publication table (else from the one-point tables' rates)
end

"""
    FluxTable2D(tables; e1=0.02, e2=0.05, e_kR=0.03)

Grid in e of one-point tables (same a and x, first one e_s = 0 built with `radial_force=false`).
"""
function FluxTable2D(tables::Vector{FluxTable}; e1=0.02, e2=0.05, e_kR=0.03, source=nothing)
    t = sort(tables; by=tb -> Float64(tb.separatrix["e_s"]))
    es = [Float64(tb.separatrix["e_s"]) for tb in t]; x = Float64(t[1].separatrix["x_s"]); a = t[1].a
    eg = collect(range(0.0, 0.95; length=381)); pg = [KG.kerr_geo_separatrix(a, e, x) for e in eg]
    FluxTable2D(a, t[1].equatorial, x, t, es, eg, pg, findall(>=(e_kR), es), e1, e2, 0.0, source)
end

"The same grid with the eccentricity used past the separatrix set to e (that of the trajectory's separatrix point)."
with_unbound_e(tb::FluxTable2D, e) = FluxTable2D(tb.a, tb.equatorial, tb.x_s, tb.tables, tb.es, tb.eg, tb.pg, tb.kR_tables, tb.e1, tb.e2,
                                                  Float64(e), tb.source)

function separatrix_p(tb::FluxTable2D, e)
    i = clamp(searchsortedlast(tb.eg, e), 1, length(tb.eg) - 1)
    tb.pg[i] + (e - tb.eg[i]) / (tb.eg[i+1] - tb.eg[i]) * (tb.pg[i+1] - tb.pg[i])
end
separatrix_distance(tb::FluxTable2D, o) = o === nothing ? -1.0 : o.p - separatrix_p(tb, o.e)

"C^1 monotone cubic Hermite interpolation of (x_i, y_i) at x; constant beyond the ends."
function hermite(x::AbstractVector, y::AbstractVector, t)
    n = length(x)
    n == 1 && return y[1]
    t <= x[1] && return y[1]
    t >= x[n] && return y[n]
    i = clamp(searchsortedlast(x, t), 1, n - 1)
    δ(k) = (y[k+1] - y[k]) / (x[k+1] - x[k])
    function m(k)                                      # Fritsch-Carlson slope at node k
        k == 1 && return δ(1)
        k == n && return δ(n - 1)
        d1, d2 = δ(k - 1), δ(k)
        d1 * d2 <= 0 ? 0.0 : 2 / (1 / d1 + 1 / d2)
    end
    h = x[i+1] - x[i]; u = (t - x[i]) / h
    h00 = 2u^3 - 3u^2 + 1; h10 = u^3 - 2u^2 + u; h01 = -2u^3 + 3u^2; h11 = u^3 - u^2
    h00 * y[i] + h10 * h * m(i) + h01 * y[i+1] + h11 * h * m(i + 1)
end

function fluxes(tb::FluxTable2D, d, o)
    tb.source === nothing || return fluxes(tb.source, max(d, 0.0), o === nothing ? tb.e_unbound : o.e)
    s = (o === nothing ? tb.e_unbound : o.e)^2
    F = [fluxes(t, d) for t in tb.tables]; S = tb.es .^ 2
    ntuple(k -> hermite(S, [f[k] for f in F], s), 3)
end
fluxes(tb::FluxTable2D, d) = fluxes(tb, d, nothing)
# Past the separatrix (no bound osculating orbit) the one-point tables give the whirl-orbit values F_u, N_u of their own
# separatrix point; the grid takes them at the eccentricity of the trajectory's separatrix point, e_unbound.

function norms(tb::FluxTable2D, d, o, A, L)
    e = o === nothing ? tb.e_unbound : o.e
    x = d > 0 ? log(d) : -Inf
    ep = [t.correction === nothing ? Float64(t.separatrix["e_s"]) : t.correction.epath(clamp(x, t.nx1, t.nxN)) for t in tb.tables]
    N = [norms(t, d, (e=ep[i],), A, L) for (i, t) in enumerate(tb.tables)]      # own x correction, no e correction
    S = ep .^ 2
    NE = hermite(S, [n[1] for n in N], e^2); NL = hermite(S, [n[2] for n in N], e^2)
    K = tb.kR_tables
    kR = isempty(K) ? 0.0 : smoothstep((e - tb.e1) / (tb.e2 - tb.e1)) * hermite(S[K], [N[k][3] for k in K], e^2)
    (NE, NL, kR)
end

"""
    flux_grid(a, x; fluxes=SeparatrixFluxes(), norms=default_norms(), e_nodes, mu=1e-5, cache_dir)

The grid model of spin a and inclination x from the publication flux table: one-point tables at e = 0 (circular, no
radial force) and at `e_nodes` (fluxes from the table, norms from torus averages on their adiabatic paths, both with the
fluxes of the orbit itself, `fluxes(slice, d, e)`), with the fluxes of the trajectory taken directly from the table.

The norms come from the precomputed norm table (`NormTable`, interpolated to (a, x); about a second; `kw` go to
`norm_node`). With `norms=nothing`, outside the table's spin range, and for the e nodes the table does not cover (near-polar
retrograde orbits, e_s = 0.9 paths that reach E = 1; see NormTable.jl) the one-point tables are built here instead and
cached as TOML in `cache_dir` (minutes per table the first time).
"""
function flux_grid(a, x; fluxes::SeparatrixFluxes=SeparatrixFluxes(), norms=default_norms(),
                   e_nodes=(0.01, 0.03, 0.05, 0.1, 0.2, 0.3, 0.5, 0.7, 0.8, 0.85, 0.9), mu=1e-5,
                   cache_dir=joinpath(default_cache_dir(), "flux_grid"), kw...)
    S = FluxSlice(fluxes, a, x)
    d = filter(<=(0.3), collect(D_NODES[2:end]))   # the one-point tables span d <= 0.3 (beyond, the slice itself is used)
    rates(e) = table_rates(a, e, x, d, [GenericITP.fluxes(S, di, e) for di in d], collect(GenericITP.fluxes(S, 0.0, e)))
    nodes = vcat(0.0, collect(e_nodes))
    interp = Dict{Float64,FluxTable}()               # e nodes from the norm table; the others are built below
    if norms !== nothing && in_norm_table(norms, a, x)
        nodes = norms.es
        for e in nodes
            n = singular_ratio(a, max(e, 1e-6), x) < get(kw, :ratio, SINGULAR_RATIO) ? norm_node(norms, a, x, e; kw...) : nothing
            n === nothing || (interp[e] = assemble_table(rates(e), NormData(n, e, x, S); radial_force=e > 0))
        end
        length(interp) == length(nodes) && return FluxTable2D(FluxTable[interp[e] for e in nodes]; source=S)
    end
    mkpath(cache_dir)
    tasks = map(filter(e -> !haskey(interp, e), nodes)) do e      # one task per node: run in parallel with julia -t n
        Threads.@spawn begin
            file = joinpath(cache_dir, @sprintf("table2_a%.6f_x%+.6f_e%.6f_%s.toml", a, x, e, fluxes.tag))   # tag: the flux table's content
            if isfile(file)
                FluxTable(file)
            else
                tb = build_flux_table(a, e, x, d, [GenericITP.fluxes(S, di, e) for di in d], collect(GenericITP.fluxes(S, 0.0, e));
                                      mu=mu, radial_force=e > 0, file=file,
                                      source=(dd, ee) -> GenericITP.fluxes(S, dd, min(ee, S.es[end])))   # the path of e_s = 0.9 runs to larger e
                write_flux_table(file, tb)
                tb
            end
        end
    end
    built = Dict(zip(filter(e -> !haskey(interp, e), nodes), FluxTable[fetch(t) for t in tasks]))
    FluxTable2D(FluxTable[haskey(interp, e) ? interp[e] : built[e] for e in nodes]; source=S)
end

const _NORMS = Ref{Union{Nothing,NormTable}}(nothing)
"The shipped norm table, read once per session (nothing when the data file is absent)."
default_norms() = (_NORMS[] === nothing && isfile(default_norm_file()) && (_NORMS[] = NormTable()); _NORMS[])
