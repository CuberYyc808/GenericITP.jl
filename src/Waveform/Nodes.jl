# Mino-time quadrature nodes of the source integral on [lambda_start, lambda_H), frequency independent and shared by modes.
#   bulk:     composite Gauss-Legendre panels, uniform in v (v = t + r*); panel width dv = phase_per_panel / (wband + |m| max|dpsi/dv|),
#             landmarks (release, window centre, 1%/99% points, OT freeze, ...) are panel edges
#   horizon:  panels uniform in sigma = ln(lambda_H - lambda) from ln(lambda_c_offset) down to sigma_min
# The window multiplies the weights here (once). Everything the kernel needs that does not depend on omega is stored per node.

Base.@kwdef struct SourceConfig
    wband::Float64 = 6.0             # highest |omega| the panels resolve; raised to SpectrumConfig.omega_max if that is larger
    npan::Int = 24
    phase_per_panel::Float64 = 32.0  # phase (at wband, mmax) per 24-point GL panel before the factor; with factor 2 ~16 rad per panel, error ~1e-12 of the peak (2026-11-19 test, job 7265276)
    lambda_c_offset::Float64 = 0.05
    sigma_min::Float64 = -30.8
    ntab::Int = 4000
    factor::Int = 2
    mmax::Int = 2                   # largest |m| the nodes must resolve
    levels::Int = 4                 # coarser node sets laid out for wband/2, ..., wband/2^levels; the set of band b serves |omega| <= b/2
end

struct SourceNodes
    a::Float64
    lambda::Vector{Float64}
    weight::Vector{Float64}         # GL weight x window
    window::Vector{Float64}
    region::Vector{Int8}            # 1 bulk, 2 horizon
    r::Vector{Float64}; x::Vector{Float64}; rstar::Vector{Float64}
    v::Vector{Float64}; psi::Vector{Float64}; u::Vector{Float64}; t::Vector{Float64}; phi::Vector{Float64}
    theta::Vector{Float64}
    N::Vector{Float64}; Mb::Vector{ComplexF64}
    # frequency-independent kernel factors
    sn::Vector{Float64}; cs::Vector{Float64}
    rho::Vector{ComplexF64}; rhob::Vector{ComplexF64}
    phiH::Vector{Float64}           # a/(r+ - r-) ln((r - r+)/(r - r-))
    sqrtr2a2::Vector{Float64}
    isn::Vector{Float64}            # 1 / sin(theta)
    kf::Vector{NTuple{6,ComplexF64}} # the products of the kernel that do not depend on omega (_kernel_factors)
    dpsidv::Float64
    bulk_edges::Vector{Float64}     # Mino-time edges of the bulk panels
    horizon_panels::Int
    config::SourceConfig
end

Base.length(nd::SourceNodes) = length(nd.lambda)

# landmarks as panel edges; the light ring of the plunge constants is not an edge (the source is smooth there), only the handover
_panel_landmarks(T) = [v for (k, v) in pairs(landmarks(T)) if k !== :light_ring]

function source_nodes(T::AbstractSourceTrajectory, W::WindowSpec, cfg::SourceConfig=SourceConfig(); extra_landmarks=Float64[], threaded=(T isa GeodesicTrajectory))
    gx, gw = gausslegendre(cfg.npan); λH = lambda_horizon(T); a = _spin(T)
    λs = W.start; λcut = λH - cfg.lambda_c_offset
    lambda_past(T) < λs < λcut || error("source start outside the orbit")
    tab = collect(range(λs, λcut; length=cfg.ntab + 1))
    S = _states(T, tab, threaded); vt = [s.v for s in S]
    all(diff(vt) .> 0) || error("v not monotone along the source")
    dpsidv = maximum(abs(S[k+1].psi - S[k].psi) / (S[k+1].v - S[k].v) for k in 1:length(S)-1)
    # The integrand oscillates like e^{i(omega v - m psi)} far from the horizon but like e^{i(omega u - m psi_out)} close to it
    # (the IN radial functions carry e^{-2i(omega r* - m phiH)}), psi_out = psi - 2 phiH. Panels hold equal shares of the larger
    # of the two phase increments at |omega| = wband, |m| = mmax.
    rp, rm = horizons(a); phH(s) = a / (rp - rm) * log(s.x / (s.r - rm))
    P = zeros(length(S))
    for k in 2:length(S)
        A, B = S[k-1], S[k]
        P[k] = P[k-1] + cfg.wband * max(B.v - A.v, abs(B.u - A.u)) + cfg.mmax * max(abs(B.psi - A.psi), abs(B.psi - 2phH(B) - A.psi + 2phH(A)))
    end
    np = max(1, ceil(Int, P[end] / cfg.phase_per_panel)) * cfg.factor
    function lam_of_P(Ptar)
        i = clamp(searchsortedfirst(P, Ptar), 2, length(P))
        tab[i-1] + (Ptar - P[i-1]) / (P[i] - P[i-1]) * (tab[i] - tab[i-1])
    end
    edges = [λs; [lam_of_P(P[end] * k / np) for k in 1:np-1]; λcut]
    marks = [W.lambda_rel, W.center, W.l01, W.l99, _panel_landmarks(T)..., extra_landmarks...]
    for x in marks; λs < x < λcut && push!(edges, x); end
    sort!(unique!(edges))
    λn = Float64[]; wn = Float64[]; reg = Int8[]
    for p in 1:length(edges)-1, i in 1:cfg.npan
        mid = (edges[p] + edges[p+1]) / 2; hw = (edges[p+1] - edges[p]) / 2
        push!(λn, mid + hw * gx[i]); push!(wn, hw * gw[i]); push!(reg, 1)
    end
    κ = (rp - rm) / (4rp); σc = log(cfg.lambda_c_offset); dsig = cfg.phase_per_panel * κ / max(cfg.wband, 0.6)
    ns = max(1, ceil(Int, (σc - cfg.sigma_min) / dsig)) * cfg.factor
    for p in 1:ns, i in 1:cfg.npan
        lo = cfg.sigma_min + (σc - cfg.sigma_min) * (p - 1) / ns; hi = cfg.sigma_min + (σc - cfg.sigma_min) * p / ns
        σ = (lo + hi) / 2 + (hi - lo) / 2 * gx[i]
        push!(λn, λH - exp(σ)); push!(wn, (hi - lo) / 2 * gw[i] * exp(σ)); push!(reg, 2)
    end
    o = sortperm(λn)
    nodes_at(T, W, λn[o], wn[o], reg[o], cfg; dpsidv=dpsidv, bulk_edges=edges, horizon_panels=ns, threaded=threaded)
end

"""
    coarse_nodes(T, W, cfg) -> [(band, nodes), ...], coarsest first

Node sets for the lower frequencies: the panels of `source_nodes` laid out for wband/2, wband/4, ... (`cfg.levels` sets).
The set of band b serves |omega| <= b/2, so its panels hold at most half the phase they are built for: the quadrature error
at those frequencies stays below that of the full set at omega = wband. The node pass of a frequency costs in proportion to
the number of nodes, and the sampler spends most of its frequencies at |omega| < wband/4.
"""
function coarse_nodes(T::AbstractSourceTrajectory, W::WindowSpec, cfg::SourceConfig=SourceConfig())
    bands = [cfg.wband / 2^k for k in cfg.levels:-1:1]
    [(b, source_nodes(T, W, with(cfg; wband=b))) for b in bands]
end

"Node data at given Mino times with given quadrature weights (the window is multiplied in here)."
function nodes_at(T::AbstractSourceTrajectory, W::WindowSpec, λn::Vector{Float64}, wn::Vector{Float64}, reg::Vector{Int8}, cfg::SourceConfig=SourceConfig();
        dpsidv=NaN, bulk_edges=Float64[], horizon_panels=0, threaded=(T isa GeodesicTrajectory))
    a = _spin(T); rp, rm = horizons(a)
    st = _states(T, λn, threaded)
    w = [window_value(W, λ) for λ in λn]
    r = [s.r for s in st]; x = [s.x for s in st]; th = [s.theta for s in st]
    sn = sin.(th); cs = cos.(th)
    SourceNodes(a, λn, wn .* w, w, reg, r, x, [s.rstar for s in st], [s.v for s in st], [s.psi for s in st], [s.u for s in st],
        [s.t for s in st], [s.phi for s in st], th, [s.N for s in st], [s.Mb for s in st], sn, cs,
        [-1 / complex(r[i], -a * cs[i]) for i in eachindex(r)], [-1 / complex(r[i], a * cs[i]) for i in eachindex(r)],
        [a / (rp - rm) * log(x[i] / (r[i] - rm)) for i in eachindex(r)], sqrt.(r .^ 2 .+ a^2), 1 ./ sn,
        [_kernel_factors(a, r[i], sn[i], cs[i], st[i].N, st[i].Mb) for i in eachindex(r)],
        dpsidv, bulk_edges, horizon_panels, cfg)
end

_spin(T::AbstractSourceTrajectory) = T.a

function _states(T, λs, threaded)
    out = Vector{SourceState}(undef, length(λs))
    if threaded
        Threads.@threads for i in eachindex(λs); out[i] = source_state(T, λs[i]); end
    else
        for i in eachindex(λs); out[i] = source_state(T, λs[i]); end
    end
    out
end
