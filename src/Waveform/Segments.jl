# Retarded-time segments of the source (smooth partition of unity), so that long sources are sampled in frequency cheaply.
#
# A source that lasts T in retarded time u gives H(omega) with contributions of several delays (window turn-on at u_start,
# merger near u_LR): after demodulation with a single delay the spectrum still beats with period ~2 pi / T, and the sampler
# needs ~T x bandwidth points (circular / spherical OT sources: T = 200-700, 5000-15000 evaluations). Splitting the weights
#   w_i -> w_i s_k(u_i),  s_k(u) = sig((u - b_{k-1}) / D) - sig((u - b_k) / D),  sig(x) = erfc(-x) / 2,  b_0 = -inf, b_K = +inf,
# gives K components H_k with sum_k H_k = H exactly (up to round-off); each lasts ~ (b_k - b_{k-1}) + 6D and is demodulated with
# its own delay. All components come from the same radial solve and the same node pass, and share the frequency panels.
# Boundaries: the last segment starts last_before_LR before u_LR; the source before it is cut into ceil(span / length) equal
# segments when span > length, otherwise there is one segment and everything is exactly the unsplit computation.

Base.@kwdef struct SegmentConfig
    length::Float64 = 60.0           # longest early segment in u; Inf = never split (v4: 60 halves circ a=0 vs 120, 48 -> 16 s)
    taper::Float64 = 8.0             # D, erfc width of the partition steps (support of a step ~ +-3D at 1e-5, +-6D at 1e-17)
    last_before_LR::Float64 = 50.0   # the last segment (merger, ringdown, horizon) starts this long before u_LR
    wmin::Float64 = 1e-18            # node weights s_k below this are dropped (round-off level)
end

struct SourceSegments
    bounds::Vector{Float64}          # b_1 < ... < b_{K-1} (retarded time u)
    taper::Float64
    off::Vector{Int}                 # node i has components comp[off[i]+1 : off[i+1]] with factors fac[...]
    comp::Vector{Int}
    fac::Vector{Float64}
end

ncomponents(sg::SourceSegments) = length(sg.bounds) + 1

_step(x) = 0.5 * erfc(-x)

function segment_factor(bounds, D, k, u)
    K = length(bounds) + 1; K == 1 && return 1.0
    lo = k == 1 ? 1.0 : _step((u - bounds[k-1]) / D)
    hi = k == K ? 0.0 : _step((u - bounds[k]) / D)
    lo - hi
end

function source_segments(nd::SourceNodes, u_LR::Float64, cfg::SegmentConfig=SegmentConfig())
    us = minimum(nd.u); blast = u_LR - cfg.last_before_LR; span = blast - us
    ne = (isfinite(cfg.length) && span > cfg.length) ? ceil(Int, span / cfg.length) : 0
    source_segments(nd, ne == 0 ? Float64[] : [us + j * span / ne for j in 1:ne], cfg)
end

"The partition with these boundaries on the nodes nd (the same components on every node set of a waveform)."
function source_segments(nd::SourceNodes, bounds::Vector{Float64}, cfg::SegmentConfig=SegmentConfig())
    K = length(bounds) + 1; N = length(nd.u)
    off = zeros(Int, N + 1); comp = Int[]; fac = Float64[]
    for i in 1:N
        # component k is nonzero on [b_(k-1), b_k] widened by the erfc steps; beyond 8 tapers a step is below 1e-29 < wmin
        u = nd.u[i]; klo = K == 1 ? 1 : searchsortedfirst(bounds, u - 8cfg.taper); khi = K == 1 ? 1 : searchsortedlast(bounds, u + 8cfg.taper) + 1
        for k in klo:khi
            s = segment_factor(bounds, cfg.taper, k, u)
            (K == 1 || s >= cfg.wmin) && (push!(comp, k); push!(fac, s))
        end
        off[i+1] = length(comp)
    end
    SourceSegments(bounds, cfg.taper, off, comp, fac)
end

"Initial delays (centres) and half-durations of the components for a source on [us, ue]; K = 1 gives ((us+ue)/2, (ue-us)/2)."
function segment_layout(sg::Union{Nothing,SourceSegments}, us, ue)
    (sg === nothing || isempty(sg.bounds)) && return ([(us + ue) / 2], [(ue - us) / 2])
    b = sg.bounds; K = length(b) + 1; D = sg.taper
    lo = [k == 1 ? us : b[k-1] - 3D for k in 1:K]; hi = [k == K ? ue : b[k] + 3D for k in 1:K]
    ((lo .+ hi) ./ 2, (hi .- lo) ./ 2)
end
