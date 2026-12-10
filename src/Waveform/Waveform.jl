# One entry point from a trajectory to the waveform modes: window, source nodes, SN-IBP amplitudes, adaptive frequency
# sampling, inverse transform. Works for any AbstractSourceTrajectory.

struct ModeResult
    s::Int; l::Int; m::Int
    spectrum::SpectrumResult
    waveform::Union{Nothing,ModeWaveform}
    source_check::Vector{NamedTuple}   # factor-1 vs factor-2 node comparison at a few frequencies
end

struct ITPWaveform
    trajectory::AbstractSourceTrajectory
    window::WindowSpec
    nodes::SourceNodes
    times::NamedTuple                  # retarded times of the source start, window end, light ring
    modes::Vector{ModeResult}
    segments::SourceSegments
    configs::NamedTuple
    timings::Dict{String,Float64}
    provenance::Dict{String,Any}
    u::Vector{Float64}                 # retarded-time grid shared by all modes
    hmodes::Vector{Vector{ComplexF64}} # r h_lm(u)/mu at the observer, in the order of `modes` (empty if that mode failed)
    h::Vector{ComplexF64}              # sum of the modes: r (h_+ - i h_x)/mu at the observer
    status::Symbol                     # :complete (every mode has a waveform), :partial (some failed, allow_failed=true), :spectra (waveform=false)
end

"""
    default_window(T::ITPTrajectory) -> (lambda_rel, WindowConfig)

The default turn-on: the source is switched on over the earliest radial period of the history, w = 1 - eps at the second
apocentre, the ramp over 0.9 of the BL time back to the first (the rule of the long paper's figures, n_back = 3). For
e = 0 (`isso_trajectory`) the ramp covers the first half of the history before the ISSO crossing.
"""
function default_window(T::ITPTrajectory)
    A = T.info["apocentres"]
    tof(λ) = source_state(T, λ).t
    if isempty(A)
        λrel = (T.λpast + T.info["lambda_ref"]) / 2
        return λrel, WindowConfig(extension_angle=nothing, extension_t=0.9 * (tof(λrel) - tof(T.λpast)), past_margin=0.0)
    end
    A[2], WindowConfig(extension_angle=nothing, extension_t=0.9 * (tof(A[2]) - tof(A[1])), past_margin=0.0)
end

"""
    default_window(g::GeodesicTrajectory) -> (lambda_rel, WindowConfig)

A geodesic plunge (`plunge_geodesic`, `GeodesicTrajectory`) has no history: the source is fully on from its radial turning
point (lambda = 0), with the default ramp (10 degrees of angular distance) on the geodesic's continuation before it.
"""
default_window(::GeodesicTrajectory) = (0.0, WindowConfig())
default_window(T::AbstractSourceTrajectory) = error("no default turn-on for a $(nameof(typeof(T))): give lambda_rel and window")

"Mino time of the light ring of the trajectory (the end of the source integral's bulk)."
light_ring_lambda(T::ITPTrajectory) = T.info["lambda_LR"]
function light_ring_lambda(g::GeodesicTrajectory)
    rLR = photon_ring_radius(g.a, g.L, g.Q)
    source_state(g, 0.0).r > rLR || error("the geodesic turns at r = $(source_state(g, 0.0).r) inside its light ring r_LR = $rLR")
    lambda_at_radius(g, rLR)
end

turn_on_lambda(T::AbstractSourceTrajectory, k) = error("turn_on counts cycles of a history; a $(nameof(typeof(T))) has none: give lambda_rel and window")

"""
    turn_on_lambda(T::ITPTrajectory, k) -> lambda

The Mino time k cycles before the reference point of the trajectory. Eccentric trajectory (`itp_trajectory`): the k-th
apocentre before the anchor (k = 0 is the anchor, k = n_back the earliest one; linear in lambda between apocentres for a
fractional k). Circular trajectory (`isso_trajectory`): k azimuthal turns before the ISSO crossing.
"""
function turn_on_lambda(T::ITPTrajectory, k)
    A = T.info["apocentres"]
    if isempty(A)
        λr = T.info["lambda_ref"]; φr = source_state(T, λr).phi
        turns(λ) = abs(φr - source_state(T, λ).phi) / 2pi
        k <= turns(T.λpast) || error("turn-on $k turns before the ISSO crossing: the history has only $(turns(T.λpast)) turns")
        lo, hi = T.λpast, λr
        for _ in 1:200
            mid = (lo + hi) / 2; turns(mid) > k ? (lo = mid) : (hi = mid)
        end
        return (lo + hi) / 2
    end
    n = length(A) - 1
    0 <= k <= n || error("turn-on at apocentre $k before the anchor: the history has $n (n_back)")
    i = floor(Int, k); f = k - i
    f == 0 ? A[end-i] : (1 - f) * A[end-i] + f * A[end-i-1]
end

"Modes must be distinct integer pairs (l, m) with l >= max(2, |s|) and |m| <= l."
function check_modes(modes, s)
    isempty(modes) && throw(ArgumentError("modes is empty"))
    for (l, m) in modes
        (l isa Integer && m isa Integer) || throw(ArgumentError("mode ($l, $m): l and m must be integers"))
        l >= max(2, abs(s)) && abs(m) <= l || throw(ArgumentError("mode ($l, $m): need l >= $(max(2, abs(s))) and |m| <= l"))
    end
    allunique(Tuple.(modes)) || throw(ArgumentError("modes $modes: each (l, m) may appear only once (a repeated mode would be summed twice into wf.h)"))
    nothing
end

"""
    itp_waveform(T; modes=[(2,2)], obs=(pi/2, 0), turn_on=nothing, ift=IFTConfig(), spec=SpectrumConfig(), ...)

Waveform modes r h_lm(u)/mu of the trajectory at the observer direction obs = (theta_obs, phi_obs), default edge-on:
H = -2 S_lm(theta_obs) e^{i m phi_obs} Z / omega^2 and h_lm = int H e^{-i omega u} domega. The result has `wf.u` (retarded time),
`wf.hmodes[k]` (the k-th requested mode) and their sum `wf.h` = r (h_+ - i h_x)/mu; `wf.modes` keeps the spectra and
diagnostics per mode and `wf.times` the retarded times u_start (source start), u_release (window fully on) and u_LR.
Modes must be distinct with l >= 2 and |m| <= l. If the spectrum of a mode fails, `itp_waveform` stops with an error;
`allow_failed = true` keeps the other modes and sets `wf.status = :partial` (`:complete` when every mode has a waveform,
`:spectra` with `waveform = false`). A progress line is printed every minute of a long mode (`SpectrumConfig(progress=...)`).

Turn-on of the source, Eq. (numerics_switch_on). `turn_on = (k_start, k_full)`: the erfc window rises from eps = 1e-12 at
`k_start` cycles before the reference point of the trajectory to 1 - eps at `k_full` cycles before it (`turn_on_lambda`:
apocentres before the anchor for an eccentric trajectory, azimuthal turns before the ISSO crossing for a circular one);
the trajectory must reach that far back (`n_back >= k_start`). The companion Letters use (9, 7) for eccentric and generic
orbits (centred on the 8th apocentre before the anchor, 1%-99% rise of about one radial period) and (64, 56) for ISCO and
ISSO plunges. `turn_on = nothing` is the default window of `default_window(T)`, over the earliest radial period of the
history. (`lambda_rel` and `window::WindowConfig` set the window in the older form: 1 - eps at `lambda_rel`, ramp length
from the WindowConfig.)

Time grid: `wf.u` runs from u_start - 20 to u_LR + max(1000, 35/omega_I) in steps of 0.25 (omega_I the damping rate of
the (2,2) fundamental mode); `ift = IFTConfig(u_after_LR=..., u_before_start=..., du=...)` changes it, or `u_grid` gives
any grid. The spectra are kept, so a mode can be evaluated on another grid later: `mode_waveform(wf.modes[k].spectrum, u)`.
Frequency sampling: `spec = SpectrumConfig(omega_max=12, omega_min=1e-6, rtol=1e-12, ...)`; source nodes, radial tables
and time segments: `source`, `conv`, `segments` (`source = SourceConfig(levels=0)`: one node set for all frequencies, as in
the earlier versions; the default sums the lower frequencies on coarser sets, `coarse_nodes`).
"""
function itp_waveform(T::AbstractSourceTrajectory; modes=[(2, 2)], obs=(pi / 2, 0.0), s::Int=-2, turn_on=nothing, lambda_rel=nothing,
        window=nothing, source::SourceConfig=SourceConfig(), conv::ConvolutionConfig=ConvolutionConfig(), spec::SpectrumConfig=SpectrumConfig(),
        ift::IFTConfig=IFTConfig(), segments::SegmentConfig=SegmentConfig(),
        source_check_omegas=(0.05, 0.2, 0.5, 1.2, -0.5), waveform::Bool=true, allow_failed::Bool=false)
    check_modes(modes, s)
    all(isfinite, obs) || throw(ArgumentError("obs = $obs: the observer angles must be finite"))
    ift.u_grid === nothing || (all(isfinite, ift.u_grid) && issorted(ift.u_grid) && !isempty(ift.u_grid)) ||
        throw(ArgumentError("u_grid must be a non-empty, sorted grid of finite retarded times"))
    conv = with(conv; theta_obs=Float64(obs[1]), phi_obs=Float64(obs[2]))
    λLR = light_ring_lambda(T)
    timings = Dict{String,Float64}()
    mmax = maximum(abs(m) for (l, m) in modes)
    scfg = with(source; mmax=max(source.mmax, mmax), wband=max(source.wband, spec.omega_max))   # nodes resolve every sampled omega
    t0 = time()
    if turn_on !== nothing
        (lambda_rel === nothing && window === nothing) || error("give either turn_on or lambda_rel / window")
        W = turn_on_window(T, turn_on_lambda(T, turn_on[1]), turn_on_lambda(T, turn_on[2]), λLR)
        wcfg = (turn_on=(Float64(turn_on[1]), Float64(turn_on[2])), eps=W.eps)
    else
        λd, wd = default_window(T)
        λrel = lambda_rel === nothing ? λd : lambda_rel
        wcfg = window === nothing ? wd : window
        W = make_window(T, λrel, λLR, wcfg)
    end
    timings["window"] = time() - t0
    t0 = time(); nd = source_nodes(T, W, scfg); timings["nodes"] = time() - t0
    nd1 = nothing
    if !isempty(source_check_omegas) && scfg.factor > 1
        t0 = time(); nd1 = source_nodes(T, W, with(scfg; factor=scfg.factor ÷ 2)); timings["nodes_check"] = time() - t0
    end
    us = source_state(T, W.start).u; urel = source_state(T, W.lambda_rel).u; uLR = source_state(T, W.lambda_LR).u
    u = time_grid(ift, us, uLR; a=T.a)
    t0 = time(); sg = source_segments(nd, uLR, segments); timings["segments"] = time() - t0
    t0 = time(); sgk = ncomponents(sg) > 1 ? sg : nothing
    coarse = [(b, ndb, sgk === nothing ? nothing : source_segments(ndb, sg.bounds, segments)) for (b, ndb) in coarse_nodes(T, W, scfg)]
    timings["nodes_coarse"] = time() - t0
    times = (u_start=us, u_release=urel, u_LR=uLR, lambda_start=W.start, lambda_release=W.lambda_rel, lambda_LR=W.lambda_LR,
             lambda_H=lambda_horizon(T))
    results = ModeResult[]
    for (l, m) in modes
        chk = NamedTuple[]
        if nd1 !== nothing
            for w in source_check_omegas
                A = mode_amplitude(nd, s, l, m, Float64(w); cfg=conv); B = mode_amplitude(nd1, s, l, m, Float64(w); cfg=conv)
                push!(chk, (omega=Float64(w), absH=abs(A.H), rel_diff=abs(A.H - B.H) / abs(A.H), noise_rel=A.noise / abs(A.H)))
            end
        end
        t0 = time()
        evlog = String[]; u_lo = max(us, urel + ift.check_after_release, uLR - ift.check_before_LR)
        R = adaptive_spectrum(mode_evaluator(nd, s, l, m; conv=conv, log=evlog, segments=sgk, coarse=coarse), us, uLR + 300, u_lo,
                              max(maximum(u), u_lo + 100.0); cfg=spec, s=s, l=l, m=m, segments=sgk)
        append!(R.log, evlog)
        timings["spectrum_$(l)_$(m)"] = time() - t0
        wf = nothing
        if waveform && R.status !== :failed
            t0 = time(); wf = mode_waveform(R, u); timings["ift_$(l)_$(m)"] = time() - t0
        end
        push!(results, ModeResult(s, l, m, R, wf, chk))
    end
    failed = [(R.l, R.m) for R in results if R.spectrum.status === :failed]
    if !isempty(failed) && !allow_failed
        R = results[findfirst(R -> R.spectrum.status === :failed, results)].spectrum
        error("itp_waveform: the spectrum of mode(s) $failed failed ($(isempty(R.log) ? "" : R.log[end])). " *
              "Pass allow_failed=true to keep the other modes (wf.status = :partial, the sum wf.h then lacks the failed modes).")
    end
    hmodes = [R.waveform === nothing ? ComplexF64[] : R.waveform.h for R in results]
    status = !waveform ? :spectra : isempty(failed) ? :complete : :partial
    ITPWaveform(T, W, nd, times, results, sg, (window=wcfg, source=scfg, conv=conv, spec=spec, ift=ift, segments=segments),
                timings, provenance(), u, hmodes, sum((hk for hk in hmodes if !isempty(hk)); init=zeros(ComplexF64, length(u))), status)
end
