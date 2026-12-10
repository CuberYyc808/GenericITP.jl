# Saving results: one self-contained HDF5 file per orbit (all modes), small enough to ship (no node arrays by default).

_tomlable(x::Union{Number,AbstractString,Bool}) = x isa Complex ? [real(x), imag(x)] : x
_tomlable(x::Symbol) = string(x)
_tomlable(x::Nothing) = "nothing"
_tomlable(x::AbstractVector) = [_tomlable(v) for v in x]
_tomlable(x::Tuple) = [_tomlable(v) for v in x]
_tomlable(x::AbstractDict) = Dict{String,Any}(string(k) => _tomlable(v) for (k, v) in x)
_tomlable(x::NamedTuple) = Dict{String,Any}(string(k) => _tomlable(v) for (k, v) in pairs(x))
_tomlable(x) = Dict{String,Any}(string(f) => _tomlable(getfield(x, f)) for f in fieldnames(typeof(x)))
_toml(x) = sprint(io -> TOML.print(io, _tomlable(x)))

"Trajectory samples uniform in Mino time from the source start to just before the horizon (for plots)."
function trajectory_samples(T::AbstractSourceTrajectory, λs; n=800)
    λe = lambda_horizon(T) - 1e-3
    zs = collect(range(λs, λe; length=n)); S = [source_state(T, z) for z in zs]
    (lambda=zs, r=[s.r for s in S], theta=[s.theta for s in S], t=[s.t for s in S], phi=[s.phi for s in S], u=[s.u for s in S])
end

"""
    save_result(path, res::ITPWaveform; extra=Dict(), trajectory=true)

Write the trajectory parameters, configs, provenance, key times, timings and, per mode, the sampled spectrum (omega, H, Z, noise),
the panel summary, the log and the waveform, and `meta/status` (wf.status). Written to `path.writing` and renamed at the end;
if the write fails the temporary file is removed.
"""
function save_result(path::AbstractString, res::ITPWaveform; extra=Dict{String,Any}(), trajectory=true)
    tmp = path * ".writing"
    try
        _write_result(tmp, res, extra, trajectory)
    catch
        rm(tmp; force=true)                 # no half-written file is left behind
        rethrow()
    end
    mv(tmp, path; force=true)
    path
end

# what describes a trajectory in the file: the info of an ITP trajectory, the constants of a geodesic
trajectory_info(T::ITPTrajectory) = T.info
trajectory_info(T::AbstractSourceTrajectory) = Dict{String,Any}("type" => string(nameof(typeof(T))), "a" => T.a,
    (string(k) => v for (k, v) in pairs(constants(T)))...)

function _write_result(tmp, res::ITPWaveform, extra, trajectory)
    HDF5.h5open(tmp, "w") do f
        f["meta/status"] = string(res.status)
        f["meta/trajectory_toml"] = _toml(trajectory_info(res.trajectory))
        f["meta/window_toml"] = _toml(res.window)
        f["meta/configs_toml"] = _toml(Dict("window" => res.configs.window, "source" => res.configs.source, "conv" => _conv_dict(res.configs.conv),
            "spec" => res.configs.spec, "ift" => _ift_dict(res.configs.ift), "segments" => res.configs.segments))
        f["meta/segments_toml"] = _toml((bounds=res.segments.bounds, taper=res.segments.taper, components=ncomponents(res.segments)))
        f["meta/times_toml"] = _toml(res.times)
        f["meta/timings_toml"] = _toml(res.timings)
        f["meta/provenance_toml"] = _toml(res.provenance)
        f["meta/nodes_toml"] = _toml((n=length(res.nodes), bulk_panels=length(res.nodes.bulk_edges) - 1, horizon_panels=res.nodes.horizon_panels,
            dpsidv=res.nodes.dpsidv, theta_range=collect(extrema(res.nodes.theta))))
        isempty(extra) || (f["meta/extra_toml"] = _toml(extra))
        if trajectory
            ts = trajectory_samples(res.trajectory, res.window.start)
            for k in keys(ts); f["trajectory/" * String(k)] = getproperty(ts, k); end
        end
        f["waveform/obs"] = [res.configs.conv.theta_obs, res.configs.conv.phi_obs]
        f["waveform/u"] = res.u
        f["waveform/h"] = hcat(real.(res.h), imag.(res.h))     # sum of the modes; each mode's h_lm is in mode_*/waveform
        for M in res.modes
            g = "mode_s$(M.s)_l$(M.l)_m$(M.m)"; R = M.spectrum
            ws = sort(collect(keys(R.cache))); A = [R.cache[w] for w in ws]
            f["$g/spectrum/omega"] = ws
            f["$g/spectrum/omega_eval"] = Float64[a.omega for a in A]
            Hs = ComplexF64[a.H for a in A]; Zs = ComplexF64[a.Z for a in A]
            f["$g/spectrum/H"] = hcat(real.(Hs), imag.(Hs)); f["$g/spectrum/Z"] = hcat(real.(Zs), imag.(Zs))
            f["$g/spectrum/noise"] = Float64[a.noise for a in A]
            isempty(R.failures) || (f["$g/failures_toml"] = _toml(Dict("failure" => [Dict("omega" => F.omega, "error" => string(F.err)) for F in R.failures])))
            f["$g/status"] = string(R.status)
            f["$g/log"] = join(R.log, "\n")
            f["$g/summary_toml"] = _toml(spectrum_summary(R))
            isempty(M.source_check) || (f["$g/source_check_toml"] = _toml(Dict("check" => M.source_check)))
            if M.waveform !== nothing
                f["$g/waveform/u"] = M.waveform.u
                f["$g/waveform/h"] = hcat(real.(M.waveform.h), imag.(M.waveform.h))
            end
        end
    end
end

_conv_dict(c::ConvolutionConfig) = Dict(string(f) => (f === :yopts ? string(getfield(c, f)) : getfield(c, f)) for f in fieldnames(ConvolutionConfig))
_ift_dict(c::IFTConfig) = Dict(string(f) => (f === :u_grid ? (c.u_grid === nothing ? "auto" : "given ($(length(c.u_grid)) points)") :
    getfield(c, f) === nothing ? "auto" : getfield(c, f)) for f in fieldnames(IFTConfig))

"Compact numbers describing a spectrum run (for summaries)."
function spectrum_summary(R::SpectrumResult)
    np(ps) = isempty(ps) ? 0 : sum(length(p.t) for p in ps)
    nc(ps) = count(p -> !p.converged, ps)
    (status=string(R.status), neval=R.neval, teval=R.teval, wall=R.wall, W_plus=R.W_plus, W_minus=R.W_minus,
     capped_plus=get(R.plus, :capped, missing), capped_minus=get(R.minus, :capped, missing),
     wmin_plus=get(R.inner_plus, :wmin, missing), wmin_minus=get(R.inner_minus, :wmin, missing),
     p_low_plus=get(R.inner_plus, :p, missing), p_low_minus=get(R.inner_minus, :p, missing),
     panels=length(R.panels_plus) + length(R.panels_minus), panel_points=np(R.panels_plus) + np(R.panels_minus),
     unconverged_panels=nc(R.panels_plus) + nc(R.panels_minus), failures=length(R.failures),
     noise_limited_panels=count(l -> occursin("noise-limited", l), R.log))
end
