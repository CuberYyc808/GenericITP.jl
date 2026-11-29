# Turn-on window of the source, w(lambda) = 0.5 erfc(-(lambda - lambda_c)/sigma). It multiplies the quadrature weights once.
#
# Modes
#   :end_at_release (default)  w(lambda_rel) = 1 - eps: the orbit after the release point is kept in full, the ramp lies on the
#                              orbit's own continuation before the release. Width: the 1%-99% rise lasts `fraction` of the BL
#                              time from release to the light ring, or the ramp covers `extension_phi` radians of azimuth
#                              (or `extension_t` BL time) before the release, or (default) the ramp covers `extension_angle`
#                              = 10 deg of angular distance on the sphere, int sqrt(dtheta^2 + sin^2 theta dphi^2), which equals
#                              the azimuth for equatorial orbits and stays well defined for near-polar ones. Set
#                              extension_angle = nothing to get the `fraction` rule. The source starts where w = eps.
#   :none                      hard start at lambda_rel (diagnostics only).
# The width equation is solved with the true t(lambda); it can be non-monotone in sigma with two positive roots (Codex
# 2026-10-25), so the smallest positive root is located by a scan, not by a single far bracket.

Base.@kwdef struct WindowConfig
    mode::Symbol = :end_at_release
    fraction::Float64 = 0.1
    eps::Float64 = 1e-12                 # the source starts with a jump of eps; the late tail amplifies it (~1e6 at the prograde
                                         # ISCO of a = 0.9: 1e-8, the default before 2026-11-28, left a 1.5e-2 tail error, 1e-12 leaves 1.5e-6)
    extension_phi::Union{Nothing,Float64} = nothing
    extension_t::Union{Nothing,Float64} = nothing
    extension_angle::Union{Nothing,Float64} = deg2rad(10.0)   # default rule (turnon study 2026-10-25); angular distance on the sphere, int sqrt(dtheta^2 + sin^2 theta dphi^2)
    past_margin::Float64 = 1e-3        # keep this fraction of lambda_H away from lambda_past
end

struct WindowSpec
    mode::Symbol
    sigma::Float64          # Inf for :none
    center::Float64
    start::Float64          # lambda where the source starts
    l01::Float64; l99::Float64
    lambda_rel::Float64; lambda_LR::Float64
    duration::Float64       # BL time release -> light ring
    width_BL::Float64       # BL time of the 1%-99% rise
    eps::Float64
end

@inline window_value(W::WindowSpec, λ) = W.mode === :none ? (λ >= W.start ? 1.0 : 0.0) : 0.5 * erfc(-(λ - W.center) / W.sigma)

function make_window(T::AbstractSourceTrajectory, λrel, λLR, cfg::WindowConfig=WindowConfig())
    z = erfinv(0.98); tof(λ) = bl_time(T, λ)
    duration = tof(λLR) - tof(λrel); duration > 0 || error("release is not before the light ring")
    λpast = lambda_past(T) + cfg.past_margin * lambda_horizon(T)
    if cfg.mode === :none
        return WindowSpec(:none, Inf, λrel, λrel, λrel, λrel, λrel, λLR, duration, 0.0, 0.0)
    elseif cfg.mode === :end_at_release
        k = erfcinv(2cfg.eps)                       # w(lambda_c + k sigma) = 1 - eps, w(lambda_c - k sigma) = eps
        smax = (λrel - λpast) / (2k); smax > 0 || error("no orbit before the release for the window")
        if cfg.extension_phi !== nothing || cfg.extension_t !== nothing || cfg.extension_angle !== nothing
            # an explicit extension_phi or extension_t overrides the default extension_angle
            Φ(λ) = cfg.extension_phi !== nothing ? abs(source_state(T, λrel).phi - source_state(T, λ).phi) - cfg.extension_phi :
                   cfg.extension_t !== nothing ? tof(λrel) - tof(λ) - cfg.extension_t :
                                                 angular_distance(T, λ, λrel) - cfg.extension_angle
            fe(s) = Φ(λrel - 2k * s)
            σ = first_root_scan(fe, smax * 1e-6, smax); σ === nothing && error("requested extension exceeds the orbit before the release")
        else
            fw(s) = (c = λrel - k * s; tof(c + z * s) - tof(c - z * s) - cfg.fraction * duration)
            σ = first_root_scan(fw, smax * 1e-6, smax); σ === nothing && error("window width not reachable before the release (fraction $(cfg.fraction))")
        end
        λc = λrel - k * σ
        return WindowSpec(:end_at_release, σ, λc, λc - k * σ, λc - z * σ, λc + z * σ, λrel, λLR, duration, tof(λc + z * σ) - tof(λc - z * σ), cfg.eps)
    end
    error("unknown window mode $(cfg.mode)")
end

"""
    turn_on_window(T, lambda_start, lambda_full, lambda_LR; eps=1e-12) -> WindowSpec

The erfc window of Eq. (numerics_switch_on) from its two ends: w = eps at `lambda_start`, where the source starts, and
w = 1 - eps at `lambda_full`; lambda_c is their midpoint and Lambda_w = (lambda_full - lambda_start)/(2 erfcinv(2 eps)).
"""
function turn_on_window(T::AbstractSourceTrajectory, λstart, λfull, λLR; eps=1e-12)
    λstart < λfull < λLR || error("turn-on: need lambda_start < lambda_full < lambda_LR")
    z = erfinv(0.98); k = erfcinv(2eps); σ = (λfull - λstart) / (2k); λc = (λfull + λstart) / 2; tof(λ) = bl_time(T, λ)
    WindowSpec(:end_at_release, σ, λc, λstart, λc - z * σ, λc + z * σ, λfull, λLR, tof(λLR) - tof(λfull),
               tof(λc + z * σ) - tof(λc - z * σ), eps)
end

"Angular distance travelled on the coordinate sphere between Mino times lo < hi (composite 16-point GL)."
function angular_distance(T::AbstractSourceTrajectory, lo, hi; npan=4)
    x, w = gausslegendre(16); acc = 0.0; a = _spin(T)
    for p in 1:npan
        l0 = lo + (hi - lo) * (p - 1) / npan; l1 = lo + (hi - lo) * p / npan
        for i in eachindex(x)
            λ = (l0 + l1) / 2 + (l1 - l0) / 2 * x[i]; s = source_state(T, λ); c = constants(T)
            sn2 = sin(s.theta)^2; r = s.r; Δ = r^2 - 2r + a^2; P = c.E * (r^2 + a^2) - a * c.Lz
            dphi = a / Δ * P - a * c.E + c.Lz / sn2          # dphi/dlambda (Mino)
            acc += (l1 - l0) / 2 * w[i] * sqrt(s.utheta^2 + sn2 * dphi^2)
        end
    end
    acc
end
