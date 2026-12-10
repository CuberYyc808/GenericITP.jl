# The interface between the orbit layer and the waveform layer.
#
# Every orbit model (geodesic plunge, Ori-Thorne transition, later adiabatic inspiral and stitched orbits) is an
# AbstractSourceTrajectory and implements
#   source_state(T, λ)  -> SourceState at Mino time λ
#   lambda_horizon(T)   -> Mino time of the future-horizon crossing (the source integral ends there)
#   lambda_past(T)      -> earliest Mino time at which source_state is defined
#   constants(T)        -> (E, Lz, Q) of the final plunge geodesic
#   landmarks(T)        -> NamedTuple of named Mino times (reference, handover, light ring, horizon, ...)
# Conventions (as V5): v = t + r* and psi = phi + a/(r+ - r-) ln((r - r+)/(r - r-)) vanish on the future horizon, which fixes
# the retarded-time origin u = v - 2 r* and the azimuthal origin of the waveform.

abstract type AbstractSourceTrajectory end

"Source-relevant state of the particle at one Mino time."
struct SourceState
    r::Float64          # Boyer-Lindquist radius
    x::Float64          # r - r_+ (kept separately: no cancellation near the horizon)
    rstar::Float64
    v::Float64          # horizon-regular advanced time
    psi::Float64        # horizon-regular azimuth
    u::Float64          # retarded time v - 2 r*
    t::Float64
    phi::Float64
    theta::Float64
    ur::Float64         # dr/dlambda
    utheta::Float64     # dtheta/dlambda
    N::Float64          # (P + dr/dlambda) / Delta
    Mb::ComplexF64      # dtheta/dlambda + i sin(theta) (a E - Lz / sin^2 theta)
    dvdl::Float64       # dv/dlambda
end

retarded_time(T::AbstractSourceTrajectory, λ) = source_state(T, λ).u
bl_time(T::AbstractSourceTrajectory, λ) = source_state(T, λ).t

"Mino time at which the plunge reaches radius r (inside the final geodesic segment)."
function lambda_at_radius end
