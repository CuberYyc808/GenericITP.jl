# The animation of the README: the particle of the generic fiducial trajectory in 3D around the black hole (top) and the
# (2,2) + (2,-2) waveform h_+ at the observer (bottom), in step: the particle is drawn where it is when it emits the part
# of the wave at the cursor (same retarded time u = t - r*).
#   julia --project=<env with GenericITP and Plots> examples/animation.jl        (writes examples/itp_animation.gif)
using GenericITP, Plots, Printf
gr()

a, e, x, mu, Ua, chia = 0.9, 0.85, 0.5, 1e-5, 0.2, pi / 3
T = itp_trajectory(a, e, x, mu, Ua, chia)
obs = (pi / 3, 0.0)
wf = itp_waveform(T; modes=[(2, 2), (2, -2)], obs=obs)
hp = real.(wf.h)                                   # h_+ (wf.h = h_+ - i h_x)
uLR = wf.times.u_LR; urel = wf.times.u_release

# the particle along Mino time: retarded time of emission and Cartesian position, with the horizon-regular azimuth psi
# (finite at the horizon) and the Kerr-Schild radius sqrt(r^2 + a^2) in the equatorial plane
λH = lambda_horizon(T); λs = range(wf.times.lambda_release, λH - 1e-6; length=40000)
S = [source_state(T, λ) for λ in λs]
us = [s.u for s in S]; rs = [s.r for s in S]
pos(s) = (ρ = sqrt(s.r^2 + a^2); (ρ * sin(s.theta) * cos(s.psi), ρ * sin(s.theta) * sin(s.psi), s.r * cos(s.theta)))
P = pos.(S); X = first.(P); Y = getindex.(P, 2); Z = last.(P)
idx(u) = clamp(searchsortedlast(us, u), 1, length(us))
rof(u) = rs[idx(u)]

# frames: the retarded time advances by du = c r per frame, so the pericentre passages play at their own pace and the slow
# stretches near the apocentres are fast-forwarded by r / r_ref, at most 4 times (shown on the frame); after the light ring,
# uniform in u
r_ref = 6.0; c = 0.55; rcap = 4r_ref
uf = Float64[us[1]]
while uf[end] < uLR + 5
    push!(uf, uf[end] + c * clamp(rof(uf[end]), 2.0, rcap))
end
append!(uf, range(uLR + 5, uLR + 140; length=60))
# the separatrix crossing: the particle flashes when it gets there and leaves a faint bright point on its path, labelled for
# about 2 s (40 frames)
uc = source_state(T, crossing(T).lambda_cross).u
push!(uf, uc); sort!(unique!(uf)); ic = findfirst(==(uc), uf)
kc = idx(uc)
speed = [u < uLR ? min(rof(u), rcap) / r_ref : 1.0 for u in uf]

# the view: half-width 1.35 r, smoothed over the frames, so it zooms out towards each apocentre and in at each pericentre
Lmin = 4.5
Lt = [max(Lmin, 1.35 * (u < uLR ? rof(u) : rof(uLR))) for u in uf]
Ls = similar(Lt); Ls[1] = Lt[1]
for i in 2:length(Lt); Ls[i] = 0.88 * Ls[i-1] + 0.12 * Lt[i]; end
for i in length(Lt)-1:-1:1; Ls[i] = 0.88 * Ls[i+1] + 0.12 * Ls[i]; end      # backward pass: no lag

# style (dark, after KerrGeodesics.jl)
bg = RGB(0.02, 0.03, 0.06); fg = RGB(0.78, 0.82, 0.90); trail = RGB(0.35, 0.78, 1.00); spark = RGB(1.00, 0.75, 0.30)
rp = 1 + sqrt(1 - a^2)
θs = range(0, pi; length=40); φs = range(0, 2pi; length=80)
hx = [rp * sin(t) * cos(p) for t in θs, p in φs]; hy = [rp * sin(t) * sin(p) for t in θs, p in φs]; hz = [rp * cos(t) for t in θs, p in φs]
# the camera (Plots: azimuth 35 deg, elevation 22 deg) looks along -v, v at azimuth 35 - 90 deg in the GR convention;
# points behind the horizon are hidden, and the horizon is drawn as a dark sphere with a faint rim (its silhouette)
az, el = deg2rad(35 - 90), deg2rad(22)
v = (cos(el) * cos(az), cos(el) * sin(az), sin(el))
behind(px, py, pz) = (d = px * v[1] + py * v[2] + pz * v[3]; d < 0 && px^2 + py^2 + pz^2 - d^2 < rp^2)
hide = [behind(X[i], Y[i], Z[i]) for i in eachindex(X)]
Xh = [hide[i] ? NaN : X[i] for i in eachindex(X)]; Yh = [hide[i] ? NaN : Y[i] for i in eachindex(Y)]; Zh = [hide[i] ? NaN : Z[i] for i in eachindex(Z)]
e1 = (-sin(az), cos(az), 0.0); e2 = (v[2] * e1[3] - v[3] * e1[2], v[3] * e1[1] - v[1] * e1[3], v[1] * e1[2] - v[2] * e1[1])
ring = [rp .* (cos(t) .* e1 .+ sin(t) .* e2) for t in range(0, 2pi; length=200)]
iu = findall(t -> urel - 30 <= t <= uf[end], wf.u); hmax = maximum(abs, hp[iu])
fade(u) = u <= uLR ? 1.0 : exp(-(u - uLR) / 30)      # the particle freezes at the horizon: fade it out

anim = @animate for (i, u) in enumerate(uf)
    k = idx(u); L = Ls[i]; f = fade(u)
    k0 = max(1, findfirst(>=(u - 180.0), us))          # bright trail: the last 180 M of retarded time
    p1 = surface(hx, hy, hz; color=cgrad([RGB(0.0, 0.0, 0.0), RGB(0.0, 0.0, 0.0)]), colorbar=false, linealpha=0,
                 xlims=(-L, L), ylims=(-L, L), zlims=(-L, L), camera=(35, 22), aspect_ratio=:equal, axis=false, grid=false,
                 ticks=false, legend=false, background_color=bg, foreground_color=bg, margin=0Plots.mm)
    plot!(p1, first.(ring), getindex.(ring, 2), last.(ring); color=RGB(0.45, 0.50, 0.62), lw=1.0)
    k0 > 1 && plot!(p1, Xh[1:k0], Yh[1:k0], Zh[1:k0]; color=RGB(0.30, 0.36, 0.48), lw=0.6, alpha=0.6 * f)
    if k > k0
        plot!(p1, Xh[k0:k], Yh[k0:k], Zh[k0:k]; line_z=range(0, 1; length=k - k0 + 1), color=cgrad([bg, trail]), lw=2.0,
              alpha=f, colorbar=false)
    end
    flash = i >= ic ? exp(-((i - ic) / 1.5)^2) : 0.0
    if !hide[k]
        scatter!(p1, [X[k]], [Y[k]], [Z[k]]; color=spark, ms=5.5 + 6flash, msw=0, alpha=f)
        scatter!(p1, [X[k]], [Y[k]], [Z[k]]; color=spark, ms=11 + 26flash, msw=0, alpha=(0.22 + 0.35flash) * f)
    end
    if i >= ic && !hide[kc]
        scatter!(p1, [X[kc]], [Y[kc]], [Z[kc]]; color=RGB(1.0, 0.92, 0.70), ms=3.5, msw=0, alpha=0.8f)
        scatter!(p1, [X[kc]], [Y[kc]], [Z[kc]]; color=spark, ms=8, msw=0, alpha=0.25f)
        i < ic + 40 && annotate!(p1, [(X[kc], Y[kc], Z[kc] + 0.09L, text("separatrix crossing", 10, RGB(1.0, 0.85, 0.55), :center))])
    end
    lab = speed[i] >= 1.5 ? @sprintf("fast-forward ×%.0f", speed[i]) : ""
    p0 = plot(; axis=false, grid=false, ticks=false, legend=false, background_color=bg, xlims=(0, 1), ylims=(0, 1))
    annotate!(p0, [(0.02, 0.5, text(@sprintf("a = %.1f   e = %.2f   x = %.1f   μ = 10⁻⁵   Uₐ = %.1f   χₐ = π/3", a, e, x, Ua), 10, fg, :left)),
                   (0.98, 0.5, text(lab, 10, spark, :right))])

    p2 = plot(wf.u[iu] .- uLR, hp[iu]; color=RGB(0.22, 0.27, 0.36), lw=0.9, legend=false, background_color=bg,
              foreground_color=fg, guidefontcolor=fg, tickfontcolor=fg, xlabel="u - u_LR  [M]", ylabel="r h₊ / μ",
              framestyle=:box, grid=false, ylims=(-1.18hmax, 1.18hmax), xlims=(urel - 30 - uLR, uf[end] - uLR),
              left_margin=6Plots.mm, bottom_margin=5Plots.mm, right_margin=4Plots.mm)
    j = findall(t -> urel - 30 <= t <= u, wf.u)
    plot!(p2, wf.u[j] .- uLR, hp[j]; color=trail, lw=1.4)
    u >= uc && vline!(p2, [uc - uLR]; color=RGB(0.60, 0.50, 0.30), lw=0.8, ls=:dash)
    vline!(p2, [u - uLR]; color=spark, lw=1.2)
    plot(p0, p1, p2; layout=grid(3, 1; heights=[0.04, 0.70, 0.26]), size=(760, 960), background_color=bg)
end
# 13 frames per second (the GIF of the README) and an MP4 of the same frames (kept locally, not in the repository)
gif(anim, joinpath(@__DIR__, "itp_animation.gif"); fps=13)
let out = joinpath(@__DIR__, "itp_animation.mp4")          # H.264 at near-lossless quality (CRF 12)
    Plots.FFMPEG.exe(`-y -v error -framerate 13 -i $(joinpath(anim.dir, "%06d.png")) -c:v libx264 -preset slow -crf 12 -pix_fmt yuv420p -vf 'scale=trunc(iw/2)*2:trunc(ih/2)*2' $out`)
end
