# The animation of the README: the particle of the generic fiducial trajectory in 3D around the black hole (top) and the
# waveform h_+ of all modes l <= 4 at the observer (bottom), in step: the particle is drawn where it is when it emits the
# part of the wave at the cursor (same retarded time u = t - r*). After the ringdown the panel switches to |h| on a log
# scale and opens out to u - u_LR of about 1900 M, to show the tail.
#   julia --project=<env with GenericITP and Plots> examples/animation.jl        (writes examples/itp_animation.gif)
using GenericITP, Plots, Printf, LaTeXStrings
gr()

a, e, x, mu, Ua, chia = 0.9, 0.85, 0.5, 1e-5, 0.2, pi / 3
T = itp_trajectory(a, e, x, mu, Ua, chia)
obs = (pi / 3, 0.0)
wf = itp_waveform(T; modes=[(l, m) for l in 2:4 for m in -l:l], obs=obs, ift=GenericITP.IFTConfig(u_after_LR=2000.0))
hp = real.(wf.h); ha = abs.(wf.h)                  # h_+ and |h| (wf.h = h_+ - i h_x)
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
fps = 30; sf = 13 / fps                            # frames per second; frame density relative to 13 fps
r_ref = 6.0; c = 0.55sf; rcap = 4r_ref
uf = Float64[us[1]]
while uf[end] < uLR + 5
    push!(uf, uf[end] + c * clamp(rof(uf[end]), 2.0, rcap))
end
append!(uf, range(uLR + 5, uLR + 80; length=round(Int, 60 * 75 / 135 / sf)))
# the separatrix crossing: the particle flashes when it gets there and leaves a faint bright point on its path, labelled for
# about 3 s
uc = source_state(T, crossing(T).lambda_cross).u
push!(uf, uc); sort!(unique!(uf)); ic = findfirst(==(uc), uf)
kc = idx(uc)
speed = [u < uLR ? min(rof(u), rcap) / r_ref : 1.0 for u in uf]

# the view: half-width 1.35 r, smoothed over the frames, so it zooms out towards each apocentre and in at each pericentre
Lmin = 4.5
Lt = [max(Lmin, 1.35 * (u < uLR ? rof(u) : rof(uLR))) for u in uf]
Ls = similar(Lt); Ls[1] = Lt[1]
ws = 0.88^sf
for i in 2:length(Lt); Ls[i] = ws * Ls[i-1] + (1 - ws) * Lt[i]; end
for i in length(Lt)-1:-1:1; Ls[i] = ws * Ls[i+1] + (1 - ws) * Ls[i]; end      # backward pass: no lag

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

# the second sweep: the 3D panel stays at its last frame, the waveform panel shows |h| on a log scale on [u_LR, u]; the
# cursor stays at the right edge and the window opens out until it is as wide as in the first sweep (about +1900 M)
nf1 = length(uf); xl = urel - 30 - uLR; xr = uf[end] - uLR
# after the light ring the left edge of the window closes in smoothly on u_LR, reached when the first sweep ends
smooth(t) = (t = clamp(t, 0, 1); t^2 * (3 - 2t))
left(u) = xl * (1 - smooth((u - uLR) / xr))
W = xr - xl                                         # the window width of the first sweep: the second ends on [0, W]
u2 = uLR .+ xr .* (W / xr) .^ range(0, 1; length=5fps); append!(u2, fill(u2[end], fps))   # 5 s, 1 s hold
iu2 = findall(t -> uLR <= t <= uLR + W, wf.u); hlo = 0.5 * minimum(ha[iu2]); hhi = 2 * maximum(ha[iu2])
xlab = L"(u - u_{\rm LR})/M"
wstyle = (legend=false, background_color=bg, foreground_color=fg, guidefontcolor=fg, tickfontcolor=fg, xlabel=xlab,
          framestyle=:box, grid=false, left_margin=6Plots.mm, bottom_margin=5Plots.mm, right_margin=4Plots.mm)

anim = @animate for n in 1:nf1+length(u2)
    i = min(n, nf1); u = uf[i]; uw = n <= nf1 ? u : u2[n-nf1]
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
    flash = i >= ic ? exp(-((i - ic) * sf / 1.5)^2) : 0.0
    if !hide[k]
        scatter!(p1, [X[k]], [Y[k]], [Z[k]]; color=spark, ms=5.5 + 6flash, msw=0, alpha=f)
        scatter!(p1, [X[k]], [Y[k]], [Z[k]]; color=spark, ms=11 + 26flash, msw=0, alpha=(0.22 + 0.35flash) * f)
    end
    if i >= ic && !hide[kc]
        scatter!(p1, [X[kc]], [Y[kc]], [Z[kc]]; color=RGB(1.0, 0.92, 0.70), ms=3.5, msw=0, alpha=0.8f)
        scatter!(p1, [X[kc]], [Y[kc]], [Z[kc]]; color=spark, ms=8, msw=0, alpha=0.25f)
        i < ic + 40 / sf && annotate!(p1, [(X[kc], Y[kc], Z[kc] + 0.09L, text("separatrix crossing", 10, RGB(1.0, 0.85, 0.55), :center))])
    end
    lab = speed[i] >= 1.5 ? @sprintf("fast-forward ×%.0f", speed[i]) : ""
    p0 = plot(; axis=false, grid=false, ticks=false, legend=false, background_color=bg, xlims=(0, 1), ylims=(0, 1))
    annotate!(p0, [(0.02, 0.5, text(@sprintf("a = %.1f   e = %.2f   x = %.1f   μ = 10⁻⁵   Uₐ = %.1f   χₐ = π/3", a, e, x, Ua), 10, fg, :left)),
                   (0.98, 0.5, text(lab, 10, spark, :right))])

    if n <= nf1
        p2 = plot(wf.u[iu] .- uLR, hp[iu]; color=RGB(0.22, 0.27, 0.36), lw=0.9, ylabel=L"r\,h_+/\mu",
                  ylims=(-1.18hmax, 1.18hmax), xlims=(left(u), xr), wstyle...)
        j = findall(t -> urel - 30 <= t <= u, wf.u)
        plot!(p2, wf.u[j] .- uLR, hp[j]; color=trail, lw=1.4)
    else
        p2 = plot(wf.u[iu2] .- uLR, ha[iu2]; color=RGB(0.22, 0.27, 0.36), lw=0.9, ylabel=L"r\,|h|/\mu", yscale=:log10,
                  ylims=(hlo, hhi), yticks=10.0 .^ (-6:2:0), xlims=(0, uw - uLR), wstyle...)
        j = findall(t -> uLR <= t <= uw, wf.u)
        plot!(p2, wf.u[j] .- uLR, ha[j]; color=trail, lw=1.4)
    end
    uw >= uc && vline!(p2, [uc - uLR]; color=RGB(0.60, 0.50, 0.30), lw=0.8, ls=:dash)
    vline!(p2, [uw - uLR]; color=spark, lw=1.2)
    plot(p0, p1, p2; layout=grid(3, 1; heights=[0.04, 0.70, 0.26]), size=(760, 960), background_color=bg)
end
# the GIF of the README and an MP4 of the same frames (kept locally, not in the repository)
gif(anim, joinpath(@__DIR__, "itp_animation.gif"); fps=fps)
let out = joinpath(@__DIR__, "itp_animation.mp4")          # H.264 at near-lossless quality (CRF 12)
    Plots.FFMPEG.exe(`-y -v error -framerate $fps -i $(joinpath(anim.dir, "%06d.png")) -c:v libx264 -preset slow -crf 12 -pix_fmt yuv420p -vf 'scale=trunc(iw/2)*2:trunc(ih/2)*2' $out`)
end
