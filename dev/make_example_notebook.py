#!/usr/bin/env python3
"""Writes examples/itp_example.ipynb (no outputs) and dev/example_check.jl, the notebook's computations without the plots
(to check them on the Cluster, which has no plotting packages).  python3 dev/make_example_notebook.py"""
import json, os

cells = []   # (kind, source, runs_without_plots)
def md(s): cells.append(("markdown", s.strip("\n"), False))
def code(s, plot=False): cells.append(("code", s.strip("\n"), not plot))

md(r'''
# GenericITP: trajectory and waveform

The inspiral–transition–plunge (ITP) of a point particle of mass $\mu$ into a Kerr black hole of mass $M$ on a generic
(eccentric, inclined) orbit, and its gravitational waves through merger, ringdown and the late-time tail.
This notebook computes a trajectory, plots it, computes its waveform and plots it, and goes through every setting one
may want to change on the way. Units $G = c = M = 1$; waveforms are $r\,h/\mu$.

**Run time** (one core). A trajectory takes about a second, most of it the search for the anchor window (Sec. 1.2); the
first one of a session adds a few seconds of compilation. A waveform mode takes about half a minute (one to two minutes for
the long histories of ISCO / ISSO plunges); the first `itp_waveform` of a session adds a few seconds of compilation.
''')

code(r'''
using GenericITP, Plots, LaTeXStrings, Printf
gr()
default(framestyle=:box, grid=false, size=(680, 400), legendfontsize=8, guidefontsize=11, tickfontsize=9,
        titlefontsize=11, linewidth=1.5, left_margin=3Plots.mm, bottom_margin=3Plots.mm, fmt=:png, dpi=110)
''', plot=True)

md(r'''
## 1. The trajectory

### 1.1 The six parameters

| argument | meaning |
|---|---|
| `a` | black-hole spin $a/M$ |
| `e`, `x` | eccentricity and inclination $x = \cos I$ of the separatrix orbit that the inspiral approaches ($x > 0$ prograde, $x = \pm1$ equatorial) |
| `μ` | mass ratio $\mu/M$ |
| `U_a` | phase of the last radial cycle, in $(0, 1)$: where the last apocentre falls inside the window of energies for which it *is* the last one |
| `χ_a` | polar phase at the last apocentre (the phase of the $\theta$ oscillation there) |

The last apocentre is the **anchor** of the trajectory: Mino time $\lambda = 0$. From there the trajectory is integrated
backwards into the inspiral and forwards to the light ring, where it joins the plunge geodesic down to the horizon.
The example is the fiducial orbit of the paper.
''')

code(r'''
a, e, x = 0.9, 0.85, 0.5         # spin; eccentricity and inclination of the separatrix orbit
μ       = 1e-5                   # mass ratio
U_a     = 0.2                    # phase of the last radial cycle, in (0, 1)
χ_a     = π / 3                  # polar phase at the last apocentre

T = @time itp_trajectory(a, e, x, μ, U_a, χ_a);
''')

md(r'''
Nothing has to be prepared beforehand: the orbit-averaged fluxes come from the flux table shipped with the package, and
the normalizations of the radiation profile ($N_E$, $N_L$, $k_R$: averages over the osculating orbit) are evaluated as
the trajectory goes, at a hundred or two points of the $(d, e)$ plane.

`T.info` records what was done. The **anchor window** $(\delta\mathcal{E}_-, \delta\mathcal{E}_+)$ is the range of
energy offsets from the separatrix for which the anchor is the last apocentre; $U_a$ picks
$\delta\mathcal{E}_a = \delta\mathcal{E}_- + U_a(\delta\mathcal{E}_+ - \delta\mathcal{E}_-)$. Finding the two ends takes
about a dozen trial integrations (Algorithm 1 of the paper; the whirl time of each trial tells how far it is from the
end) and is most of the run time.
''')

code(r'''
i = T.info
@printf("anchor window: δE₋ = %.4e, δE₊ = %.4e;  δE_a = %.4e\n", i["dE_minus"], i["dE_plus"], i["dE_a"])
@printf("run time: window search %.1f s, integration %.2f s\n", i["seconds_window"], i["seconds_legs"])
@printf("norms evaluated at %d lattice nodes (%d torus averages)\n", i["norm_nodes"], i["torus_averages"])
crossing(T)      # where the separatrix is crossed: after the last apocentre (:ingoing) or before it (:outgoing)
''')

md(r'''
### 1.2 The keywords of `itp_trajectory`

| keyword | default | meaning |
|---|---|---|
| `n_back` | `3` | number of apocentres before the anchor that the backward integration runs through, i.e. the length of the history. The source of the waveform can only be switched on inside the history (Sec. 2.2), so a waveform that should contain more of the inspiral needs a larger `n_back`. The cost is small: the history is integrated once. |
| `window` | `nothing` | the anchor window. `nothing` searches it. It depends on $(a, e, x, \mu, \chi_a)$ only, so for another $U_a$ or `n_back` pass the window of an earlier trajectory, `window=anchor_window(T)`, and the search is skipped. |

The same anchor with a history of eleven apocentres, without a new search:
''')

code(r'''
T11 = @time itp_trajectory(a, e, x, μ, U_a, χ_a; n_back=11, window=anchor_window(T));
''')

md(r'''
### 1.3 Looking at the trajectory

The trajectory is a function of Mino time $\lambda$:

* `source_state(T, λ)` — the particle at $\lambda$: Boyer–Lindquist `t`, `r`, `theta`, `phi`, the horizon-regular `v`
  $= t + r_*$ and `psi`, and the retarded time `u` $= v - 2r_*$;
* `lambda_past(T)` and `landmarks(T)` — the start of the history, the anchor (`reference`, $\lambda = 0$), the start of
  the flux turn-off, the light ring (where the forced orbit hands over to the plunge geodesic) and the horizon;
* `apocentres(T)` — the Mino times of the apocentres, earliest first; the last one is the anchor;
* `constants(T, λ)` — $(E, L_z, Q)$ at $\lambda$, and `constants(T)` those of the final plunge geodesic.
''')

code(r'''
lm  = landmarks(T11)
rp  = 1 + sqrt(1 - a^2)                                   # horizon
c   = constants(T11); rLR = photon_ring_radius(a, c.Lz, c.Q)
λs  = range(lambda_past(T11), lm.horizon - 1e-3; length=8000)
S   = [source_state(T11, λ) for λ in λs]
t, r, θ, ψ = getfield.(S, :t), getfield.(S, :r), getfield.(S, :theta), getfield.(S, :psi)
tLR = source_state(T11, lm.light_ring).t
tA  = [source_state(T11, λ).t for λ in apocentres(T11)]
@show lm
@printf("r_LR = %.4f M, r_+ = %.4f M, %d apocentres\n", rLR, rp, length(tA))
''')

code(r'''
p1 = plot(t .- tLR, r; label="", xlabel=L"t - t_{\rm LR}\ [M]", ylabel=L"r\ [M]", legend=:top, legend_columns=3, ylims=(0.8, 1.15maximum(r)))
hline!(p1, [rp]; ls=:dash, color=:black, label="horizon")
hline!(p1, [rLR]; ls=:dot, color=:gray, label="light ring")
scatter!(p1, tA .- tLR, [source_state(T11, λ).r for λ in apocentres(T11)]; color=2, ms=3, label="apocentres")
# the last cycles in space, with the horizon-regular azimuth psi (the plunge then stays finite at the horizon)
k0 = findfirst(>=(apocentres(T11)[end-2]), λs); ρ = sqrt.(r .^ 2 .+ a^2) .* sin.(θ); ring = range(0, 2π; length=200)
p2 = plot(ρ[k0:end] .* cos.(ψ[k0:end]), ρ[k0:end] .* sin.(ψ[k0:end]); label="", aspect_ratio=:equal, xlabel=L"X\ [M]", ylabel=L"Y\ [M]")
plot!(p2, rp .* cos.(ring), rp .* sin.(ring); color=:black, fill=(0, 0.3, :black), label="")
plot(p1, p2; layout=grid(1, 2; widths=[0.62, 0.38]), size=(900, 380))
''', plot=True)

md(r'''
The constants of motion along the transition, relative to their plunge values and in units of $\mu$: they step down once
per radial cycle, at the pericentre passages, and the loss continues through the final infall until the fluxes are
turned off between $r_{\rm f}$ and the light ring.
''')

code(r'''
λf = range(lambda_past(T11), lm.light_ring; length=4000)
K  = [constants(T11, λ) for λ in λf]
tf = [source_state(T11, λ).t for λ in λf] .- tLR
dE, dL, dQ = (getfield.(K, :E) .- c.E) ./ μ, (getfield.(K, :Lz) .- c.Lz) ./ μ, (getfield.(K, :Q) .- c.Q) ./ μ
@printf("lost over the %d cycles of the history: ΔE = %.3f μ, ΔL_z = %.3f μ, ΔQ = %.3f μ\n", length(tA) - 1, dE[1], dL[1], dQ[1])
''')

code(r'''
kw = (label="", xlabel=L"t - t_{\rm LR}\ [M]")
q1 = plot(tf, dE; ylabel=L"(E - E_{\rm plunge})/\mu", kw...)
q2 = plot(tf, dL; ylabel=L"(L_z - L_{z,\rm plunge})/\mu", color=2, kw...)
q3 = plot(tf, dQ; ylabel=L"(Q - Q_{\rm plunge})/\mu", color=3, kw...)
plot(q1, q2, q3; layout=(3, 1), size=(680, 620), link=:x)
''', plot=True)

md(r'''
### 1.4 Other phases of the last cycle

$U_a$ moves the last apocentre across its window: just above the energy at which the orbit would come back for one more
radial cycle ($U_a \to 0$), or just below the energy at which the previous cycle would already have plunged
($U_a \to 1$). The window is the same for all of them, so each trajectory takes a fraction of a second.
''')

code(r'''
w  = anchor_window(T)
Us = (0.05, 0.25, 0.5, 0.75, 0.95)
TU = [@time(itp_trajectory(a, e, x, μ, U, χ_a; window=w)) for U in Us]
for (U, Tu) in zip(Us, TU)
    @printf("U_a = %.2f: %s crossing, t_LR - t_anchor = %.2f M\n", U, crossing(Tu).scenario, Tu.info["t_LR_raw"])
end
''')

code(r'''
plt = plot(xlabel=L"t - t_{\rm LR}\ [M]", ylabel=L"r\ [M]", legend=:outerright, legendtitle=L"U_a", size=(760, 380), xlims=(-450, 30))
for (k, (U, Tu)) in enumerate(zip(Us, TU))
    l  = landmarks(Tu); Su = [source_state(Tu, λ) for λ in range(lambda_past(Tu), l.horizon - 1e-3; length=4000)]
    plot!(plt, getfield.(Su, :t) .- source_state(Tu, l.light_ring).t, getfield.(Su, :r); label=@sprintf("%.2f", U), color=k)
end
hline!(plt, [rp]; ls=:dash, color=:black, label="")
''', plot=True)

md(r'''
## 2. The waveform

### 2.1 The call and what it returns

`itp_waveform(T; modes, obs)` computes the listed $(\ell, m)$ modes at the observer direction
`obs` $= (\theta_{\rm obs}, \varphi_{\rm obs})$ (default $(\pi/2, 0)$, edge-on).
''')

code(r'''
wf = @time itp_waveform(T; modes=[(2, 2), (2, 1)], obs=(π/2, 0));
''')

md(r'''
| field | content |
|---|---|
| `wf.u` | retarded time $u$, the grid shared by all modes |
| `wf.hmodes[k]` | the $k$th requested mode, $r\,h_{\ell m}(u)/\mu$ at the observer |
| `wf.h` | their sum, $r(h_+ - i h_\times)/\mu$ |
| `wf.times` | `u_start` (the source starts), `u_release` (the source is fully on) and `u_LR` (light-ring crossing), with the Mino times |
| `wf.window` | the turn-on window of the source (Sec. 2.2) |
| `wf.modes[k]` | the sampled spectrum of mode $k$ and its diagnostics: `spectrum.status`, `spectrum.neval`, … |

$u_{\rm LR}$ is the natural origin of the merger. The spectrum of each mode is sampled adaptively up to
$|\omega| = 12$ (status `capped`), far above the quasinormal frequencies.
''')

code(r'''
uLR = wf.times.u_LR
@printf("source starts at u - u_LR = %.1f, fully on at %.1f; grid: %d points from %.1f to %.1f, du = %.2f\n",
        wf.times.u_start - uLR, wf.times.u_release - uLR, length(wf.u), wf.u[1] - uLR, wf.u[end] - uLR, wf.u[2] - wf.u[1])
for md in wf.modes
    @printf("(%d,%d): %s, %d frequencies, ω from %.1f to %.1f\n", md.l, md.m, md.spectrum.status, md.spectrum.neval,
            -md.spectrum.W_minus, md.spectrum.W_plus)
end
''')

code(r'''
τ  = wf.u .- uLR
w1 = plot(τ, real.(wf.h); label=L"h_+", xlabel=L"u - u_{\rm LR}\ [M]", ylabel=L"r h/\mu", xlims=(-250, 100))
plot!(w1, τ, -imag.(wf.h); label=L"h_\times")
w2 = plot(xlabel=L"u - u_{\rm LR}\ [M]", ylabel=L"r\, |h_{\ell m}|/\mu", yscale=:log10, xlims=(wf.times.u_start - uLR, maximum(τ)), ylims=(1e-10, 3))
for (k, (l, m)) in enumerate([(2, 2), (2, 1)])
    plot!(w2, τ, abs.(wf.hmodes[k]); label=latexstring("(\\ell, m) = ($l, $m)"), color=k)
end
plot(w1, w2; layout=(2, 1), size=(700, 620))
''', plot=True)

md(r'''
### 2.2 The turn-on of the source

The particle comes from a long inspiral, but the source integral only contains the history of the trajectory. Starting it
abruptly would add a spurious burst and a spurious late-time tail, so the source is multiplied by a window that rises
smoothly from 0 to 1, $\mathcal{W}(\lambda) = \tfrac12\,\mathrm{erfc}[-(\lambda - \lambda_{\rm c})/\Lambda_{\rm w}]$.

* **Default** (`turn_on = nothing`): the window rises over the earliest radial cycle of the history. It is fully on
  ($1 - 10^{-12}$) at the second apocentre, and the rise takes 0.9 of the time back to the first. With `n_back = 3` the
  waveform then contains two full radial cycles before the last apocentre.
* **`turn_on = (k_start, k_full)`**: the window rises from $10^{-12}$ at the `k_start`-th apocentre before the anchor,
  where the source starts, to $1 - 10^{-12}$ at the `k_full`-th. The trajectory must reach that far back,
  `n_back ≥ k_start`. The companion Letters use `turn_on = (9, 7)`: centred on the 8th apocentre before the anchor, with a
  1%–99% rise of about one radial period. Their test: for windows centred on the 8th apocentre or earlier the waveform
  up to $u - u_{\rm LR} \sim 10^3 M$ no longer depends on where the source is switched on (to 0.4%).
* For circular orbits (`isso_trajectory`, Sec. 3) the two numbers count azimuthal turns before the ISSO crossing; the
  Letters use `(64, 56)`.

`turn_on_lambda(T, k)` gives the Mino time of the `k`-th apocentre before the anchor, and `window_value(wf.window, λ)`
the window itself.
''')

code(r'''
wf8 = @time itp_waveform(T11; modes=[(2, 2)], turn_on=(9, 7));
''')

code(r'''
for (name, W, Tr) in (("default, n_back = 3", wf, T), ("turn_on = (9, 7), n_back = 11", wf8, T11))
    @printf("%-30s source starts at u - u_LR = %8.1f, fully on at %8.1f (1%%–99%% rise over %.1f M of coordinate time)\n", name,
            W.times.u_start - W.times.u_LR, W.times.u_release - W.times.u_LR, W.window.width_BL)
end
uc = collect(uLR - 150:0.25:uLR + 300)                 # both (2,2) modes on one grid (the two trajectories share the anchor, so u_LR is the same)
ha, hb = mode_waveform(wf.modes[1].spectrum, uc).h, mode_waveform(wf8.modes[1].spectrum, uc).h
@printf("largest difference of the two (2,2) modes for -150 < u - u_LR < 300: %.1e of the peak\n", maximum(abs.(ha .- hb)) / maximum(abs.(ha)))
''')

code(r'''
pw = plot(xlabel=L"u - u_{\rm LR}\ [M]", ylabel="window", legend=:right)
for (k, (name, W, Tr)) in enumerate((("default", wf, T), ("turn_on = (9, 7)", wf8, T11)))
    λw = range(W.times.lambda_start, W.times.lambda_release; length=400)
    plot!(pw, [source_state(Tr, λ).u for λ in λw] .- W.times.u_LR, [window_value(W.window, λ) for λ in λw]; label=name, color=k)
end
ph = plot(wf8.u .- wf8.times.u_LR, real.(wf8.hmodes[1]); label="turn_on = (9, 7)", color=2, xlabel=L"u - u_{\rm LR}\ [M]",
          ylabel=L"r\,\mathrm{Re}\, h_{22}/\mu", xlims=(wf8.times.u_start - wf8.times.u_LR, 100))
plot!(ph, τ, real.(wf.hmodes[1]); label="default", color=1, ls=:dash)
plot(pw, ph; layout=(2, 1), size=(700, 560))
''', plot=True)

md(r'''
### 2.3 The time axis: how far it goes, and how to go further

* **Start.** `wf.u` starts 20 $M$ before `u_start`, the retarded time at which the source starts; before `u_release`
  the waveform is shaped by the turn-on. To see more of the inspiral, switch the source on earlier (`n_back`, `turn_on`).
* **End.** By default the grid ends at $u_{\rm LR} + \max(1000,\ 35/\omega_I)\,M$, with $\omega_I$ the damping rate of the
  $(2,2)$ fundamental quasinormal mode: long enough for the ringdown to decay and the tail to show.
* **Changing it in the call:** `ift = IFTConfig(u_after_LR=3000, u_before_start=20, du=0.25)`, or `ift = IFTConfig(u_grid=...)`
  for any grid. The sampling of the spectrum is then checked on that range.
* **Afterwards, without a new computation:** the spectra are kept, and `mode_waveform(wf.modes[k].spectrum, u)` evaluates
  mode $k$ on any grid `u`. The low-frequency end of the spectrum is sampled down to $|\omega| = 10^{-6}$ and completed by
  its power law below, which is what the late-time tail is made of.

The $(2,2)$ mode out to $u - u_{\rm LR} = 10^4 M$ from the spectrum computed above:
''')

code(r'''
u_long   = uLR .+ 10 .^ range(0, 4; length=600)
h22_long = mode_waveform(wf.modes[1].spectrum, collect(u_long)).h
@printf("|h22| at u - u_LR = 1e2, 1e3, 1e4: %.3e, %.3e, %.3e\n", (abs(h22_long[findfirst(>=(uLR + t), u_long)]) for t in (1e2, 1e3, 1e4))...)
''')

code(r'''
plot(u_long .- uLR, abs.(h22_long); xscale=:log10, yscale=:log10, label="", xlabel=L"u - u_{\rm LR}\ [M]", ylabel=L"r\,|h_{22}|/\mu",
     xticks=10.0 .^ (0:4), size=(640, 380))
''', plot=True)

md(r'''
### 2.4 Accuracy and cost

The defaults are the production settings of the papers. The ones worth knowing:

| setting | default | meaning |
|---|---|---|
| `modes` | `[(2, 2)]` | each mode costs about the same; modes are independent |
| `obs` | `(π/2, 0)` | observer direction; it only enters through ${}_{-2}S_{\ell m}(\theta_{\rm obs})\,e^{im\varphi_{\rm obs}}$ |
| `spec = SpectrumConfig(omega_max=12)` | 12 | highest $\lvert\omega\rvert$ sampled. The late-time tail needs the high frequencies to cancel precisely; for the merger and ringdown alone 4–6 is enough and several times cheaper |
| `spec = SpectrumConfig(omega_min=1e-6)` | $10^{-6}$ | lowest $\lvert\omega\rvert$ sampled; sets how late the tail is resolved, $u - u_{\rm LR} \lesssim 1/\omega_{\min}$ |
| `spec = SpectrumConfig(rtol=1e-12)` | $10^{-12}$ | tolerance of the adaptive panels in $\omega$, relative to the peak of the spectrum |
| `ift = IFTConfig(...)` | Sec. 2.3 | the time grid |
| `turn_on` | Sec. 2.2 | the turn-on of the source |

All fields of a configuration are listed with their defaults by `SpectrumConfig()`, `IFTConfig()`, `SourceConfig()`,
`ConvolutionConfig()` and `SegmentConfig()`; the settings actually used are kept in `wf.configs`.
''')

code(r'''
SpectrumConfig()
''')

md(r'''
### 2.5 Saving

`save_result` writes one HDF5 file per orbit: the trajectory parameters, all settings, the package versions, the key
times, `u` and `h`, and per mode the sampled spectrum and $h_{\ell m}$.
''')

code(r'''
file = joinpath(mktempdir(), "itp_a0.9_e0.85_x0.5.h5")
save_result(file, wf)
@printf("%s  (%.1f MB)\n", basename(file), filesize(file) / 2^20)
''')

md(r'''
## 3. Circular orbits, $e = 0$

For $e \to 0$ the last apocentre merges with the unstable orbit and there is no anchor. The transition then starts from
the innermost stable spherical orbit (ISSO; the ISCO for $x = \pm1$): `isso_trajectory(a, x, μ, χ_a)`. Its reference point
is the last downward crossing of the ISSO radius, and `χ_a` is the polar phase there. The first call for an $(a, x)$
computes the fluxes of the ISSO with GSN (about a minute) and caches them.

The history is long (about 200 turns here) and nearly periodic, which makes the late-time tail sensitive to the
turn-on: the Letters switch the source on between 64 and 56 turns before the ISSO crossing, `turn_on = (64, 56)`.
''')

code(r'''
Tc = @time isso_trajectory(a, x, μ, χ_a)
lc = landmarks(Tc)
@printf("%.1f turns before the ISSO crossing; turn_on = (64, 56) is λ from %.2f to %.2f (ISSO crossing at %.2f)\n",
        Tc.info["turns_before_ref"], turn_on_lambda(Tc, 64), turn_on_lambda(Tc, 56), lc.reference)
''')

code(r'''
Sc = [source_state(Tc, λ) for λ in range(turn_on_lambda(Tc, 8), lc.horizon - 1e-3; length=4000)]
ρc = sqrt.(getfield.(Sc, :r) .^ 2 .+ a^2) .* sin.(getfield.(Sc, :theta)); ψc = getfield.(Sc, :psi)
c1 = plot(getfield.(Sc, :t) .- source_state(Tc, lc.light_ring).t, getfield.(Sc, :r); label="", xlabel=L"t - t_{\rm LR}\ [M]", ylabel=L"r\ [M]")
hline!(c1, [source_state(Tc, lc.reference).r]; ls=:dot, color=:gray, label="ISSO")
c2 = plot(ρc .* cos.(ψc), ρc .* sin.(ψc); label="", aspect_ratio=:equal, xlabel=L"X\ [M]", ylabel=L"Y\ [M]", title="last 8 turns")
plot!(c2, rp .* cos.(ring), rp .* sin.(ring); color=:black, fill=(0, 0.3, :black), label="")
plot(c1, c2; layout=(1, 2), size=(800, 360))
''', plot=True)

root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
nb = {"cells": [], "metadata": {"kernelspec": {"display_name": "Julia 1.13", "language": "julia", "name": "julia-1.13"},
                                "language_info": {"name": "julia"}}, "nbformat": 4, "nbformat_minor": 5}
for k, (kind, src, _) in enumerate(cells):
    c = {"cell_type": kind, "metadata": {}, "source": src, "id": f"c{k:02d}"}
    if kind == "code":
        c.update(execution_count=None, outputs=[])
    nb["cells"].append(c)
json.dump(nb, open(os.path.join(root, "examples", "itp_example.ipynb"), "w"), indent=1, ensure_ascii=False)
with open(os.path.join(root, "dev", "example_check.jl"), "w") as f:
    f.write("# The computations of examples/itp_example.ipynb without the plots (written by dev/make_example_notebook.py).\n")
    f.write("using GenericITP, Printf\n")
    for kind, src, ok in cells:
        if kind == "code" and ok:
            f.write("\n" + src + "\nflush(stdout)\n")
print(len(cells), "cells")
