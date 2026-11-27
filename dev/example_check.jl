# The computations of examples/itp_example.ipynb without the plots (written by dev/make_example_notebook.py).
using GenericITP, Printf

a, e, x = 0.9, 0.85, 0.5         # spin; eccentricity and inclination of the separatrix orbit
μ       = 1e-5                   # mass ratio
U_a     = 0.2                    # phase of the last radial cycle, in (0, 1)
χ_a     = π / 3                  # polar phase at the last apocentre

T = @time itp_trajectory(a, e, x, μ, U_a, χ_a);
flush(stdout)

i = T.info
@printf("anchor window: δE₋ = %.4e, δE₊ = %.4e;  δE_a = %.4e\n", i["dE_minus"], i["dE_plus"], i["dE_a"])
@printf("run time: window search %.1f s, integration %.2f s\n", i["seconds_window"], i["seconds_legs"])
@printf("norms evaluated at %d lattice nodes (%d torus averages)\n", i["norm_nodes"], i["torus_averages"])
crossing(T)      # where the separatrix is crossed: after the last apocentre (:ingoing) or before it (:outgoing)
flush(stdout)

T11 = @time itp_trajectory(a, e, x, μ, U_a, χ_a; n_back=11, window=anchor_window(T));
flush(stdout)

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
flush(stdout)

λf = range(lambda_past(T11), lm.light_ring; length=4000)
K  = [constants(T11, λ) for λ in λf]
tf = [source_state(T11, λ).t for λ in λf] .- tLR
dE, dL, dQ = (getfield.(K, :E) .- c.E) ./ μ, (getfield.(K, :Lz) .- c.Lz) ./ μ, (getfield.(K, :Q) .- c.Q) ./ μ
@printf("lost over the %d cycles of the history: ΔE = %.3f μ, ΔL_z = %.3f μ, ΔQ = %.3f μ\n", length(tA) - 1, dE[1], dL[1], dQ[1])
flush(stdout)

w  = anchor_window(T)
Us = (0.05, 0.25, 0.5, 0.75, 0.95)
TU = [@time(itp_trajectory(a, e, x, μ, U, χ_a; window=w)) for U in Us]
for (U, Tu) in zip(Us, TU)
    @printf("U_a = %.2f: %s crossing, t_LR - t_anchor = %.2f M\n", U, crossing(Tu).scenario, Tu.info["t_LR_raw"])
end
flush(stdout)

wf = @time itp_waveform(T; modes=[(2, 2), (2, 1)], obs=(π/2, 0));
flush(stdout)

uLR = wf.times.u_LR
@printf("source starts at u - u_LR = %.1f, fully on at %.1f; grid: %d points from %.1f to %.1f, du = %.2f\n",
        wf.times.u_start - uLR, wf.times.u_release - uLR, length(wf.u), wf.u[1] - uLR, wf.u[end] - uLR, wf.u[2] - wf.u[1])
for md in wf.modes
    @printf("(%d,%d): %s, %d frequencies, ω from %.1f to %.1f\n", md.l, md.m, md.spectrum.status, md.spectrum.neval,
            -md.spectrum.W_minus, md.spectrum.W_plus)
end
flush(stdout)

wf8 = @time itp_waveform(T11; modes=[(2, 2)], turn_on=(9, 7));
flush(stdout)

for (name, W, Tr) in (("default, n_back = 3", wf, T), ("turn_on = (9, 7), n_back = 11", wf8, T11))
    @printf("%-30s source starts at u - u_LR = %8.1f, fully on at %8.1f (1%%–99%% rise over %.1f M of coordinate time)\n", name,
            W.times.u_start - W.times.u_LR, W.times.u_release - W.times.u_LR, W.window.width_BL)
end
uc = collect(uLR - 150:0.25:uLR + 300)                 # both (2,2) modes on one grid (the two trajectories share the anchor, so u_LR is the same)
ha, hb = mode_waveform(wf.modes[1].spectrum, uc).h, mode_waveform(wf8.modes[1].spectrum, uc).h
@printf("largest difference of the two (2,2) modes for -150 < u - u_LR < 300: %.1e of the peak\n", maximum(abs.(ha .- hb)) / maximum(abs.(ha)))
flush(stdout)

u_long   = uLR .+ 10 .^ range(0, 4; length=600)
h22_long = mode_waveform(wf.modes[1].spectrum, collect(u_long)).h
@printf("|h22| at u - u_LR = 1e2, 1e3, 1e4: %.3e, %.3e, %.3e\n", (abs(h22_long[findfirst(>=(uLR + t), u_long)]) for t in (1e2, 1e3, 1e4))...)
flush(stdout)

SpectrumConfig()
flush(stdout)

file = joinpath(mktempdir(), "itp_a0.9_e0.85_x0.5.h5")
save_result(file, wf)
@printf("%s  (%.1f MB)\n", basename(file), filesize(file) / 2^20)
flush(stdout)

Tc = @time isso_trajectory(a, x, μ, χ_a)
lc = landmarks(Tc)
@printf("%.1f turns before the ISSO crossing; turn_on = (64, 56) is λ from %.2f to %.2f (ISSO crossing at %.2f)\n",
        Tc.info["turns_before_ref"], turn_on_lambda(Tc, 64), turn_on_lambda(Tc, 56), lc.reference)
flush(stdout)
