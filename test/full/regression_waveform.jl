# Regression of the full waveform and of the e = 0 trajectory against the production code (Cluster only).
#   1. eccentric (a = 0.9, e = 0.85, x = 1, U = 0.5): itp_waveform vs GenericPlunge.plunge_waveform on the production
#      anchor trajectory, same window, production (Letter Figure 1 "fid") configs: sampled spectrum and h(u).
#   2. ISSO (a = 0.9, x = 0.5): isso_trajectory vs the production build_isso.
#   PROD_CODE=<dir with anchor_traj.jl> PROD_INPUTS=<dir with anchor/>  julia --project=<Fig. 1 env> regression_waveform.jl
using GenericITP, Test, Printf
include(joinpath(ENV["PROD_CODE"], "anchor_traj.jl"))
import GenericPlunge as GP
const INPUTS = ENV["PROD_INPUTS"]
# the production code takes the radial roots of the osculating orbit from the eigenvalues of the companion matrix; the
# comparison to rounding needs the same roots (GenericITP: Newton and Vieta, regression_production.jl)
@eval GenericITP fast_radial_roots(a, E, L, Q) = nothing

run(part) = isempty(ARGS) || part in ARGS        # one part per process: julia regression_waveform.jl waveform | isso

run("waveform") && @testset "full waveform, eccentric" begin
    P = anchor_trajectory("ecc"; U=0.5, eta=1e-5, n_back=3, inputs=INPUTS, calib=:pinned)
    flux = FluxTable(joinpath(INPUTS, "anchor", "tables_ecc.toml"))
    T = itp_trajectory(0.9, 0.85, 1.0, 1e-5, 0.5, 0.0; flux=flux,
                       window=read_window(joinpath(INPUTS, "anchor", "reference_ecc_eta1e-05_U0.5.toml")))
    λrel, w = default_window(T); w = GenericITP.with(w; eps=1e-8)       # the production window (eps 1e-8)
    λLR = T.info["lambda_LR"]
    # one node set for all frequencies, as in production (levels = 0; the coarse sets of the default change H at its noise,
    # ~1e-12 of the peak, and then the sampler picks other frequencies)
    t0 = time(); R = itp_waveform(T; lambda_rel=λrel, window=w, obs=(1.1, 0.0), source=SourceConfig(levels=0),
                                  conv=ConvolutionConfig(Lint=8.0, ytab_wsat=Inf, ytab_cut=0.0, stab_cut=0.0)); t1 = time() - t0   # obs, tables: as in production
    po = GP.PlungeOrbit(P.T, :anchor, λrel, λLR, T.info["r_LR"], nothing, Dict{String,Any}())
    gw = GP.WindowConfig(extension_angle=nothing, extension_t=w.extension_t, past_margin=0.0)
    # GenericPlunge with the Letter Figure 1 "fid" settings = the GenericITP defaults
    t0 = time()
    G = GP.plunge_waveform(po; window=gw,
        spec=GP.SpectrumConfig(omega_max=12.0, omega_min=1e-6, rtol=1e-12, rtol_glob=1e-13, max_evals=200000),
        source=GP.SourceConfig(factor=2, phase_per_panel=32.0),
        conv=GP.ConvolutionConfig(ytab_tol=1e-13, stab_tol=1e-15, fallback_yopts=(method="Riccati", tol=1e-13)))
    t2 = time() - t0
    a, b = R.modes[1], G.modes[1]
    @printf("ITP %.0f s, %d evaluations, status %s; GenericPlunge %.0f s, %d evaluations, status %s\n",
            t1, a.spectrum.neval, a.spectrum.status, t2, b.spectrum.neval, b.spectrum.status)
    @test a.spectrum.status == b.spectrum.status
    ws = sort(collect(keys(a.spectrum.cache)))
    @test ws == sort(collect(keys(b.spectrum.cache)))
    dH = maximum(abs(a.spectrum.cache[ω].H - b.spectrum.cache[ω].H) for ω in ws)
    Hmax = maximum(abs(a.spectrum.cache[ω].H) for ω in ws)
    dh = maximum(abs.(a.waveform.h .- b.waveform.h)); hmax = maximum(abs.(a.waveform.h))
    @printf("%d frequencies, max |dH|/max|H| = %.2e; %d times, max |dh|/max|h| = %.2e; u from %.1f to %.1f, u_LR = %.4f\n",
            length(ws), dH / Hmax, length(a.waveform.u), dh / hmax, a.waveform.u[1], a.waveform.u[end], R.times.u_LR)
    @test dH <= 1e-12 * Hmax
    @test dh <= 1e-12 * hmax
    i = argmin(abs.(a.waveform.u .- (R.times.u_LR + 500)))
    @printf("|h| at u_LR + 500: %.3e\n", abs(a.waveform.h[i]))
end

run("isso") && @testset "ISSO trajectory" begin
    P = anchor_trajectory("isso"; eta=1e-5, n_back=3, inputs=INPUTS)
    # the ISSO constants and GSN fluxes of the production run (its cache): a fresh GSN run differs in the last digits
    # (1e-14), which the 213 turns of the inspiral carry to 1e-7 in t_LR
    I = isso_data_cached(0.9, 0.5; cache_dir=ENV["GENERICPLUNGE_CACHE"], lmax=30)     # the production run's l cap
    T = isso_trajectory(0.9, 0.5, 1e-5, pi / 2; isso=I)
    @printf("isso: t_LR %.12f vs %.12f, phi_LR %.12f vs %.12f, lambda_ref %.10f vs %.10f, %.1f turns before the ISSO crossing\n",
            T.info["t_LR_raw"], P.params["t_LR_raw"], T.info["phi_LR_raw"], P.params["phi_LR_raw"], T.info["lambda_ref"],
            P.lambda_ref, T.info["turns_before_ref"])
    # GenericITP integrates the history in deviation variables (Circular.jl): the same equations with far less rounding.
    # The production run (absolute variables) carries the rounding of E, Lz through R_r, a scatter of ~1e-8 in t_LR and the
    # source states at the ISSO (its t_LR moved by 4e-8 between chi_a = 1 and 2 at x = 1, where chi_a cannot matter); the
    # tolerances are that floor.
    @test abs(T.info["t_LR_raw"] - P.params["t_LR_raw"]) < 1e-7
    @test abs(T.info["phi_LR_raw"] - P.params["phi_LR_raw"]) < 1e-7
    @test T.info["lambda_ref"] ≈ P.lambda_ref rtol = 1e-9
    # up to the light ring: beyond it u grows like ln(lambda_H - lambda), and a 1e-9 shift of lambda_H moves u at
    # lambda_H - 1e-3 by 4e-6
    for λ in range(T.λpast * 0.999, T.λLR; length=41)
        a = source_state(T, λ); b = GP.source_state(P.T, λ)
        @test a.r ≈ b.r rtol = 1e-9
        @test a.u ≈ b.u atol = 1e-7
        @test a.psi ≈ b.psi atol = 1e-7
        @test a.theta ≈ b.theta atol = 1e-8
    end
    λrel, w = default_window(T)
    W = make_window(T, λrel, T.info["lambda_LR"], w)
    nd = source_nodes(T, W, SourceConfig())
    for ω in (0.2, 0.6)
        A = mode_amplitude(nd, -2, 2, 2, ω)
        @printf("isso H(%.1f) = %.6e, noise/|H| = %.1e\n", ω, abs(A.H), A.noise / abs(A.H))
        @test A.noise < 1e-8 * abs(A.H)
    end
end
