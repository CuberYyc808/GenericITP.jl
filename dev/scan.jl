# Trajectory scan over (U_a, chi_a, mu, n_back) with the two flux tables (Cluster, 1 core per job).
#   julia --project=<Fig. 1 env> dev/scan.jl <case ecc|gen> <mu> <chi_a> <U list, comma> <n_back list, comma> <out.csv>
# The window is bisected once per (case, mu, chi_a) and shared by the U values. Per trajectory: the checks that define an
# ITP trajectory (no pericentre on the forward leg, n_back apocentres behind), mass shell, crossing scenario against the
# sign of dE_a, hand-over polar error, landmarks, and the per-cycle flux check of the backward history.
using GenericITP, Printf
const DATA = joinpath(@__DIR__, "..", "test", "data")
case, mu, chi = ARGS[1], parse(Float64, ARGS[2]), parse(Float64, ARGS[3])
Us = parse.(Float64, split(ARGS[4], ",")); NBs = parse.(Int, split(ARGS[5], ",")); out = ARGS[6]
x = case == "ecc" ? 1.0 : 0.50184248
flux = FluxTable(joinpath(DATA, "tables_$case.toml"))
ref = read_window(joinpath(DATA, "reference_$(case)_eta1e-05_U0.5.toml"))
pinned = mu == 1e-5 && chi == (case == "ecc" ? 0.0 : pi / 2)
tw = @elapsed T0 = itp_trajectory(0.9, 0.85, x, mu, 0.5, chi; flux=flux, window=pinned ? ref : nothing)
w = (Dm=T0.info["Dm"], dE_minus=T0.info["dE_minus"], dE_plus=T0.info["dE_plus"])
@printf("%s mu %.0e chi %.4f: window %s in %.1f s, dE_-/Dm %.6f, W/Dm %.6f\n", case, mu, chi, pinned ? "pinned" : "bisected", tw,
        w.dE_minus / w.Dm, (w.dE_plus - w.dE_minus) / w.Dm)
open(out, "w") do io
    println(io, "case,mu,chi_a,U_a,n_back,seconds,dEm_over_Dm,W_over_Dm,dE_a,n_fwd_peri,n_apo,lambda_past,t_LR,phi_LR,lambda_LR,lambda_H,",
                "u_LR,mass_shell_LR,mass_shell_first_apo,polar_error,scenario,root_class,lambda_cross,whirl_turns,",
                "cyc1_dE,cyc3_dE,cyc8_dE,cyc16_dE,cyc_last_dE,cyc_last_d,cyc_last_dL")
    for nb in NBs, U in Us
        t = @elapsed T = itp_trajectory(0.9, 0.85, x, mu, U, chi; flux=flux, window=w, n_back=nb)
        I = T.info; c = I["crossing"]; C = cycle_fluxes(T)
        cyc(k) = k <= length(C) ? C[k].dE_rel : NaN
        # final-passage whirl: azimuth turned on the forward leg after its last turning point while r < 1.15 r_u
        λs = range(0.0, T.λLR; length=20001); ys = [T.forward(l) for l in λs]
        whirl = sum((ys[i+1][5] - ys[i][5]) for i in 1:length(ys)-1 if ys[i][1] < 1.15 * I["r_u"]; init=0.0) / 2pi
        println(io, join(Any[case, mu, chi, U, nb, round(t; digits=2), w.dE_minus / w.Dm, (w.dE_plus - w.dE_minus) / w.Dm, I["dE_a"],
            length(I["forward_pericentres"]), length(I["apocentres"]) - 1, T.λpast, I["t_LR_raw"], I["phi_LR_raw"], I["lambda_LR"],
            lambda_horizon(T), source_state(T, I["lambda_LR"]).u, I["mass_shell_LR"], I["mass_shell_first_apo"], I["polar_match_error"],
            c.scenario, c.root_class, c.lambda_cross, whirl, cyc(1), cyc(3), cyc(8), cyc(16), C[end].dE_rel, C[end].d, C[end].dL_rel], ","))
        flush(io)
        @printf("  U %.2f n_back %d: %.1f s, t_LR %.4f, %s (%s), whirl %.3f, last cycle d %.3f dE %.1e\n", U, nb, t, I["t_LR_raw"],
                c.scenario, c.root_class, whirl, C[end].d, C[end].dE_rel)
    end
end
