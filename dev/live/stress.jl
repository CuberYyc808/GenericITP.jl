# itp_trajectory across the parameter space, one case per job (Cluster): run time step by step and the basic numbers.
#   julia dev/live/stress.jl a e x mu U chi n_back
using GenericITP, Printf
a, e, x, mu, U, chi = parse.(Float64, ARGS[1:6]); nb = parse(Int, ARGS[7])
println("case a $a e $e x $x mu $mu U_a $U chi_a $chi n_back $nb"); flush(stdout)
itp_trajectory(0.9, 0.6, 0.5, 1e-5, 0.2, 1.0)                      # compile
t0 = time(); T = itp_trajectory(a, e, x, mu, U, chi; n_back=nb); t = time() - t0
i = T.info
@printf("   %.2f s (window %.2f with %d tests, legs %.2f); %d nodes, %d torus averages\n", t, i["seconds_window"], i["window_tests"], i["seconds_legs"], i["norm_nodes"], i["torus_averages"])
@printf("   dE- %.6e dE+ %.6e Dm %.6e | t_LR %.6f phi_LR %.6f | %s | mass shell at LR %.1e\n", i["dE_minus"], i["dE_plus"], i["Dm"], i["t_LR_raw"],
        i["phi_LR_raw"], i["crossing"].scenario, i["mass_shell_LR"])
t0 = time(); T2 = itp_trajectory(a, e, x, mu, min(U + 0.3, 0.95), chi; n_back=nb, window=anchor_window(T))
@printf("   another U_a with the same window: %.2f s, t_LR %.6f\n", time() - t0, T2.info["t_LR_raw"]); flush(stdout)
