# a = 0 exactly (Schwarzschild): run every entry point, print the error and stack trace where one fails, and compare with
# a = 1e-6 (continuity). Cluster.  julia dev/a0_check.jl <case>
using GenericITP, Printf
import KerrGeodesics as KG
case = ARGS[1]
function step(f, name)
    try
        t = @elapsed v = f(); @printf("%-40s ok (%.1f s)\n", name, t); v
    catch err
        println(name, "  FAILED: "); showerror(stdout, err, catch_backtrace()); println(); nothing
    end
end
for a in (0.0, 1e-6)
    println("==== a = ", a, ", case ", case)
    if case == "isso"
        for x in (1.0, 0.5, -0.5)
            T = step(() -> isso_trajectory(a, x, 1e-5, 0.3), "isso_trajectory x = $x")
            T === nothing || @printf("   t_LR %.10f phi_LR %.10f\n", T.info["t_LR_raw"], T.info["phi_LR_raw"])
        end
    else
        e, x = parse(Float64, ARGS[2]), parse(Float64, ARGS[3])
        S = step(() -> FluxSlice(SeparatrixFluxes(), a, x), "FluxSlice")
        S === nothing || println("   fluxes(d=0.01, e) = ", fluxes(S, 0.01, e))
        tb = step(() -> flux_grid(a, x), "flux_grid")
        tb === nothing && continue
        T = step(() -> itp_trajectory(a, e, x, 1e-5, 0.5, 0.3; flux=tb), "itp_trajectory e = $e x = $x")
        T === nothing && continue
        @printf("   t_LR %.10f phi_LR %.10f  E_LR %.12f L_LR %.12f Q_LR %.6e\n", T.info["t_LR_raw"], T.info["phi_LR_raw"],
                T.info["E_LR"], T.info["L_LR"], T.info["Q_LR"])
        step(() -> crossing(T), "crossing")
        step(() -> [source_state(T, l) for l in range(lambda_past(T), lambda_horizon(T) - 1e-6; length=200)], "source_state along")
        W = step(() -> (λ, c) = default_window(T), "default_window")
        nd = step(() -> source_nodes(T, make_window(T, W[1], T.info["lambda_LR"], W[2]), SourceConfig()), "source_nodes")
        nd === nothing || step(() -> mode_amplitude(nd, -2, 2, 2, 0.4), "mode_amplitude (2,2) omega 0.4")
    end
end
