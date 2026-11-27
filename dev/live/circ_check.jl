# Circular (ISSO/ISCO) trajectories (Cluster): run time, integrator steps of the history, and the spread of t_LR over chi_a
# for equatorial orbits (where chi_a must not matter: the spread is the rounding floor of the history).
#   julia dev/live/circ_check.jl
using GenericITP, Printf
steps(T) = (s = hasproperty(T.forward, :stats) ? T.forward : T.forward.sol; (s.stats.naccept, s.stats.nreject))
for (a, x) in ((0.9, -1.0), (0.9, 1.0), (0.0, 1.0), (0.9, 0.5))
    I = isso_data_cached(a, x); isso_trajectory(a, x, 1e-5, 1.0; isso=I)
    t = @elapsed T = isso_trajectory(a, x, 1e-5, 1.0; isso=I)
    T2 = isso_trajectory(a, x, 1e-5, 2.0; isso=I)
    @printf("a %.1f x %+.1f: %.3f s, history %s steps (accepted, rejected); t_LR %.10f (chi 1) %.10f (chi 2), diff %.2e; phi_LR diff %.2e; lambda_ref %.12f\n",
            a, x, t, steps(T), T.info["t_LR_raw"], T2.info["t_LR_raw"], T.info["t_LR_raw"] - T2.info["t_LR_raw"],
            T.info["phi_LR_raw"] - T2.info["phi_LR_raw"], T.info["lambda_ref"]); flush(stdout)
end
