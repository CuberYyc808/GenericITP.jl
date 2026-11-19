# The regular small-e branch (isso_trajectory with an epicycle) against e = 0: continuity as e -> 0 (Cluster).
#   julia --project=<Fig. 1 env> dev/small_e_branch.jl <x> <out.csv>
using GenericITP, Printf
x = parse(Float64, ARGS[1]); out = ARGS[2]; a = 0.9; mu = 1e-5; χ = pi / 2
I = isso_data_cached(a, x)
ref(T) = (s = source_state(T, T.info["lambda_ref"]); sL = source_state(T, T.info["lambda_LR"]); (sL.t - s.t, sL.phi - s.phi))
T0 = isso_trajectory(a, x, mu, χ; isso=I); dt0, dp0 = ref(T0)
open(out, "w") do io
    println(io, "x,e,phase,seconds,amplitude,e_last_apo,n_radial_apo,dt_ref_LR,dphi_ref_LR,ddt,ddphi,E_LR,L_LR,Q_LR,dE_LR,dL_LR,t_LR_raw,dt_total")
    for e in (0.0, 1e-5, 3e-5, 1e-4, 3e-4, 1e-3, 3e-3, 1e-2, 3e-2), phase in (e == 0 ? (0.0,) : (0.0, pi / 2, pi, 3pi / 2))
        t = @elapsed T = isso_trajectory(a, x, mu, χ; e=e, phase=phase, isso=I)
        dt, dp = ref(T); I_ = T.info
        println(io, join(Any[x, e, phase, round(t; digits=2), I_["epicycle_amplitude"], I_["e_last_apocentre"], length(I_["radial_apocentres"]),
                             dt, dp, dt - dt0, dp - dp0, T.E, T.L, T.Q, T.E - T0.E, T.L - T0.L, I_["t_LR_raw"], I_["t_LR_raw"] - T0.info["t_LR_raw"]], ","))
        flush(io)
        @printf("x %.1f e %.0e phase %.2f: %.1f s, e_last %.3e, t(start->LR) %+.3e, t(ref->LR) %+.2e, E_LR %+.2e, L_LR %+.2e\n", x, e, phase, t,
                I_["e_last_apocentre"], I_["t_LR_raw"] - T0.info["t_LR_raw"], dt - dt0, T.E - T0.E, T.L - T0.L); flush(stdout)
    end
end
