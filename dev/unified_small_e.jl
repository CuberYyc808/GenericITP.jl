# The small-e branch on the eccentric-branch flux model (Cluster):
#   1. table of the separatrix point e_s = 0 (the ISSO) from GSN fluxes of circular orbits, k_R = 0;
#   2. isso_trajectory with that table against the constant-flux (Ori-Thorne) version at e = 0;
#   3. e = 0 ... 0.05 with four epicycle phases, for comparison with the eccentric branch at e_s = 0.03, 0.05.
#   julia --project=<Fig. 1 env> dev/unified_small_e.jl <x> <outdir>
using GenericITP, Printf
import GenericITP as G
x, out = parse(Float64, ARGS[1]), ARGS[2]; mkpath(out); a = 0.9; mu = 1e-5; χ = abs(x) == 1 ? 0.0 : pi / 2
I = isso_data_cached(a, x)
file = joinpath(out, @sprintf("tables_a0.9_e0_x%.2f.toml", x))
if isfile(file)
    tb = FluxTable(file)
else
    d = [0.005, 0.01, 0.02, 0.04, 0.08, 0.15, 0.3]; Fn = NTuple{3,Float64}[]
    for di in d
        t = @elapsed F = gsn_fluxes(a, I.rI + di, 0.0, x); push!(Fn, F); @printf("GSN flux d = %.3f: %s (%.0f s)\n", di, F, t); flush(stdout)
    end
    Fu = [I.Edot, I.Ldot, abs(x) == 1 ? 0.0 : I.Qdot]
    t = @elapsed tb = build_flux_table(a, 0.0, x, d, Fn, Fu; mu=mu, radial_force=false, file=file); @printf("table built in %.0f s\n", t)
    write_flux_table(file, tb)
end
ref(T) = (s = source_state(T, T.info["lambda_ref"]); sL = source_state(T, T.info["lambda_LR"]); sL.t - s.t)
T0 = isso_trajectory(a, x, mu, χ; isso=I)
@printf("constant ISSO flux, e = 0: E_LR %.12f L_LR %.12f t(start->LR) %.4f t(ref->LR) %.4f\n", T0.E, T0.L, T0.info["t_LR_raw"], ref(T0))
open(joinpath(out, @sprintf("unified_x%.2f.csv", x)), "w") do io
    println(io, "x,e,phase,seconds,e_last_apo,n_radial_apo,E_LR,L_LR,Q_LR,dE_LR_vs_OT,t_LR_raw,t_ref_LR")
    for e in (0.0, 1e-4, 1e-3, 3e-3, 1e-2, 2e-2, 3e-2, 5e-2), phase in (e == 0 ? (0.0,) : (0.0, pi / 2, pi, 3pi / 2))
        t = @elapsed T = isso_trajectory(a, x, mu, χ; e=e, phase=phase, isso=I, flux=tb)
        J = T.info
        println(io, join(Any[x, e, phase, round(t; digits=1), J["e_last_apocentre"], length(J["radial_apocentres"]), T.E, T.L, T.Q,
                             T.E - T0.E, J["t_LR_raw"], ref(T)], ",")); flush(io)
        @printf("e %.0e phase %.2f: %.1f s, e_last %.4f, E_LR %.12f (vs OT %+.2e), t(start->LR) %.3f\n", e, phase, t, J["e_last_apocentre"],
                T.E, T.E - T0.E, J["t_LR_raw"]); flush(stdout)
    end
end
