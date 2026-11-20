# One model on a grid in e (FluxTable2D) for a = 0.9, x (Cluster):
#   1. against the one-point tables at e_s = 0.03, 0.05, 0.1 (anchor start, U_a = 0.5);
#   2. continuity in e of the anchor-start trajectories, e = 0.01 ... 0.1 (U_a = 0.1, 0.5);
#   3. the small-e start (epicycle on the adiabatic branch) on the same model, e = 0 ... 0.03.
#   julia --project=<Fig. 1 env> dev/table2d.jl <x> <outdir>
using GenericITP, Printf
import GenericITP as G
x, out = parse(Float64, ARGS[1]), ARGS[2]; a = 0.9; mu = 1e-5; χ = abs(x) == 1 ? 0.0 : pi / 2
one(e) = FluxTable(joinpath(out, "small_e", @sprintf("tables_a0.9_e%.0e_x%.2f.toml", e, x)))
T0 = FluxTable(joinpath(out, "unified", @sprintf("tables_a0.9_e0_x%.2f.toml", x)))
tb2 = FluxTable2D([T0, one(1e-2), one(3e-2), one(5e-2), one(1e-1)])
row(T) = @sprintf("t_LR %.5f phi_LR %.6f E_LR %.10f L_LR %.10f", T.info["t_LR_raw"], T.info["phi_LR_raw"], T.E, T.L)
println("== 1. grid model vs one-point tables (U_a = 0.5)")
for e in (0.03, 0.05, 0.1)
    A = itp_trajectory(a, e, x, mu, 0.5, χ; flux=one(e)); B = itp_trajectory(a, e, x, mu, 0.5, χ; flux=tb2)
    @printf("e %.2f one-point: %s\n          grid:      %s  (dt_LR %+.3e dphi_LR %+.3e)\n", e, row(A), row(B),
            B.info["t_LR_raw"] - A.info["t_LR_raw"], B.info["phi_LR_raw"] - A.info["phi_LR_raw"]); flush(stdout)
end
println("== 2. anchor start on the grid model, continuity in e")
for U in (0.1, 0.5)
    prev = nothing
    for e in (0.01, 0.015, 0.02, 0.025, 0.03, 0.035, 0.04, 0.045, 0.05, 0.06, 0.07, 0.08, 0.09, 0.1)
        T = try itp_trajectory(a, e, x, mu, U, χ; flux=tb2) catch err; @printf("U %.1f e %.3f: %s\n", U, e, first(sprint(showerror, err), 120)); continue end
        @printf("U %.1f e %.3f: %s, crossing %s%s\n", U, e, row(T), T.info["crossing"].scenario,
                prev === nothing ? "" : @sprintf(", d(t_LR)/de %+.3e d(phi_LR)/de %+.3e", (T.info["t_LR_raw"] - prev[2]) / (e - prev[1]), (T.info["phi_LR_raw"] - prev[3]) / (e - prev[1])))
        prev = (e, T.info["t_LR_raw"], T.info["phi_LR_raw"]); flush(stdout)
    end
end
println("== 3. small-e start on the grid model")
I = isso_data_cached(a, x)
for e in (0.0, 1e-4, 1e-3, 3e-3, 0.01, 0.02, 0.03), phase in (e == 0 ? (0.0,) : (0.0, pi))
    T = isso_trajectory(a, x, mu, χ; e=e, phase=phase, isso=I, flux=tb2)
    @printf("e %.0e phase %.2f: e_last_apo %.4f, t(start->LR) %.4f, E_LR %.10f L_LR %.10f\n", e, phase, T.info["e_last_apocentre"],
            T.info["t_LR_raw"], T.E, T.L); flush(stdout)
end
