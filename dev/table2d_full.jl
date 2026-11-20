# The grid model over the whole range of e (Cluster): nodes e_s = 0, 0.01, 0.03, 0.05, 0.1, 0.2, 0.3, 0.5, 0.7 (and 0.85),
# anchor start, U_a = 0.1 and 0.5, e = 0.03 ... 0.8: continuity (finite-difference slopes), and the grid against the
# one-point tables at the nodes.   julia --project=<Fig. 1 env> dev/table2d_full.jl <x> <outdir>
using GenericITP, Printf
import GenericITP as G
x, out = parse(Float64, ARGS[1]), ARGS[2]; a = 0.9; mu = 1e-5; χ = abs(x) == 1 ? 0.0 : pi / 2
onept(e) = FluxTable(joinpath(out, "small_e", @sprintf("tables_a0.9_e%.0e_x%.2f.toml", e, x)))
nodes = [1e-2, 3e-2, 5e-2, 1e-1, 2e-1, 3e-1, 5e-1, 7e-1]
abs(x) == 1 || isfile(joinpath(out, "small_e", @sprintf("tables_a0.9_e%.0e_x%.2f.toml", 0.85, x))) && push!(nodes, 0.85)
tabs = [FluxTable(joinpath(out, "unified", @sprintf("tables_a0.9_e0_x%.2f.toml", x))); onept.(nodes)]
abs(x) == 1 && push!(tabs, FluxTable(joinpath(@__DIR__, "..", "test", "data", "tables_ecc.toml")))
tb2 = FluxTable2D(tabs); println("grid nodes e_s = ", tb2.es)
row(T) = @sprintf("t_LR %.5f phi_LR %.6f E_LR %.10f L_LR %.10f", T.info["t_LR_raw"], T.info["phi_LR_raw"], T.E, T.L)
println("== grid vs one-point tables at the nodes (U_a = 0.5)")
for e in (0.2, 0.3, 0.5, 0.7)
    A = itp_trajectory(a, e, x, mu, 0.5, χ; flux=onept(e)); B = itp_trajectory(a, e, x, mu, 0.5, χ; flux=tb2)
    @printf("e %.2f: dt_LR %+.3e dphi_LR %+.3e dE_LR %+.2e  (one-point %s)\n", e, B.info["t_LR_raw"] - A.info["t_LR_raw"],
            B.info["phi_LR_raw"] - A.info["phi_LR_raw"], B.E - A.E, row(A)); flush(stdout)
end
println("== continuity in e")
for U in (0.1, 0.5)
    prev = nothing
    for e in vcat(0.03:0.01:0.1, 0.12:0.02:0.3, 0.35:0.05:0.8)
        T = try itp_trajectory(a, e, x, mu, U, χ; flux=tb2) catch err; @printf("U %.1f e %.2f: %s\n", U, e, first(sprint(showerror, err), 100)); continue end
        @printf("U %.1f e %.2f: %s%s\n", U, e, row(T), prev === nothing ? "" :
                @sprintf(", slopes d(t_LR)/de %+.3e d(phi_LR)/de %+.3e", (T.info["t_LR_raw"] - prev[2]) / (e - prev[1]), (T.info["phi_LR_raw"] - prev[3]) / (e - prev[1])))
        prev = (e, T.info["t_LR_raw"], T.info["phi_LR_raw"]); flush(stdout)
    end
end
