# The Julia table builder against the Python-built production tables (Cluster): rebuild tables_{ecc,gen}.toml from their
# own GSN nodes and unstable-orbit fluxes, compare the norms, corrections and laws, and the trajectory they give.
using GenericITP, Printf
import GenericITP as G
const DATA = joinpath(@__DIR__, "..", "test", "data")
for (case, x, χ) in (("ecc", 1.0, 0.0), ("gen", 0.50184248, pi / 2))
    P = FluxTable(joinpath(DATA, "tables_$case.toml"))
    d = exp.(P.rate[1].x); Fn = [(P.rate[1](log(di)), P.rate[2](log(di)), P.rate[3](log(di))) for di in d]
    t = @elapsed J = build_flux_table(0.9, 0.85, x, d, Fn, collect(P.seplaw.Fu); separatrix=P.separatrix, eg=P.eg, pg=P.pg,
                                      G_sep=collect(P.seplaw.G))
    R = G.TOML.parsefile(joinpath(DATA, "tables_$case.toml"))["norms"]
    for (k, key) in enumerate(("NE", "NL", "kR_over_unit"))
        v = Float64.(R[key]); ln = log.(Float64.(R["d"]))
        println("  ", key, " node rel diffs: ", [round(J.norm[k](ln[i]) / v[i] - 1; sigdigits=2) for i in 1:4:length(v)])
    end
    @printf("%s: built in %.1f s\n", case, t)
    ld = P.norm[1].x
    for (k, n) in enumerate(("N_E", "N_L", "k_R"))
        @printf("  %s: max rel diff at the nodes %.2e\n", n, maximum(abs(J.norm[k](l) / P.norm[k](l) - 1) for l in ld))
    end
    for k in 1:3
        @printf("  rate %d: max rel diff (midpoints) %.2e\n", k, maximum(abs(J.rate[k](l) / P.rate[k](l) - 1) for l in (P.rate[1].x[1:end-1] .+ P.rate[1].x[2:end]) ./ 2; init=0.0))
    end
    C, D = J.correction, P.correction
    for k in 1:3
        @printf("  c_e[%d] max abs diff %.2e (scale %.2e), c_x[%d] %.2e (scale %.2e)\n", k, maximum(abs(C.ce[k](l) - D.ce[k](l)) for l in ld),
                maximum(abs(D.ce[k](l)) for l in ld), k, maximum(abs(C.cx[k](l) - D.cx[k](l)) for l in ld), maximum(abs(D.cx[k](l)) for l in ld))
    end
    @printf("  e_path max diff %.2e, x_path %.2e\n", maximum(abs(C.epath(l) - D.epath(l)) for l in ld), maximum(abs(C.xpath(l) - D.xpath(l)) for l in ld))
    @printf("  sep law G %s vs %s, c %s vs %s\n", J.seplaw.G, P.seplaw.G, J.seplaw.c, P.seplaw.c)
    @printf("  norm law Nu %s vs %s, G %s vs %s\n", J.normlaw.Nu, P.normlaw.Nu, J.normlaw.G, P.normlaw.G)
    w = read_window(joinpath(DATA, "reference_$(case)_eta1e-05_U0.5.toml"))
    TP = itp_trajectory(0.9, 0.85, x, 1e-5, 0.5, χ; flux=P, window=w)
    TJ = itp_trajectory(0.9, 0.85, x, 1e-5, 0.5, χ; flux=J, window=w)
    @printf("  trajectory (pinned window): t_LR %.6f vs %.6f, phi_LR %.6f vs %.6f, lambda_past %.6f vs %.6f\n",
            TJ.info["t_LR_raw"], TP.info["t_LR_raw"], TJ.info["phi_LR_raw"], TP.info["phi_LR_raw"], TJ.λpast, TP.λpast)
end
