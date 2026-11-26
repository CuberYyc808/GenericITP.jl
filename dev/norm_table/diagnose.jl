# Where the interpolated norms differ from the directly built tables (Cluster): per e node, the largest relative
# differences of N_E, N_L and k_R and their ln d, for x interpolation over all nodes and over |x| >= 0.1 only;
# and the error of the e = 0.85 trajectories.   julia dev/norm_table/diagnose.jl <tables_val> <norm csv> a x ...
using GenericITP, Printf
import GenericITP as G
dir, file = ARGS[1], ARGS[2]; NT = NormTable(file); S = SeparatrixFluxes()
for k in 3:2:length(ARGS)
    a, x = parse(Float64, ARGS[k]), parse(Float64, ARGS[k+1])
    direct = flux_grid(a, x; norms=nothing, cache_dir=dir)
    println("==== a $a x $x")
    for xmin in (0.0, 0.1)
        println("  xmin = $xmin")
        for (A, e) in zip(direct.tables, NT.es)
            n = G.norm_node(NT, a, x, e; xmin=xmin); N = G.NormData(n, e, x)
            l = A.norm[1].x; m = min(length(l), length(N.ld))
            rE = [abs(N.NE[i] / A.norm[1](N.ld[i]) - 1) for i in 1:m]; rK = [abs(N.kR[i] - A.norm[3](N.ld[i])) / max(abs(A.norm[3](N.ld[i])), 1.0) for i in 1:m]
            iE = argmax(rE); iK = argmax(rK)
            @printf("    e_s %.2f: d_end direct %.4f interp %.4f | N_E %.1e at ln d %.2f | k_R abs/max(1,|k_R|) %.1e at ln d %.2f (direct %.3e interp %.3e)\n",
                    e, exp(l[end]), n.dend, rE[iE], N.ld[iE], rK[iK], N.ld[iK], A.norm[3](N.ld[iK]), N.kR[iK])
        end
    end
    try
        itp_trajectory(a, 0.85, x, 1e-5, 0.5, 0.3; flux=direct)
    catch err
        print("  e = 0.85 direct: "); showerror(stdout, err); println()
    end
end
