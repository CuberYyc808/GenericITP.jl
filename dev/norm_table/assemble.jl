# Assemble the norm table from the one-point tables of the grid points (Cluster, after the ITP_norm_grid array):
#   julia dev/norm_table/assemble.jl <points.csv> <tables dir> <out.csv>     (also writes <out>_laws.csv)
using GenericITP, Printf
import GenericITP as G
pts, dir, out = ARGS
tag = SeparatrixFluxes().tag
es = (0.0, 0.01, 0.03, 0.05, 0.1, 0.2, 0.3, 0.5, 0.7, 0.8, 0.85, 0.9)
io = open(out, "w"); il = open(replace(out, ".csv" => "_laws.csv"), "w")
hdr = "# Precomputed norms of the flux model (GenericITP flux_grid one-point tables), flux table tag $tag.\n" *
      "# Per grid (branch, a, x) of data/separatrix_fluxes.csv and e node e_s: node k of the adiabatic path at ln d.\n"
write(io, hdr, "branch,a,x,e_s,k,ln_d,", join(G.NORM_COLUMNS, ","), ",aE,aQ,aR\n")
write(il, hdr, "branch,a,x,e_s,d_end,Nu_E,Nu_L,G_E,G_L,c_N,r0_over_rp\n")
for l in filter(l -> !startswith(l, "branch"), readlines(pts))
    br, as, xs = split(l, ','); a, x = parse(Float64, as), parse(Float64, xs)
    for e in es
        tb = FluxTable(joinpath(dir, @sprintf("table2_a%.6f_x%+.6f_e%.6f_%s.toml", a, x, e, tag)))
        N = G.NormData(tb); nd = length(N.ld)
        C = N.corr === nothing ? (zeros(nd), fill(x, nd), (zeros(nd) for _ in 1:6)...) : N.corr
        abs(x) == 1 && (C = (C[1], fill(x, nd), C[3:8]...))          # equatorial tables store x_path = 1 for x = -1 too
        for k in 1:nd
            av = N.averages === nothing ? (0.0, 0.0, 0.0) : (N.averages[1][k], N.averages[2][k], N.averages[3][k])
            v = (N.NE[k], N.NL[k], N.kR[k], (c[k] for c in C)..., av...)
            @printf(io, "%s,%s,%s,%.6f,%d,%.15g,%s\n", br, as, xs, e, k, N.ld[k], join((@sprintf("%.12g", y) for y in v), ","))
        end
        sp = tb.separatrix; Es, Ls, ps = Float64(sp["E_s"]), Float64(sp["L_s"]), Float64(sp["p_s"])
        ratio = (2 - 2a * Es / Ls) / (ps / (1 + e))                       # where R_L vanishes, relative to the pericentre
        @printf(il, "%s,%s,%s,%.6f,%.15g,%.15g,%.15g,%.15g,%.15g,%.15g,%.10g\n", br, as, xs, e, exp(N.ld[end]), N.Nu..., N.GN..., N.cN, ratio)
    end
end
close(io); close(il)
println("wrote ", out, " (", filesize(out) ÷ 2^20, " MB)")
