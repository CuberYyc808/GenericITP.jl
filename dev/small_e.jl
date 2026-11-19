# Small eccentricity against e = 0 (Cluster): build the table of (a, e_s, x) from GSN fluxes, make the ITP trajectory and
# compare it with isso_trajectory of the same (a, x).
#   julia --project=<Fig. 1 env> dev/small_e.jl <e_s> <x> <outdir>
using GenericITP, Printf
import GenericITP as G
es, x, out = parse(Float64, ARGS[1]), parse(Float64, ARGS[2]), ARGS[3]; mkpath(out)
a = 0.9; mu = 1e-5; tag = @sprintf("a0.9_e%.0e_x%.2f", es, x)
file = joinpath(out, "tables_$(tag)$(get(ENV, "SMALL_E_KR", "1") == "1" ? "" : "_kR0").toml")
if isfile(file)
    tb = FluxTable(file)
else
    d = [0.005, 0.01, 0.02, 0.04, 0.08, 0.15, 0.3]
    ps = G.KG.kerr_geo_separatrix(a, es, x)
    ffile = joinpath(out, "gsn_$tag.toml")
    if isfile(ffile)
        R = G.TOML.parsefile(ffile); Fn = [Tuple(Float64.(v)) for v in R["F"]]; Fu = Tuple(Float64.(R["Fu"]))
    else
        Fn = NTuple{3,Float64}[]
        for di in d
            t = @elapsed F = gsn_fluxes(a, ps + di, es, x); push!(Fn, F)
            @printf("GSN flux d = %.3f: %s (%.0f s)\n", di, F, t); flush(stdout)
        end
        Es, Ls, Qs = G.constants_pex(a, ps, es, x); _, ru = G.separatrix_energy(a, Ls, Qs, ps / (1 + es), Es)
        t = @elapsed Fu = gsn_fluxes(a, ru, 0.0, x); @printf("GSN flux unstable orbit r_u = %.6f: %s (%.0f s)\n", ru, Fu, t)
        open(io -> G.TOML.print(io, Dict("d" => d, "F" => [collect(F) for F in Fn], "Fu" => collect(Fu))), ffile, "w")
    end
    Fu = abs(x) == 1 ? (Fu[1], Fu[2], 0.0) : Fu
    kr = get(ENV, "SMALL_E_KR", "1") == "1"
    t = @elapsed tb = build_flux_table(a, es, x, d, Fn, collect(Fu); mu=mu, file=file, radial_force=kr); @printf("table built in %.0f s (radial force %s)\n", t, kr)
    write_flux_table(file, tb)
end
χ = abs(x) == 1 ? 0.0 : pi / 2
for U in (0.1, 0.5, 0.9)
    t = @elapsed T = itp_trajectory(a, es, x, mu, U, χ; flux=tb, n_back=3)
    I = T.info; c = I["crossing"]
    @printf("e_s %.0e x %.2f U %.1f: %.0f s, dE_-/Dm %.4f W/Dm %.4f, %s (%s), E_LR %.12f L_LR %.12f Q_LR %.8e, t_LR %.4f\n", es, x, U, t,
            I["dE_minus"] / I["Dm"], (I["dE_plus"] - I["dE_minus"]) / I["Dm"], c.scenario, c.root_class, T.E, T.L, T.Q, I["t_LR_raw"])
    C = cycle_fluxes(T); println("   cycle fluxes dE_rel: ", [round(r.dE_rel; sigdigits=3) for r in C])
end
I = isso_data_cached(a, x); S = isso_trajectory(a, x, mu, χ; isso=I)
@printf("e = 0 (isso_trajectory): E_LR %.12f L_LR %.12f Q_LR %.8e; ISSO E %.12f L %.12f\n", S.E, S.L, S.Q, I.E, I.L)
@printf("table separatrix constants: E_s %.12f L_s %.12f Q_s %.8e\n", tb.separatrix["E_s"], tb.separatrix["L_s"], tb.separatrix["Q_s"])
