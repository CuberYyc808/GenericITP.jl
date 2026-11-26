# build_flux_table after the split into table_rates / NormData / assemble_table reproduces a table of the grid run.
using GenericITP, Printf
dir = ARGS[1]; tag = SeparatrixFluxes().tag; out = mktempdir()
for (a, x, e) in ((0.894601, 0.112144, 0.3), (0.527633, 0.560268, 0.0), (0.828036, 1.0, 0.1))
    grid = flux_grid(a, x; norms=nothing, e_nodes=(e == 0 ? () : (e,)), cache_dir=out)
    new = grid.tables[end]
    old = FluxTable(joinpath(dir, @sprintf("table2_a%.6f_x%+.6f_e%.6f_%s.toml", a, x, e, tag)))
    l = old.norm[1].x
    @printf("a %.6f x %+.3f e %.2f: max |rel| N_E %.1e N_L %.1e k_R %.1e, nodes equal %s\n", a, x, e,
            maximum(abs(new.norm[1](v) / old.norm[1](v) - 1) for v in l), maximum(abs(new.norm[2](v) / old.norm[2](v) - 1) for v in l),
            maximum(abs(new.norm[3](v) - old.norm[3](v)) / max(1e-300, abs(old.norm[3](v))) for v in l), new.norm[1].x == l)
end
