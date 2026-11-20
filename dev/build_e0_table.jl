# Rebuild the e_s = 0 table (GSN fluxes of circular orbits, k_R = 0) and print its x correction.
#   julia --project=<Fig. 1 env> dev/build_e0_table.jl <x> <outfile>
using GenericITP, Printf
x, file = parse(Float64, ARGS[1]), ARGS[2]; a = 0.9
I = isso_data_cached(a, x)
d = [0.005, 0.01, 0.02, 0.04, 0.08, 0.15, 0.3]
Fn = [gsn_fluxes(a, I.rI + di, 0.0, x) for di in d]
tb = build_flux_table(a, 0.0, x, d, Fn, [I.Edot, I.Ldot, abs(x) == 1 ? 0.0 : I.Qdot]; radial_force=false, file=file)
write_flux_table(file, tb)
C = tb.correction
C === nothing || for l in C.cx[1].x[1:8:end]; @printf("ln d %.2f: dlnNE/dx %.3e dlnNL/dx %.3e\n", l, C.cx[1](l), C.cx[2](l)); end
A = FluxTable(joinpath(dirname(dirname(file)), "small_e", "tables_a0.9_e5e-02_x0.50.toml")).correction
for l in A.cx[1].x[1:8:end]; @printf("e_s = 0.05 table, ln d %.2f: dlnNE/dx %.3e dlnNL/dx %.3e, dlnNE/de %.3e\n", l, A.cx[1](l), A.cx[2](l), A.ce[1](l)); end
