# Collect the eight GSN points of a table into the flux cache gsn_<tag>.toml that dev/small_e.jl reads.
#   julia --project=<Fig. 1 env> dev/assemble_points.jl <e_s> <x> <outdir>
using GenericITP, Printf
import GenericITP as G
es, x, out = parse(Float64, ARGS[1]), parse(Float64, ARGS[2]), ARGS[3]
tag = @sprintf("a0.9_e%.0e_x%.2f", es, x)
P = [G.TOML.parsefile(joinpath(out, "points", "$(tag)_$(k).toml")) for k in 1:8]
F = [P[k]["F"] for k in 1:7]; Fu = P[8]["F"]; abs(x) == 1 && (Fu[3] = 0.0)
open(io -> G.TOML.print(io, Dict("d" => [0.005, 0.01, 0.02, 0.04, 0.08, 0.15, 0.3], "F" => F, "Fu" => Fu)), joinpath(out, "gsn_$tag.toml"), "w")
println("assembled ", tag)
