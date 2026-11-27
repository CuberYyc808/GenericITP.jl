# Each file in sets/ is self-contained, so the sets can also run as separate processes (on the Cluster one job each:
# julia test/full/sets/<name>.jl). Here they run one after the other.
using Test

const SETS = ["publication_table", "live_flux", "a0_symmetry", "kerr_potentials", "trajectory_ecc", "trajectory_gen", "window_ecc",
              "window_gen", "waveform_amplitudes"]

@testset "GenericITP" begin
    for s in SETS
        @eval Module() include($(joinpath(@__DIR__, "sets", s * ".jl")))
    end
end
