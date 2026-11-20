using GenericITP, Test
import KerrGeodesics as KG
const DATA = joinpath(dirname(@__DIR__), "data")

@testset "anchor window bisection reproduces the reference (ecc)" begin
    # the bisection sits on the separatrix and reproduces only to its own noise (Julia vs Python 2-9e-12)
    flux = FluxTable(joinpath(DATA, "tables_ecc.toml"))
    T = itp_trajectory(0.9, 0.85, 1.0, 1e-5, 0.5, 0.0; flux=flux)          # bisected window
    ref = read_window(joinpath(DATA, "reference_ecc_eta1e-05_U0.5.toml"))
    @test T.info["dE_minus"] ≈ ref.dE_minus atol = 1e-10
    @test T.info["dE_plus"] ≈ ref.dE_plus atol = 1e-10
end
