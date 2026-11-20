using GenericITP, Test
import KerrGeodesics as KG
const DATA = joinpath(dirname(@__DIR__), "data")

@testset "anchor window bisection reproduces the reference (gen), brackets of Algorithm 1" begin
    flux = FluxTable(joinpath(DATA, "tables_gen.toml"))
    T = itp_trajectory(0.9, 0.85, 0.50184248, 1e-5, 0.5, pi / 2; flux=flux)
    ref = read_window(joinpath(DATA, "reference_gen_eta1e-05_U0.5.toml"))
    @test T.info["dE_minus"] ≈ ref.dE_minus atol = 1e-10
    @test T.info["dE_plus"] ≈ ref.dE_plus atol = 1e-10
    @test -ref.Dm < ref.dE_minus < 0 < ref.dE_plus < ref.Dm
end
