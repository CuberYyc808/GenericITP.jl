using GenericITP, Test
import KerrGeodesics as KG
const DATA = joinpath(dirname(@__DIR__), "data")

@testset "ITP trajectory, generic (x = 0.50184248), U_a = 0.5" begin
    flux = FluxTable(joinpath(DATA, "tables_gen.toml"))
    w = read_window(joinpath(DATA, "reference_gen_eta1e-05_U0.5.toml"))
    T = itp_trajectory(0.9, 0.85, 0.50184248, 1e-5, 0.5, pi / 2; flux=flux, window=w)
    @test T.info["t_LR_raw"] ≈ 397.13940387835856 atol = 2e-3
    @test T.info["phi_LR_raw"] ≈ 32.121674883928 atol = 2e-3
    c = crossing(T)
    @test c.scenario == (c.dE_anchor < 0 ? :ingoing : :outgoing)
end
