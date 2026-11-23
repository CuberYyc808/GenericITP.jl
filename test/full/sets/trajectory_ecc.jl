using GenericITP, Test
import KerrGeodesics as KG
const DATA = joinpath(dirname(@__DIR__), "data")

@testset "ITP trajectory, eccentric (a = 0.9, e = 0.85, x = 1), against the Python reference" begin
    flux = FluxTable(joinpath(DATA, "tables_ecc.toml"))
    w = read_window(joinpath(DATA, "reference_ecc_eta1e-05_U0.5.toml"))
    T = itp_trajectory(0.9, 0.85, 1.0, 1e-5, 0.5, 0.0; flux=flux, window=w)
    @test T.info["t_LR_raw"] ≈ 263.4548203912807 atol = 2e-3
    @test T.info["phi_LR_raw"] ≈ 34.76346908053145 atol = 2e-3
    @test T.info["mass_shell_LR"] < 1e-7
    @test length(T.info["apocentres"]) == 4                 # three earlier apocentres and the anchor
    @test isempty(T.info["forward_pericentres"])            # the anchor is the last apocentre
    s = source_state(T, lambda_horizon(T) - 1e-6)
    @test s.x < 1e-3                                        # ends on the horizon
end
