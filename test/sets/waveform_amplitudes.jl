using GenericITP, Test
import KerrGeodesics as KG
const DATA = joinpath(dirname(@__DIR__), "data")

@testset "waveform: a few SN-IBP amplitudes along the eccentric trajectory" begin
    flux = FluxTable(joinpath(DATA, "tables_ecc.toml"))
    T = itp_trajectory(0.9, 0.85, 1.0, 1e-5, 0.5, 0.0; flux=flux, window=read_window(joinpath(DATA, "reference_ecc_eta1e-05_U0.5.toml")))
    λrel, wcfg = default_window(T)
    W = make_window(T, λrel, T.info["lambda_LR"], wcfg)
    nd = source_nodes(T, W, SourceConfig())
    for ω in (0.2, 0.6, -0.5)
        A = mode_amplitude(nd, -2, 2, 2, ω)
        @test isfinite(A.H)
        @test A.noise < 1e-6 * abs(A.H)          # omega = -0.5 (mirror side) is ~1e-4 of the peak
    end
end
