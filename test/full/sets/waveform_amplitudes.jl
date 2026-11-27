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

@testset "waveform: coarse node sets and the time-domain transform" begin
    flux = FluxTable(joinpath(DATA, "tables_ecc.toml"))
    T = itp_trajectory(0.9, 0.85, 1.0, 1e-5, 0.5, 0.0; flux=flux, window=read_window(joinpath(DATA, "reference_ecc_eta1e-05_U0.5.toml")))
    λrel, wcfg = default_window(T); W = make_window(T, λrel, T.info["lambda_LR"], wcfg)
    cfg = GenericITP.with(SourceConfig(); wband=12.0)
    nd = source_nodes(T, W, cfg); co = GenericITP.coarse_nodes(T, W, cfg)
    @test [c[1] for c in co] == [0.75, 1.5, 3.0, 6.0] && all(length(co[k][2]) < length(co[k+1][2]) for k in 1:3)
    for (b, ndb) in co, ω in (0.2b, -0.45b)          # a coarse set serves |omega| <= b/2: H as on the full set, within its noise
        A = mode_amplitude(nd, -2, 2, 2, ω); B = mode_amplitude(ndb, -2, 2, 2, ω)
        @test abs(A.H - B.H) <= 10 * A.noise
    end
    b, ndb = co[2]; ω = 0.9 * b / 2                   # the blend between two sets: f = 0 and f = 1 give the two sets
    @test GenericITP.blended_amplitude(ndb, nothing, co[3][2], nothing, 0.0, -2, 2, 2, ω).H ≈ mode_amplitude(ndb, -2, 2, 2, ω).H rtol = 1e-13
    @test GenericITP.blended_amplitude(ndb, nothing, co[3][2], nothing, 1.0, -2, 2, 2, ω).H == mode_amplitude(co[3][2], -2, 2, 2, ω).H
    # the transform on a uniform grid (phasor recurrence) against the direct sum
    ws = collect(range(-3, 5; length=700)); wq = fill(0.01, 700); G = cis.(0.3 .* ws) ./ (1 .+ ws .^ 2); ts = fill(12.0, 700)
    u = collect(-200.0:0.25:1500.0)
    direct = [sum(wq[k] * G[k] * cis(-ws[k] * (u[j] - ts[k])) for k in 1:700) for j in eachindex(u)]
    @test maximum(abs.(GenericITP.transform((ws, wq, G, ts), u) .- direct)) <= 1e-13 * maximum(abs.(direct))
    @test GenericITP.transform((ws, wq, G, ts), u[1:2:end]) ≈ direct[1:2:end] rtol = 1e-12
    @test GenericITP.transform((ws, wq, G, ts), [0.0, 1.0, 3.0]) ≈ direct[[801, 805, 813]] rtol = 1e-12   # not uniform: direct sum
end
