using GenericITP, Test
import KerrGeodesics as KG
const DATA = joinpath(dirname(@__DIR__), "data")

@testset "publication flux table against its validation points" begin
    S = SeparatrixFluxes()
    lines = filter(l -> !startswith(l, '#') && !startswith(l, "label"), readlines(joinpath(DATA, "separatrix_validation.csv")))
    err = map(lines) do l
        f = split(l, ','); a, x, e, d = parse.(Float64, f[2:5])
        abs(separatrix_fluxes(S, a, e, x, d)[1] / parse(Float64, f[6]) - 1)
    end
    sort!(err)
    @test err[200] < 4e-5                                   # median 3.3e-5 (table frozen 2026-11-25, data/README)
    @test err[360] < 1e-4                                   # 90% quantile 9.0e-5
    Sl = FluxSlice(S, 0.9, 0.5)                             # per-(a, x) slice: same values to the interpolation error
    @test fluxes(Sl, 0.01, 0.3)[1] ≈ separatrix_fluxes(S, 0.9, 0.3, 0.5, 0.01)[1] rtol = 1e-5
end
