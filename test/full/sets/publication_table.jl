using GenericITP, Test
import KerrGeodesics as KG
const DATA = joinpath(dirname(@__DIR__), "data")

@testset "publication flux table against its validation points" begin
    S = SeparatrixFluxes()
    lines = filter(l -> !startswith(l, '#') && !startswith(l, "label"), readlines(joinpath(DATA, "separatrix_validation.csv")))
    errs = map(lines) do l
        f = split(l, ','); a, x, e, d = parse.(Float64, f[2:5]); R = parse.(Float64, f[6:8])
        F = separatrix_fluxes(S, a, e, x, d); sc = abs(R[1]) + abs(R[2])     # Ldot, Qdot cross zero: errors against the flux scale
        (abs(F[1] / R[1] - 1), abs(F[2] - R[2]) / sc, abs(F[3] - R[3]) / (abs(R[3]) + sc), all(sign.(F[1:1]) .== sign.(R[1:1])))
    end
    err = sort(first.(errs)); eL = sort(getindex.(errs, 2)); eQ = sort(getindex.(errs, 3))
    @test all(last.(errs))                                  # Edot > 0 everywhere
    @test err[200] < 4e-5                                   # median 3.2e-5 (table frozen 2026-11-25)
    @test err[360] < 1e-4                                   # 90% quantile 9.0e-5
    @test eL[200] < 4e-5 && eL[360] < 4e-4 && eL[end] < 0.1 # 2.4e-5, 2.8e-4, 8.4e-2 (V023, near-polar retrograde x = -0.097)
    @test eQ[200] < 4e-5 && eQ[360] < 1e-4 && eQ[end] < 1e-3
    @test_throws DomainError separatrix_fluxes(S, 0.9, 0.95, 0.5, 0.01)   # outside the table: refused, not extrapolated
    @test_throws DomainError separatrix_fluxes(S, 0.9, 0.5, 0.0, 0.01)
    @test_throws DomainError separatrix_fluxes(S, 0.995, 0.5, 0.5, 0.01)
    @test_throws DomainError separatrix_fluxes(S, 0.9, 0.5, 0.5, 1.2)
    Sl = FluxSlice(S, 0.9, 0.5)                             # per-(a, x) slice: same values to the interpolation error
    @test fluxes(Sl, 0.01, 0.3)[1] ≈ separatrix_fluxes(S, 0.9, 0.3, 0.5, 0.01)[1] rtol = 1e-5
end
