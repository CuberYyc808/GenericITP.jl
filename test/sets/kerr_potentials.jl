using GenericITP, Test
import KerrGeodesics as KG
const DATA = joinpath(dirname(@__DIR__), "data")

@testset "Kerr potentials against KerrGeodesics" begin
    a, p, e, x = 0.9, 6.0, 0.5, 0.5
    c = KG.kerr_geo_constants_of_motion(a, p, e, x); E, L, Q = c["E"], c["Lz"], c["Q"]
    for r in (p / (1 + e), p, p / (1 - e))
        @test GenericITP.Rpot(a, E, L, Q, r) ≈ KG.kerr_radial_potential(a, E, L, Q, r) atol = 1e-12
    end
    o = GenericITP.osculating_orbit(a, E, L, Q)
    @test o.p ≈ p rtol = 1e-12
    @test o.e ≈ e rtol = 1e-12
end
