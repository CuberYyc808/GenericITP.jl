using GenericITP, Test
import KerrGeodesics as KG
const DATA = joinpath(dirname(@__DIR__), "data")

@testset "a = 0: the radial motion does not depend on x (spherical symmetry)" begin
    # one-point tables at e_s = 0.3 for x = 1 and x = 0.5, norms with the fluxes of the orbit itself (k_R balances the Lz and
    # Q fluxes together; with the fixed-e fluxes k_R differed by ~1% between the two)
    S = SeparatrixFluxes(); d = collect(GenericITP.D_NODES[2:end])
    tb = map((1.0, 0.5)) do x
        Sl = FluxSlice(S, 0.0, x)
        build_flux_table(0.0, 0.3, x, d, [fluxes(Sl, di, 0.3) for di in d], collect(fluxes(Sl, 0.0, 0.3)); source=(dd, ee) -> fluxes(Sl, dd, ee))
    end
    l = tb[1].norm[1].x
    @test maximum(abs(tb[2].norm[3](v) / tb[1].norm[3](v) - 1) for v in l) < 1e-5         # k_R (4e-6; with the fixed-e fluxes 1.4e-2)
    @test maximum(abs(tb[2].norm[1](v) / tb[1].norm[1](v) - 1) for v in l) < 1e-7         # N_E (7e-8, quadrature and path tolerances)
    T = [itp_trajectory(0.0, 0.3, x, 1e-5, 0.5, 0.3; flux=t) for (x, t) in zip((1.0, 0.5), tb)]
    @test T[2].info["t_LR_raw"] ≈ T[1].info["t_LR_raw"] atol = 1e-4                  # 1e-5 M (was 8e-3 M)
    @test T[2].info["E_LR"] ≈ T[1].info["E_LR"] atol = 1e-12
    @test T[2].info["L_LR"]^2 + T[2].info["Q_LR"] ≈ T[1].info["L_LR"]^2 atol = 1e-8
end
