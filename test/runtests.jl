using GenericITP, Test
import KerrGeodesics as KG

const DATA = joinpath(@__DIR__, "data")

@testset "GenericITP" begin

@testset "publication flux table against its validation points" begin
    S = SeparatrixFluxes()
    lines = filter(l -> !startswith(l, '#') && !startswith(l, "label"), readlines(joinpath(DATA, "separatrix_validation.csv")))
    err = map(lines) do l
        f = split(l, ','); a, x, e, d = parse.(Float64, f[2:5])
        abs(separatrix_fluxes(S, a, e, x, d)[1] / parse(Float64, f[6]) - 1)
    end
    sort!(err)
    @test err[200] < 3e-5                                   # median 1.9e-5 (PRODUCTION_PLAN.md)
    @test err[360] < 2e-4                                   # 90% quantile 1.0e-4
    Sl = FluxSlice(S, 0.9, 0.5)                             # per-(a, x) slice: same values to the interpolation error
    @test fluxes(Sl, 0.01, 0.3)[1] ≈ separatrix_fluxes(S, 0.9, 0.3, 0.5, 0.01)[1] rtol = 1e-5
end

@testset "a = 0: the radial motion does not depend on x (spherical symmetry)" begin
    # one-point tables at e_s = 0.3 for x = 1 and x = 0.5, norms with the fluxes of the orbit itself (k_R balances the Lz and
    # Q fluxes together; with the fixed-e fluxes k_R differed by ~1% between the two)
    S = SeparatrixFluxes(); d = collect(GenericITP.D_NODES[2:end])
    tb = map((1.0, 0.5)) do x
        Sl = FluxSlice(S, 0.0, x)
        build_flux_table(0.0, 0.3, x, d, [fluxes(Sl, di, 0.3) for di in d], collect(fluxes(Sl, 0.0, 0.3)); source=(dd, ee) -> fluxes(Sl, dd, ee))
    end
    l = tb[1].norm[1].x
    @test maximum(abs(tb[2].norm[3](v) / tb[1].norm[3](v) - 1) for v in l) < 1e-6         # k_R
    @test maximum(abs(tb[2].norm[1](v) / tb[1].norm[1](v) - 1) for v in l) < 1e-8         # N_E
    T = [itp_trajectory(0.0, 0.3, x, 1e-5, 0.5, 0.3; flux=t) for (x, t) in zip((1.0, 0.5), tb)]
    @test T[2].info["t_LR_raw"] ≈ T[1].info["t_LR_raw"] atol = 1e-6
    @test T[2].info["E_LR"] ≈ T[1].info["E_LR"] atol = 1e-12
    @test T[2].info["L_LR"]^2 + T[2].info["Q_LR"] ≈ T[1].info["L_LR"]^2 atol = 1e-9
end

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

@testset "ITP trajectory, generic (x = 0.50184248), U_a = 0.5" begin
    flux = FluxTable(joinpath(DATA, "tables_gen.toml"))
    w = read_window(joinpath(DATA, "reference_gen_eta1e-05_U0.5.toml"))
    T = itp_trajectory(0.9, 0.85, 0.50184248, 1e-5, 0.5, pi / 2; flux=flux, window=w)
    @test T.info["t_LR_raw"] ≈ 397.13940387835856 atol = 2e-3
    @test T.info["phi_LR_raw"] ≈ 32.121674883928 atol = 2e-3
    c = crossing(T)
    @test c.scenario == (c.dE_anchor < 0 ? :ingoing : :outgoing)
end

@testset "anchor window bisection reproduces the reference (ecc)" begin
    # the bisection sits on the separatrix and reproduces only to its own noise (Julia vs Python 2-9e-12)
    flux = FluxTable(joinpath(DATA, "tables_ecc.toml"))
    T = itp_trajectory(0.9, 0.85, 1.0, 1e-5, 0.5, 0.0; flux=flux)          # bisected window
    ref = read_window(joinpath(DATA, "reference_ecc_eta1e-05_U0.5.toml"))
    @test T.info["dE_minus"] ≈ ref.dE_minus atol = 1e-10
    @test T.info["dE_plus"] ≈ ref.dE_plus atol = 1e-10
end

@testset "anchor window bisection reproduces the reference (gen), brackets of Algorithm 1" begin
    flux = FluxTable(joinpath(DATA, "tables_gen.toml"))
    T = itp_trajectory(0.9, 0.85, 0.50184248, 1e-5, 0.5, pi / 2; flux=flux)
    ref = read_window(joinpath(DATA, "reference_gen_eta1e-05_U0.5.toml"))
    @test T.info["dE_minus"] ≈ ref.dE_minus atol = 1e-10
    @test T.info["dE_plus"] ≈ ref.dE_plus atol = 1e-10
    @test -ref.Dm < ref.dE_minus < 0 < ref.dE_plus < ref.Dm
end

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

end
