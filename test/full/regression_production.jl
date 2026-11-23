# Regression against the production code (Cluster only): the 2026-11-15 anchor_traj.jl on top of GenericPlunge.jl, same
# tables, same pinned windows, same process. The port keeps every formula and operation order, so the trajectories
# should agree to rounding.
#
#   PROD_CODE=<dir with anchor_traj.jl> PROD_INPUTS=<dir with anchor/tables_*.toml>  julia --project=<Fig. 1 env> regression_production.jl
using GenericITP, Test, Printf
include(joinpath(ENV["PROD_CODE"], "anchor_traj.jl"))
import GenericPlunge as GP

const DATA = joinpath(@__DIR__, "data")
const INPUTS = ENV["PROD_INPUTS"]

cases = [("ecc", 0.85, 1.0, 0.0, 0.5), ("gen", 0.85, 0.50184248, pi / 2, 0.5)]
isempty(ARGS) || filter!(c -> c[1] in ARGS, cases)    # one case per process: julia regression_production.jl ecc
for (case, e, x, χ, U) in cases
    @testset "$case trajectory" begin
        P = anchor_trajectory(case; U=U, eta=1e-5, n_back=3, inputs=INPUTS, calib=:pinned, chi_a=χ)
        flux = FluxTable(joinpath(INPUTS, "anchor", "tables_$(case).toml"))
        w = read_window(joinpath(INPUTS, "anchor", "reference_$(case)_eta1e-05_U0.5.toml"))
        T = itp_trajectory(0.9, e, x, 1e-5, U, χ; flux=flux, window=w)
        @printf("%s: t_LR %.12f vs %.12f, phi_LR %.12f vs %.12f\n", case, T.info["t_LR_raw"], P.params["t_LR_raw"],
                T.info["phi_LR_raw"], P.params["phi_LR_raw"])
        @test abs(T.info["t_LR_raw"] - P.params["t_LR_raw"]) < 1e-8
        @test abs(T.info["phi_LR_raw"] - P.params["phi_LR_raw"]) < 1e-8
        @test T.info["apocentres"] ≈ P.apos rtol = 1e-10
        @test T.info["lambda_LR"] ≈ P.lambda_LR rtol = 1e-10
        for λ in range(T.λpast * 0.999, lambda_horizon(T) - 1e-3; length=41)
            a = source_state(T, λ); b = GP.source_state(P.T, λ)
            @test a.r ≈ b.r rtol = 1e-10
            @test a.u ≈ b.u atol = 1e-8
            @test a.psi ≈ b.psi atol = 1e-8
            @test a.theta ≈ b.theta atol = 1e-10
        end
        println("crossing: ", crossing(T))
    end
end
