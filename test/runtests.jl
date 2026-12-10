# Quick tests (Pkg.test, CI): the package loads, the flux table is read, a trajectory and a short spectrum run. The full
# suite (GSN fluxes, trajectories, waveforms, regressions against the production code) is in test/full and runs on a
# cluster: julia test/full/runtests.jl (all sets in one process).
using Test
using GenericITP

@testset "GenericITP" begin
    @test isdefined(GenericITP, :itp_trajectory) && isdefined(GenericITP, :itp_waveform)
    @test isfile(GenericITP.default_flux_file())
    F = separatrix_fluxes(SeparatrixFluxes(), 0.9, 0.6, 0.5, 0.01)
    @test length(F) == 3 && all(isfinite, F) && F[1] != 0
    T = itp_trajectory(0.9, 0.6, 0.5, 1e-5, 0.5, 1.0; n_back=1)
    @test crossing(T).scenario in (:ingoing, :outgoing)
    @test 0 < source_state(T, 0.0).r < 20
    wf = itp_waveform(T; source_check_omegas=(), spec=SpectrumConfig(max_evals=40), waveform=false)
    @test wf.modes[1].spectrum.neval > 0 && isempty(wf.modes[1].spectrum.failures)

    # landmarks: the handover (end of the forced legs) and the light ring of the plunge constants, the zero of wf.times.u_LR
    lm = landmarks(T)
    @test source_state(T, lm.light_ring).r ≈ T.info["r_LR"] rtol = 1e-8
    @test lm.light_ring == T.info["lambda_LR"] && wf.times.lambda_LR == lm.light_ring
    @test source_state(T, lm.light_ring).u == wf.times.u_LR
    @test lm.handover < lm.horizon

    # inputs outside the model are refused before any table lookup or integration
    @test_throws ArgumentError itp_trajectory(0.9, 0.6, 0.5, 1e-5, -0.1, 1.0; n_back=1)
    @test_throws ArgumentError itp_trajectory(0.9, 0.6, 0.5, 1e-5, 1.0, 1.0; n_back=1)
    @test_throws ArgumentError itp_trajectory(0.9, 0.0, 0.5, 1e-5, 0.5, 1.0)
    @test_throws ArgumentError itp_trajectory(0.9, 1.0, 0.5, 1e-5, 0.5, 1.0)
    @test_throws ArgumentError itp_trajectory(1.0, 0.6, 0.5, 1e-5, 0.5, 1.0)
    @test_throws ArgumentError itp_trajectory(0.9, 0.6, 1.5, 1e-5, 0.5, 1.0)
    @test_throws ArgumentError itp_trajectory(0.9, 0.6, 0.5, 0.0, 0.5, 1.0)
    @test_throws DomainError itp_trajectory(0.9, 0.5, 0.0, 1e-5, 0.5, 0.0; n_back=1)     # polar orbit: not in the table
    @test_throws DomainError itp_trajectory(0.9, 0.95, 0.5, 1e-5, 0.5, 0.0)              # e above the table
    @test_throws DomainError itp_trajectory(0.995, 0.6, 0.5, 1e-5, 0.5, 0.0)             # a above the table
    @test_throws ArgumentError isso_trajectory(0.9, 0.5, -1e-5, 0.0)

    # a geodesic plunge goes through the same itp_waveform (source fully on from its radial turning point)
    c = constants(T); st = source_state(T, lm.handover)
    G = plunge_geodesic(0.9, c.E, c.Lz, c.Q, st.r, st.theta, st.utheta)
    @test G.polar_error < 1e-8
    wg = itp_waveform(G.traj; source_check_omegas=(), spec=SpectrumConfig(max_evals=40), waveform=false)
    @test wg.modes[1].spectrum.neval > 0 && isempty(wg.modes[1].spectrum.failures)
    @test source_state(G.traj, wg.times.lambda_LR).r ≈ photon_ring_radius(0.9, c.Lz, c.Q) rtol = 1e-8
    @test_throws ErrorException itp_waveform(G.traj; turn_on=(2, 1))

    # modes, status, saving
    @test_throws ArgumentError itp_waveform(T; modes=[(2, 2), (2, 2)])
    @test_throws ArgumentError itp_waveform(T; modes=[(2, 3)])
    @test_throws ArgumentError itp_waveform(T; ift=IFTConfig(u_grid=[0.0, NaN, 1.0]))
    @test wf.status === :spectra
    path = joinpath(mktempdir(), "w.h5")
    @test save_result(path, wf; trajectory=false) == path && isfile(path) && !isfile(path * ".writing")

    # samples outside the trajectory are refused
    @test_throws DomainError source_state(T, lambda_horizon(T) + 0.1)
    @test_throws DomainError source_state(T, lambda_past(T) - 1.0)
    @test_throws DomainError lambda_at_radius(T, 1000.0)
    @test source_state(T, lambda_horizon(T)).x >= 0
end
