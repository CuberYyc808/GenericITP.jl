# Quick tests (Pkg.test, CI): the package loads, the flux table is read, a trajectory and a short spectrum run. The full
# suite (GSN fluxes, trajectories, waveforms, regressions against the production code) is in test/full and runs on a
# cluster: test/full/cluster_tests.sh, or julia test/full/runtests.jl.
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
end
