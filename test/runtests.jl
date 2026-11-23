# Load test (Pkg.test, registration CI). The full suite (GSN fluxes, trajectories, waveforms, regressions against the
# production code) is in test/full and runs on the Cluster: dev/cluster_tests.sh, or julia test/full/runtests.jl.
using Test

@testset "GenericITP" begin
    @test (@eval using GenericITP; true)
    @test isdefined(GenericITP, :itp_trajectory) && isdefined(GenericITP, :itp_waveform)
    @test isfile(GenericITP.default_flux_file())
end
