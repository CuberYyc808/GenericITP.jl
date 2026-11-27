# Where the time of itp_waveform goes (Cluster): the steps of one (2,2) mode on the fiducial trajectory, the number of
# frequencies, the cost of one frequency split into its parts, and a flat profile.   julia dev/live/waveform_timing.jl
using GenericITP, Printf, Profile
import GenericITP as G
T = itp_trajectory(0.9, 0.85, 0.5, 1e-5, 0.2, pi / 3)
itp_waveform(T; source_check_omegas=(), waveform=false, spec=SpectrumConfig(max_evals=50))       # compile
t = @elapsed wf = itp_waveform(T)
println("itp_waveform (2,2): $(round(t; digits=1)) s"); for (k, v) in sort(collect(wf.timings)); @printf("   %-14s %.2f s\n", k, v); end
R = wf.modes[1].spectrum; @printf("   %d frequencies, %d source nodes, status %s\n", R.neval, length(wf.nodes), R.status)
nd = wf.nodes; cfg = wf.configs.conv
for ω in (0.05, 0.3, 1.0, 3.0, 8.0, -0.5)
    G.mode_amplitude(nd, -2, 2, 2, ω; cfg=cfg)
    ty = @elapsed yr = G.GSN.Y_radial(-2, 2, 2, 0.9, ω, G.GSN.IN; cfg.yopts...)
    ts = @elapsed G.mode_setup(nd, -2, 2, 2, ω; cfg=cfg)
    ta = @elapsed G.mode_amplitude(nd, -2, 2, 2, ω; cfg=cfg)
    @printf("   omega %5.2f: amplitude %.3f s = Y_radial %.3f + rest of setup %.3f + node pass %.3f\n", ω, ta, ty, ts - ty, ta - ts)
end
flush(stdout)
Profile.clear(); @profile for ω in range(0.02, 6.0; length=30); G.mode_amplitude(nd, -2, 2, 2, ω; cfg=cfg); end
Profile.print(format=:flat, sortedby=:count, mincount=100, noisefloor=2)
