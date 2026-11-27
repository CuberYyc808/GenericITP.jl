# One benchmark case (Cluster, one core): trajectory and (2,2) waveform, second calls timed, waveform saved for comparisons.
#   julia dev/live/bench_case.jl out_prefix kind a e x [U chi]     kind = isso | itp;  WF_LINT sets ConvolutionConfig.Lint
using GenericITP, Printf
pre, kind = ARGS[1], ARGS[2]; a, e, x = parse.(Float64, ARGS[3:5])
U = length(ARGS) >= 6 ? parse(Float64, ARGS[6]) : 0.5; chi = length(ARGS) >= 7 ? parse(Float64, ARGS[7]) : 1.0
traj() = kind == "isso" ? isso_trajectory(a, x, 1e-5, chi; e=e) : itp_trajectory(a, e, x, 1e-5, U, chi)
kind == "isso" && (t = @elapsed isso_data_cached(a, x); @printf("isso_data_cached %.1f s\n", t))
t1 = @elapsed T = traj(); t2 = @elapsed T = traj()
@printf("%s a %.2f e %.3f x %+.2f: trajectory %.2f s (first %.2f s), t_LR %.6f\n", kind, a, e, x, t2, t1, T.info["t_LR_raw"]); flush(stdout)
itp_waveform(T; source_check_omegas=(), waveform=false, spec=SpectrumConfig(max_evals=50))      # compile
conv = haskey(ENV, "WF_LINT") ? ConvolutionConfig(Lint=parse(Float64, ENV["WF_LINT"])) : ConvolutionConfig()
t = @elapsed wf = itp_waveform(T; source_check_omegas=(), conv=conv)
R = wf.modes[1].spectrum
@printf("   waveform (2,2): %.1f s, %d frequencies, %d nodes, %d segments, status %s; %s\n", t, R.neval, length(wf.nodes), length(wf.segments.bounds) + 1, R.status,
        join([@sprintf("%s %.2f", k, v) for (k, v) in sort(collect(wf.timings))], ", "))
open(pre * ".bin", "w") do io; write(io, length(wf.u)); write(io, wf.u); write(io, real.(wf.h)); write(io, imag.(wf.h)); write(io, wf.times.u_LR); end
