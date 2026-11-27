# One waveform mode with the default settings, timed, saved as raw Float64 (u, Re h, Im h) for a comparison between code
# versions (Cluster). WF_FACTOR, WF_LEVELS set SourceConfig.factor, .levels; WF_LINT ConvolutionConfig.Lint.
#   julia [-t N] dev/live/wf_save.jl out.bin [a e x U chi l m]
using GenericITP, Printf
out = ARGS[1]
a, e, x, U, chi = length(ARGS) >= 6 ? parse.(Float64, ARGS[2:6]) : (0.9, 0.85, 0.5, 0.2, pi / 3)
l, m = length(ARGS) >= 8 ? parse.(Int, ARGS[7:8]) : (2, 2)
T = itp_trajectory(a, e, x, 1e-5, U, chi)
src = SourceConfig(factor=parse(Int, get(ENV, "WF_FACTOR", "2")), levels=parse(Int, get(ENV, "WF_LEVELS", "4")))
conv = ConvolutionConfig(Lint=parse(Float64, get(ENV, "WF_LINT", "8")))
itp_waveform(T; modes=[(l, m)], source_check_omegas=(), waveform=false, spec=SpectrumConfig(max_evals=50))   # compile
t = @elapsed wf = itp_waveform(T; modes=[(l, m)], source_check_omegas=(), source=src, conv=conv)
R = wf.modes[1].spectrum
@printf("(%d,%d) a %.2f e %.2f x %.2f, %d threads: %.1f s, %d frequencies, status %s; %s\n", l, m, a, e, x, Threads.nthreads(), t, R.neval, R.status,
        join([@sprintf("%s %.2f", k, v) for (k, v) in sort(collect(wf.timings))], ", "))
open(out, "w") do io; write(io, length(wf.u)); write(io, wf.u); write(io, real.(wf.h)); write(io, imag.(wf.h)); write(io, wf.times.u_LR); end
