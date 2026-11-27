# Run time of the first calls in a fresh session after precompilation (Cluster): reading the flux table, building the
# flux model, itp_trajectory (inclined, equatorial), itp_waveform and isso_trajectory, each twice, with the compile time.
#   julia dev/live/first_call.jl
using GenericITP, Printf
import GenericITP as G
s = @timed G.default_fluxes(); @printf("read the flux table: %.2f s (compile %.2f)\n", s.time, s.compile_time)
s = @timed LiveFlux(0.9, 0.5); @printf("LiveFlux(0.9, 0.5): %.2f s (compile %.2f)\n", s.time, s.compile_time)
s = @timed LiveFlux(0.9, 0.5); @printf("LiveFlux(0.9, 0.5) again: %.2f s\n", s.time)
for (a, e, x, U, chi) in ((0.9, 0.85, 0.5, 0.2, pi / 3), (0.9, 0.85, 1.0, 0.2, 0.0))
    for k in 1:2
        s = @timed itp_trajectory(a, e, x, 1e-5, U, chi); T = s.value
        @printf("itp_trajectory x = %.1f, call %d: %.2f s (compile %.2f; window %.2f with %d tests)\n", x, k, s.time, s.compile_time,
                T.info["seconds_window"], T.info["window_tests"]); flush(stdout)
    end
end
T = itp_trajectory(0.9, 0.85, 0.5, 1e-5, 0.2, pi / 3)
for k in 1:2
    s = @timed itp_waveform(T; source_check_omegas=()); @printf("itp_waveform call %d: %.1f s (compile %.1f)\n", k, s.time, s.compile_time); flush(stdout)
end
s = @timed isso_data_cached(0.9, 0.5); I = s.value; @printf("isso_data_cached: %.2f s\n", s.time)
for k in 1:2
    s = @timed isso_trajectory(0.9, 0.5, 1e-5, pi / 2; isso=I); @printf("isso_trajectory call %d: %.2f s (compile %.2f)\n", k, s.time, s.compile_time); flush(stdout)
end
