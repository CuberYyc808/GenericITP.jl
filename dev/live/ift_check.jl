# The transform to the time domain on the uniform grid (rotating phasor) against the direct sum (Cluster).
#   julia dev/live/ift_check.jl
using GenericITP, Printf
import GenericITP as G
T = itp_trajectory(0.9, 0.85, 0.5, 1e-5, 0.2, pi / 3)
wf = itp_waveform(T; source_check_omegas=())
R = wf.modes[1].spectrum; u = wf.u; umin, umax = extrema(u)
function direct(nodes, u)
    ws, wq, G_, ts = nodes; out = zeros(ComplexF64, length(u))
    Threads.@threads for j in eachindex(u)
        acc = 0.0im
        @inbounds for k in eachindex(ws); acc += wq[k] * G_[k] * cis(-ws[k] * (u[j] - ts[k])); end
        out[j] = acc
    end
    out
end
np = G.quad_nodes(R.panels_plus, umin, umax, R.W_plus); nm = G.quad_nodes(R.panels_minus, umin, umax, R.W_minus)
t1 = @elapsed h1 = G.transform(np, u) .+ G.transform(nm, u)
t2 = @elapsed h2 = direct(np, u) .+ direct(nm, u)
@printf("%d time points, %d + %d frequency nodes: phasor %.2f s, direct %.2f s, max|dh|/max|h| = %.2e, at u_LR + 500..: %.2e\n",
        length(u), length(np[1]), length(nm[1]), t1, t2, maximum(abs.(h1 .- h2)) / maximum(abs.(h2)),
        maximum(abs.(h1 .- h2)[u .> wf.times.u_LR + 500]) / maximum(abs.(h2)))
