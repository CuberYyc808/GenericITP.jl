# The time-domain transform of one long source split into its parts (Cluster): Gauss-Legendre rules, quad_nodes, transform.
#   julia dev/live/ift_profile.jl a x
using GenericITP, Printf
import GenericITP as G
a, x = parse.(Float64, ARGS[1:2])
T = isso_trajectory(a, x, 1e-5, 1.0)
wf = itp_waveform(T; source_check_omegas=(), waveform=false)
R = wf.modes[1].spectrum; u = wf.u; umin, umax = extrema(u)
empty!(G._GL_CACHE)
t1 = @elapsed (np = G.quad_nodes(R.panels_plus, umin, umax, R.W_plus); nm = G.quad_nodes(R.panels_minus, umin, umax, R.W_minus))
ns = sort(collect(keys(G._GL_CACHE))); sizes = length(ns); tot = sum(ns)
empty!(G._GL_CACHE); t0 = @elapsed for n in ns; G.gausslegendre(n); end
t2 = @elapsed (np = G.quad_nodes(R.panels_plus, umin, umax, R.W_plus); nm = G.quad_nodes(R.panels_minus, umin, umax, R.W_minus))   # rules cached
t3 = @elapsed h = G.transform(np, u) .+ G.transform(nm, u)
@printf("a %.1f x %+.1f: %d time points, %d + %d frequency nodes, %d panels (%d + %d components max); quad_nodes with new rules %.2f s (%d rule sizes, %d nodes in all; the rules alone %.2f s), with cached rules %.2f s; transform %.2f s\n",
        a, x, length(u), length(np[1]), length(nm[1]), length(R.panels_plus) + length(R.panels_minus), maximum(length(p.tau) for p in R.panels_plus),
        maximum(length(p.tau) for p in R.panels_minus), t1, sizes, tot, t0, t2, t3)
