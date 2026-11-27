# What one node of the node pass costs, part by part (Cluster, one core): radial table, theta table, kernel algebra, the
# phase factor, the segment sums.
#   julia dev/live/node_parts.jl kind a e x [U chi]       kind = isso | itp
using GenericITP, Printf
import GenericITP as G
kind = ARGS[1]; a, e, x = parse.(Float64, ARGS[2:4])
U = length(ARGS) >= 5 ? parse(Float64, ARGS[5]) : 0.5; chi = length(ARGS) >= 6 ? parse(Float64, ARGS[6]) : 1.0
T = kind == "isso" ? isso_trajectory(a, x, 1e-5, chi; e=e) : itp_trajectory(a, e, x, 1e-5, U, chi)
wf = itp_waveform(T; source_check_omegas=(), waveform=false, spec=SpectrumConfig(max_evals=20))
nd = wf.nodes; cfg = wf.configs.conv; N = length(nd); sg = wf.segments; K = G.ncomponents(sg)
@printf("%s a %.2f e %.3f x %+.2f: %d nodes, %d segments, %.2f components per node\n", kind, a, e, x, N, K, length(sg.comp) / N)

function part_y(ms, nd)
    s = zero(ComplexF64)
    @inbounds for i in eachindex(nd.r); Y, Yp, X = G._y_eval(ms.ytab, nd.rstar[i]); s += Y + Yp + X; end
    s
end
function part_s(ms, nd)
    s = 0.0
    @inbounds for i in eachindex(nd.r); S0, S1, S2 = G._swsh_eval(ms.stab, nd.theta[i]); s += S0 + S1 + S2; end
    s
end
function part_alg(ms, nd)
    s = zero(ComplexF64); Y = complex(0.3, 0.1); Yp = complex(-0.2, 0.05); X = complex(0.01, 0.02)
    @inbounds for i in eachindex(nd.r); s += G._kernel_alg(ms, nd, i, Y, Yp, X, 0.4, -0.1, 0.2); end
    s
end
function part_cis(ms, nd, omega, m)
    s = zero(ComplexF64)
    @inbounds for i in eachindex(nd.r); s += nd.weight[i] * cis(omega * nd.v[i] - m * nd.psi[i] - G._bigphi(omega, m, nd.rstar[i], nd.phiH[i])); end
    s
end
for ω in (0.3, 1.0, 4.0, 12.0)
    ms = G.mode_setup(nd, -2, 2, 2, ω; cfg=cfg)
    for _ in 1:2
        global ty = @elapsed part_y(ms, nd); global ts = @elapsed part_s(ms, nd); global ta = @elapsed part_alg(ms, nd)
        global tc = @elapsed part_cis(ms, nd, ω, 2)
        global t0 = @elapsed G._node_pass(ms, nd, ω, 2, nothing, 0); global t1 = @elapsed G._node_pass(ms, nd, ω, 2, sg, K)
    end
    yt = ms.ytab; nint = length(yt.n); cnt = zeros(Int, nint)
    for xs in nd.rstar; cnt[clamp(floor(Int, (xs - yt.lo) / yt.L) + 1, 1, nint)] += 1; end
    @printf("omega %5.2f (radial n per node %.1f, theta n %d), ns per node: radial %.0f, theta %.0f, algebra %.0f, phase %.0f; node pass %.0f, with segments %.0f\n",
            ω, sum(cnt .* yt.n) / N, ms.stab.n, 1e9ty / N, 1e9ts / N, 1e9ta / N, 1e9tc / N, 1e9t0 / N, 1e9t1 / N)
    flush(stdout)
end
