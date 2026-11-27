# quad_nodes of a long source: the barycentric sums of all live components at once (one real matrix product per block of
# nodes) against the node-by-node sums of the package, time and difference (Cluster, one core).
#   julia dev/live/quad_check.jl a x
using GenericITP, Printf, LinearAlgebra
import GenericITP as G
a, x = parse.(Float64, ARGS[1:2])
T = isso_trajectory(a, x, 1e-5, 1.0)
wf = itp_waveform(T; source_check_omegas=(), waveform=false)
R = wf.modes[1].spectrum; u = wf.u; umin, umax = extrema(u)

function qn_blas(ps, umin, umax, Wtap; mirror=false)
    ws = Float64[]; wq = Float64[]; Gs = ComplexF64[]; ts = Float64[]
    for p in ps
        hw = (p.b - p.a) / 2; mid = (p.a + p.b) / 2
        UR = maximum(max(abs(umax - tk), abs(umin - tk)) for tk in p.tau); n = length(p.t)
        xg, w = G.gausslegendre(n + ceil(Int, hw * UR) + 24); N = length(xg)
        bw = [(isodd(j) ? 1.0 : -1.0) * ((j == 1 || j == n) ? 0.5 : 1.0) for j in 1:n]
        live = [k for k in axes(p.f, 2) if any(!iszero, view(p.f, :, k))]; K = length(live)
        dτ = [p.tau[k] - p.tau[1] for k in live]
        F2 = Matrix{Float64}(undef, n, 2K)
        for (c, k) in enumerate(live), j in 1:n
            F2[j, c] = real(p.f[j, k]); F2[j, K+c] = imag(p.f[j, k])
        end
        B = 256; Λ = Matrix{Float64}(undef, B, n); V = Matrix{Float64}(undef, B, 2K); g = Vector{ComplexF64}(undef, N)
        for i0 in 1:B:N
            nb = min(B, N - i0 + 1)
            @inbounds for r in 1:nb
                xi = xg[i0+r-1]; den = 0.0; hit = 0
                for j in 1:n
                    d = xi - p.t[j]; d == 0 && (hit = j; break)
                    l = bw[j] / d; Λ[r, j] = l; den += l
                end
                if hit > 0
                    for j in 1:n; Λ[r, j] = j == hit ? 1.0 : 0.0; end
                else
                    for j in 1:n; Λ[r, j] /= den; end
                end
            end
            mul!(view(V, 1:nb, :), view(Λ, 1:nb, :), F2)
            @inbounds for r in 1:nb
                i = i0 + r - 1; om = mid + hw * xg[i]; s = zero(ComplexF64)
                for c in 1:K
                    v = complex(V[r, c], V[r, K+c])
                    s += dτ[c] == 0 ? v : v * cis(om * dτ[c])
                end
                g[i] = s
            end
        end
        for i in 1:N
            om = mid + hw * xg[i]
            push!(ws, om); push!(wq, hw * w[i] * (Wtap === nothing ? 1.0 : G.planck(abs(om), 0.75Wtap, Wtap))); push!(Gs, g[i]); push!(ts, p.tau[1])
        end
    end
    (ws, wq, Gs, ts)
end

for side in (:plus, :minus)
    ps = side === :plus ? R.panels_plus : R.panels_minus; W = side === :plus ? R.W_plus : R.W_minus
    G.quad_nodes(ps, umin, umax, W); qn_blas(ps, umin, umax, W)
    t0 = @elapsed A = G.quad_nodes(ps, umin, umax, W); t1 = @elapsed B = qn_blas(ps, umin, umax, W)
    dG = maximum(abs.(A[3] .- B[3])); Gm = maximum(abs.(A[3]))
    ha = G.transform(A, u); hb = G.transform(B, u)
    @printf("%s: %d nodes, %d panels (up to %d components): quad_nodes %.2f s, by blocks %.2f s; max |dG| / max |G| %.2e, max |dh| / max |h| %.2e, at u > u_LR + 600 %.2e of max |h| there\n",
            side, length(A[1]), length(ps), maximum(length(p.tau) for p in ps), t0, t1, dG / Gm, maximum(abs.(ha .- hb)) / maximum(abs.(ha)),
            maximum(abs.(ha .- hb)[u .> wf.times.u_LR + 600]) / maximum(abs.(ha)[u .> wf.times.u_LR + 600]))
    flush(stdout)
end
