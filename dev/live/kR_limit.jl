# k_R and the norms towards the separatrix (Cluster): do they follow K_inf + k1/(l + C), l = ln(1/d), with the C of the
# whirl law of N_E, and what is the limit K_inf?   julia dev/live/kR_limit.jl a e x
using GenericITP, Printf
import GenericITP as G
a, e, x = parse.(Float64, ARGS[1:3])
tb = LiveFlux(a, x); j = round(Int, e / tb.he)
Nu = G._whirl(tb, j)
ds = 10.0 .^ (-12:0.5:-1.0)
V = [G._orbit_average(tb, tb.S, j, 0, d) for d in ds]
ee = G._node_e(tb, j)
@printf("a %.2f e node %.2f x %+.2f: N_u = (%.8e, %.8e)\n", a, ee, x, Nu...)
println("     d        l      N_E             1 - N_E/N_u   k_R             C from N_E (this and the next d)   K_inf (linear in 1/(l + C))")
for k in eachindex(ds)
    l = log(1 / ds[k]); NE = exp(V[k][1]); kR = V[k][3] / ee^2
    C = NaN; K = NaN
    if k < length(ds)
        l1 = log(1 / ds[k+1]); D0 = Nu[1] - NE; D1 = Nu[1] - exp(V[k+1][1])
        C = (D1 * l1 - D0 * l) / (D0 - D1)
        y0 = 1 / (l + C); y1 = 1 / (l1 + C); k1 = V[k+1][3] / ee^2
        K = kR - (k1 - kR) * y0 / (y1 - y0)
    end
    @printf("%.1e  %6.2f  %.8e  %.4e  %+.8e  %10.4f  %+.6e\n", ds[k], l, NE, 1 - NE / Nu[1], kR, C, K)
end
