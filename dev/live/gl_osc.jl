# How many Gauss-Legendre nodes an oscillatory panel integral needs: int_{-1}^{1} P(x) e^{i k x} dx with P a polynomial of
# degree n - 1 (the interpolant of a panel). quad_nodes takes N = n + k + 24; degree 2N - 1 exactness suggests
# N ~ (k + n + D)/2, D ~ c k^(1/3) the width of the transition of the Legendre coefficients of e^{i k x} (Cluster).
#   julia dev/live/gl_osc.jl
using GenericITP, Printf
import GenericITP as G
# reference: the same integral on a rule of 2(k + n) + 200 nodes (exact to rounding)
function err(k, n, N, c)
    x, w = G.gausslegendre(N); xr, wr = G.gausslegendre(2 * (ceil(Int, k) + n) + 200)
    P(t) = sum(c[j] * cos((j - 1) * acos(t)) for j in eachindex(c))       # Chebyshev series of degree n - 1
    I = sum(w[i] * P(x[i]) * cis(k * x[i]) for i in eachindex(x)); Ir = sum(wr[i] * P(xr[i]) * cis(k * xr[i]) for i in eachindex(xr))
    abs(I - Ir) / sum(wr[i] * abs(P(xr[i])) for i in eachindex(xr))
end
for k in (50.0, 300.0, 1000.0, 3000.0, 8000.0, 16000.0), n in (17, 65)
    c = [1 / (1 + j)^2 for j in 1:n]
    line = String[]
    for D in (0, 2, 4, 6, 8, 10, 12, 16)
        N = ceil(Int, (k + n + D * k^(1 / 3)) / 2) + 12
        push!(line, @sprintf("D %2d: N %6d err %.1e", D, N, err(k, n, N, c)))
    end
    @printf("k %7.0f n %2d (now N = %6d): %s\n", k, n, n + ceil(Int, k) + 24, join(line, ";  "))
    flush(stdout)
end
