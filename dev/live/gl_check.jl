# Large Gauss-Legendre rules: the symmetric half-rule path against three Newton steps on all nodes (the earlier code),
# time and difference, and the rule on int_{-1}^{1} e^{i k x} dx = 2 sin(k)/k (Cluster).
#   julia dev/live/gl_check.jl
using GenericITP, Printf
import GenericITP as G
function old_rule(n)
    x = [(1 - 1 / (8n^2) + 1 / (8n^3)) * cos(pi * (4k - 1) / (4n + 2)) for k in n:-1:1]; w = similar(x)
    for i0 in 1:8:n; G._gl_polish!(x, w, n, i0:min(i0 + 7, n)); end
    x, w
end
for n in (201, 202, 777, 2000, 5001, 15000)
    old_rule(n); empty!(G._GL_CACHE); G.gausslegendre(n); empty!(G._GL_CACHE)
    t0 = time(); xo, wo = old_rule(n); t0 = time() - t0
    t1 = time(); x, w = G.gausslegendre(n); t1 = time() - t1
    k = 0.9n
    exact = 2sin(k) / k
    @printf("n %6d: old %.4f s, new %.4f s; max|dx| %.1e, max|dw|/w %.1e, sum w - 2: %.1e / %.1e; int e^{i 0.9n x}: %.1e / %.1e (exact %.3e)\n",
            n, t0, t1, maximum(abs.(x .- xo)), maximum(abs.(w .- wo) ./ wo), sum(w) - 2, sum(wo) - 2,
            abs(sum(w .* cis.(k .* x)) - exact), abs(sum(wo .* cis.(k .* xo)) - exact), exact)
end
