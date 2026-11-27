# Compare two waveforms saved by wf_save.jl: max |dh| / max |h| over the whole grid and |dh| / |h| in windows after u_LR.
#   julia dev/live/wf_compare.jl a.bin b.bin
using Printf
function load(f)
    open(f) do io
        n = read(io, Int); u = Vector{Float64}(undef, n); re = similar(u); im_ = similar(u)
        read!(io, u); read!(io, re); read!(io, im_); uLR = read(io, Float64)
        u, complex.(re, im_), uLR
    end
end
u1, h1, uLR = load(ARGS[1]); u2, h2, _ = load(ARGS[2])
# grids of the same step and length whose start moved with the trajectory (circular sources: the history changes at
# rounding, ~1e-7 M): compared point by point, with the shift printed
(length(u1) == length(u2) && maximum(abs.(diff(u1) .- diff(u2))) < 1e-9) || error("different grids")
@printf("grid shift %.2e M\n", u2[1] - u1[1])
d = abs.(h1 .- h2); H = maximum(abs.(h1))
@printf("max |dh| / max |h| = %.2e\n", maximum(d) / H)
for (lo, hi) in ((-Inf, -300.0), (-300.0, 0.0), (0.0, 100.0), (100.0, 300.0), (300.0, 600.0), (600.0, Inf))
    k = findall(x -> lo <= x - uLR < hi, u1); isempty(k) && continue
    @printf("   u - u_LR in [%6.0f, %6.0f): max|dh| %.2e, max|h| %.2e, max |dh|/|h| %.2e\n", lo, hi, maximum(d[k]), maximum(abs.(h1[k])), maximum(d[k] ./ abs.(h1[k])))
end
