# Numerical building blocks shared by every layer. Float64 / ComplexF64 throughout.

const _GL_CACHE = Dict{Int,Tuple{Vector{Float64},Vector{Float64}}}()
const _GL_LOCK = ReentrantLock()

"""
    gausslegendre(n) -> (x, w)

Gauss-Legendre nodes and weights on [-1, 1]: a start from the Golub-Welsch eigenvalues (n <= 200) or from Tricomi's
asymptotic formula (larger n, where the eigenvalue solver is the O(n^2) bulk of the work and the formula is already
accurate to ~1/n^4), then Newton steps. Cached and thread-safe. The Legendre recurrence runs on 8 nodes at once
(independent lanes), which matters for the rules of thousands of nodes the time-domain transform asks for; for those
(n > 200) only the lower half is computed and mirrored (`_gausslegendre_large`).
"""
function gausslegendre(n::Integer)
    lock(_GL_LOCK) do
        get!(_GL_CACHE, Int(n)) do
            n > 200 && return _gausslegendre_large(n)
            x = eigvals(SymTridiagonal(zeros(n), [k / sqrt(4k^2 - 1) for k in 1:n-1]))
            w = similar(x)
            for i0 in 1:8:n
                _gl_polish!(x, w, n, i0:min(i0 + 7, n))
            end
            (x, w)
        end
    end
end

# n > 200: the lower half of the nodes from Tricomi's start, Newton steps until the next correction would be below 1e-17
# (one step in the interior), the weights, then the mirror image: an exactly symmetric rule at a quarter of the cost of
# three Newton steps on all nodes. The recurrence keeps the division by k: precomputed (2k - 1)/k and (k - 1)/k perturb
# its coefficients coherently, and the weights of a rule of 15000 nodes then sum to 2 only to 1e-14 (4e-16 with it).
function _gausslegendre_large(n)
    h = cld(n, 2)
    x = [(1 - 1 / (8n^2) + 1 / (8n^3)) * cos(pi * (4k - 1) / (4n + 2)) for k in n:-1:n-h+1]      # ascending, <= 0
    w = similar(x)
    for i0 in 1:8:h
        _gl_polish_large!(x, w, n, i0:min(i0 + 7, h))
    end
    isodd(n) && (x[h] = 0.0)
    m = n - h
    ([x; -reverse(x[1:m])], [w; reverse(w[1:m])])
end

function _gl_polish_large!(x, w, n, I)
    L = length(I); t = fill(0.5, 8); p0 = zeros(8); p1 = zeros(8); wpass = false
    for it in 1:4                                  # up to three Newton steps, then the weights
        @inbounds for l in 1:L; t[l] = x[I[l]]; end
        @inbounds for l in 1:8; p0[l] = 1.0; p1[l] = t[l]; end
        for k in 2:n
            @inbounds @simd for l in 1:8
                q = ((2k - 1) * t[l] * p1[l] - (k - 1) * p0[l]) / k; p0[l] = p1[l]; p1[l] = q
            end
        end
        if wpass || it == 4
            @inbounds for l in 1:L
                dp = n * (t[l] * p1[l] - p0[l]) / (t[l]^2 - 1); w[I[l]] = 2 / ((1 - t[l]^2) * dp^2)
            end
            return
        end
        conv = true
        @inbounds for l in 1:L
            dp = n * (t[l] * p1[l] - p0[l]) / (t[l]^2 - 1); dx = p1[l] / dp; x[I[l]] = t[l] - dx
            conv &= n * dx^2 <= 2e-17 * sqrt(1 - t[l]^2)       # Newton: next error ~ n dx^2 / (2 sin theta)
        end
        wpass = conv
    end
end

function _gl_polish!(x, w, n, I)
    L = length(I); t = zeros(8); p0 = zeros(8); p1 = zeros(8)
    for it in 1:4                                  # three Newton steps, then the weights
        @inbounds for l in 1:L; t[l] = x[I[l]]; p0[l] = 1.0; p1[l] = t[l]; end
        for k in 2:n
            @inbounds @simd for l in 1:8
                q = ((2k - 1) * t[l] * p1[l] - (k - 1) * p0[l]) / k; p0[l] = p1[l]; p1[l] = q
            end
        end
        @inbounds for l in 1:L
            dp = n * (t[l] * p1[l] - p0[l]) / (t[l]^2 - 1)
            it <= 3 ? (x[I[l]] = t[l] - p1[l] / dp) : (w[I[l]] = 2 / ((1 - t[l]^2) * dp^2))
        end
    end
end

# Chebyshev interpolation on first-kind nodes (used for the radial and angular tables)
cheb_points(n, a0, b0) = [(a0 + b0) / 2 + (b0 - a0) / 2 * cos(pi * (j + 0.5) / n) for j in 0:n-1]

function cheb_coeffs(f::AbstractVector{T}) where {T}
    n = length(f); c = zeros(T, n)
    for k in 0:n-1
        s = zero(T)
        for j in 0:n-1; s += f[j+1] * cos(pi * k * (j + 0.5) / n); end
        c[k+1] = (k == 0 ? 1 : 2) * s / n
    end
    c
end

@inline function cheb_eval(c::AbstractVector{T}, a0, b0, x) where {T}
    t = (2x - a0 - b0) / (b0 - a0); b1 = zero(T); b2 = zero(T)
    @inbounds for k in length(c):-1:2; b1, b2 = 2t * b1 - b2 + c[k], b1; end
    @inbounds t * b1 - b2 + c[1]
end

# barycentric interpolation on Chebyshev-Lobatto points t_j = cos(pi j / n), j = 0..n (weights (-1)^j, halved at the ends)
function bary(t::AbstractVector{Float64}, f::AbstractVector{ComplexF64}, x::Float64)
    num = zero(ComplexF64); den = 0.0; n = length(t)
    @inbounds for j in 1:n
        d = x - t[j]; d == 0 && return f[j]
        wj = (isodd(j) ? 1.0 : -1.0) * ((j == 1 || j == n) ? 0.5 : 1.0)
        num += wj * f[j] / d; den += wj / d
    end
    num / den
end

lobatto(n) = [cos(pi * j / n) for j in 0:n]

"Planck taper: 1 for x <= a, 0 for x >= b, C-infinity in between."
planck(x, a, b) = x <= a ? 1.0 : x >= b ? 0.0 : 1 / (1 + exp((b - a) / (b - x) - (b - a) / (x - a)))

"Kahan-compensated accumulator."
mutable struct KahanSum{T}
    s::T
    c::T
end
KahanSum{T}() where {T} = KahanSum{T}(zero(T), zero(T))
@inline function add!(k::KahanSum, x)
    y = x - k.c; t = k.s + y; k.c = (t - k.s) - y; k.s = t; k
end

"Smallest root of f on (lo, hi) after a scan on n points (f may be non-monotone with several roots)."
function first_root_scan(f, lo, hi; n=200, tol=1e-15)
    xs = range(lo, hi; length=n + 1); fprev = f(xs[1])
    for k in 2:length(xs)
        fk = f(xs[k])
        if fprev == 0
            return xs[k-1]
        elseif sign(fk) != sign(fprev)
            a, b, fa = xs[k-1], xs[k], fprev
            for _ in 1:200
                mid = (a + b) / 2; fm = f(mid)
                (fm > 0) == (fa > 0) ? (a = mid; fa = fm) : (b = mid)
                b - a < tol * max(abs(b), 1e-300) && break
            end
            return (a + b) / 2
        end
        fprev = fk
    end
    nothing
end

"Copy of a keyword-constructed config struct with some fields replaced."
with(x::T; kw...) where {T} = T(; merge(NamedTuple{fieldnames(T)}(ntuple(i -> getfield(x, i), fieldcount(T))), values(kw))...)
