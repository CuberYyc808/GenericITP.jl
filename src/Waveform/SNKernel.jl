# Single-frequency source integral (SN-IBP form, theta dependent), Gauss-Legendre sum over the Mino-time nodes.
#   I(omega) = -mu sum_i w_i [N^2 What_nn + N Mbar What_nmbar + Mbar^2 What_mbarmbar](r_i, theta_i) e^{i(omega v_i - m psi_i)}
#   Z = 2 i omega I / B_SN_inc,   H = -2 S(theta_obs, phi_obs) Z / omega^2 (S includes e^{i m phi}),   r h(u) = int domega H e^{-i omega u}   (V5 conventions)
# What = scrA W / phase with scrA = -1; at theta = pi/2 every term reduces to the V5 equatorial kernel. Y, Y', X come from GSN
# Y_radial (IN), read from piecewise Chebyshev tables in r* that cover every node (bulk and horizon): intervals of length Lint,
# only those holding nodes are built, the number of points per interval is adaptive (coefficient tail test). S, S' come from
# one SWSH pass on Chebyshev points in theta, S'' from the angular equation. Everything is Float64 / ComplexF64.

Base.@kwdef struct ConvolutionConfig
    theta_obs::Float64 = pi / 2           # observer direction (theta_obs, phi_obs); default edge-on
    phi_obs::Float64 = 0.0
    mu::Float64 = 1.0
    Lint::Float64 = 4.0                    # r* length of a radial table interval (8 before 2026-11-27: shorter intervals need fewer
                                           # coefficients per node, 10-15% faster on the long sources of ISCO / ISSO plunges)
    ytab_tol::Float64 = 1e-13              # Chebyshev tail of a radial interval relative to the interval maximum
    ytab_ppw::Float64 = 0.5                # first try of a radial interval: 20 (+ ytab_ppw min(|omega|, ytab_wsat) Lint outside the horizon
    ytab_wsat::Float64 = 1.5               # zone) points. Beyond ytab_wsat the reflected wave, which needs the extra points, is small and
                                           # the tables converge with ~22 (Inf before 2026-11-27: 44 points at |omega| = 12, half of them
                                           # noise); an interval that needs more grows
    ytab_cut::Float64 = 1e-13              # trailing coefficients of an interval that sum to less than ytab_cut of its maximum are left out
                                           # of the sum at the nodes (0: none); at high |omega| about half of them are at the noise of Y
    ntheta::Int = 24                       # first try of the theta table; grown until the tail is below stab_tol
    stab_tol::Float64 = 1e-15
    stab_cut::Float64 = 1e-13              # the same cut for the theta table
    y_rel_noise::Float64 = 1e-12           # relative scatter of GSN Y_solution values (tests t16, t17 of plunge_ext)
    yopts::NamedTuple = NamedTuple()       # extra GSN Y_radial keywords
    fallback_yopts::Union{Nothing,NamedTuple} = (method="Riccati", tol=1e-13)   # retry a failed frequency with these Y_radial keywords; nothing = ISEM only
end

struct ModeAmplitude
    omega::Float64
    I::ComplexF64; Z::ComplexF64; H::ComplexF64
    Bsn::ComplexF64; Sobs::ComplexF64
    noise::Float64          # round-off / radial-solution noise estimate on H
    absum::Float64          # sum |terms| scaled like H
    Hc::Vector{ComplexF64}  # H of the source segments (SourceSegments); [H] without segments
    noisec::Vector{Float64} # their noise estimates
end

const C3 = NTuple{3,ComplexF64}
_c(x) = ComplexF64(x)
# a value that is real (SWSH at real c): its real part (an imaginary part beyond rounding would be an error of SWSH)
_re(z) = (abs(imag(z)) <= 1e-14 * abs(z) || error("SWSH value $z is not real"); Float64(real(z)))

# cos(pi k (j + 1/2) / n) for the first-kind Chebyshev transform, cached per n (read-mostly, thread-safe)
const _DCT_CACHE = Dict{Int,Matrix{Float64}}()
const _DCT_LOCK = ReentrantLock()
_dct(n) = lock(_DCT_LOCK) do
    get!(_DCT_CACHE, n) do
        [(k == 0 ? 1.0 : 2.0) / n * cos(pi * k * (j + 0.5) / n) for k in 0:n-1, j in 0:n-1]
    end
end

"Chebyshev coefficients of three sampled functions at once (values on cheb_points(n, ...)), written to c[o+1:o+n]."
function _cheb3_coeffs!(c::Vector{NTuple{3,T}}, o::Int, f::AbstractVector{NTuple{3,T}}) where {T}
    n = length(f); D = _dct(n)
    @inbounds for k in 1:n
        s1 = s2 = s3 = zero(T)
        for j in 1:n; d = D[k, j]; s1 += d * f[j][1]; s2 += d * f[j][2]; s3 += d * f[j][3]; end
        c[o+k] = (s1, s2, s3)
    end
    c
end

"Clenshaw sum of three Chebyshev series c[o+1:o+n] at t in [-1, 1]."
@inline function _cheb3_eval(c::Vector{NTuple{3,T}}, o::Int, n::Int, t::Float64) where {T}
    a1 = a2 = a3 = b1 = b2 = b3 = zero(T); t2 = 2t
    @inbounds for k in o+n:-1:o+2
        ck = c[k]
        a1, b1 = muladd(t2, a1, ck[1] - b1), a1
        a2, b2 = muladd(t2, a2, ck[2] - b2), a2
        a3, b3 = muladd(t2, a3, ck[3] - b3), a3
    end
    @inbounds c0 = c[o+1]
    (muladd(t, a1, c0[1] - b1), muladd(t, a2, c0[2] - b2), muladd(t, a3, c0[3] - b3))
end

_tail3(c::Vector{C3}, o, n) = maximum(k -> maximum(abs, c[o+k]), n-2:n)
_max3(f) = (maximum(x -> abs(x[1]), f), maximum(x -> abs(x[2]), f), maximum(x -> abs(x[3]), f))
_tailrel(c, o, n, M) = maximum(maximum(abs(c[o+k][q]) / max(M[q], floatmin()) for k in n-2:n) for q in 1:3)

"How many leading coefficients of the three series c[o+1:o+n] to sum: the ones left out add up to at most tau M[q] in each."
function _cut3(c, o, n, M, tau)
    s1 = s2 = s3 = 0.0
    @inbounds for k in n:-1:2
        ck = c[o+k]; s1 += abs(ck[1]); s2 += abs(ck[2]); s3 += abs(ck[3])
        (s1 > tau * M[1] || s2 > tau * M[2] || s3 > tau * M[3]) && return k
    end
    1
end

# The one access to GSN's radial Y: (r - r+, Y, dY/dr, X) at r*. GSN 0.10 (ISEM 869e816) Y_rstar takes r - r+ from r* itself,
# so on the ISEM route (s = -2, IN, real omega) Y keeps its precision near the horizon; on other routes (the Riccati fallback)
# GSN evaluates Y at r = r(r*) and the values carry the rounding of r, a relative 1e-16 / (r - r+) (see _y_table).
@inline function _y_at_rstar(yr, a, xs)
    Y, Yp, X = GSN.Y_rstar(yr, xs)
    (GSN.Coordinates.horizon_distance_from_rstar(a, xs), ComplexF64(Y), ComplexF64(Yp), ComplexF64(X))
end
# Y_radial returns a YRadialFunction typed by its solution exactly where Y_rstar keeps the near-horizon precision
_y_horizon_exact(yr) = !(yr isa GSN.YRadialFunction{Function})

# The radial table holds e^{i Phi} (Y, Y', X e^{-i(omega r* - m phiH)} / (2 sqrt(r^2 + a^2))) with Phi = 2(omega r* - m phiH): near the
# horizon all three oscillate like e^{-i Phi} (phase velocity 2k, k = omega - m Omega_H), far out like e^{-2 i omega r*}, so the
# tabulated functions are slowly varying except for the admixture of the other wave near the potential peak.
_bigphi(omega, m, xs, phiH) = 2 * (omega * xs - m * phiH)
@inline function _ytriple(yr, a, rp, rm, m, omega, xs)
    z, Y, Yp, X = _y_at_rstar(yr, a, xs); r = rp + z
    pH = a / (rp - rm) * log(z / (z + rp - rm)); E = cis(_bigphi(omega, m, xs, pH))
    (Y * E, Yp * E, X * cis(omega * xs - m * pH) / (2 * sqrt(r^2 + a^2)))
end

"Piecewise Chebyshev table of the radial triple in r*: interval q is [lo + (q-1)L, lo + qL] (lo a multiple of L), n[q] = 0 when it holds no node
(n[q] coefficients are summed at the nodes, at most as many as were computed: `_cut3`)."
struct _YTab
    lo::Float64; L::Float64
    off::Vector{Int}; n::Vector{Int}
    c::Vector{C3}
    nevals::Int
end

function _y_table(yr, a, nd::SourceNodes, omega, m, cfg::ConvolutionConfig)
    lo, hi = extrema(nd.rstar); L = cfg.Lint
    lo = L * floor(lo / L)                        # intervals on a fixed grid in r*: the same table for every node set
    nint = max(1, ceil(Int, (hi - lo) / L))
    used = falses(nint)
    for x in nd.rstar; used[clamp(floor(Int, (x - lo) / L) + 1, 1, nint)] = true; end
    rp, rm = horizons(a); exact = _y_horizon_exact(yr)
    off = zeros(Int, nint); ns = zeros(Int, nint); c = C3[]; nev = 0
    for q in 1:nint
        used[q] || continue
        a0 = lo + (q - 1) * L; b0 = a0 + L
        # off the ISEM route Y(r) is evaluated at r = r(r*) rounded to Float64, so near the horizon the samples carry a relative
        # scatter ~1e-16 / (r - r+)
        tol = exact ? cfg.ytab_tol : max(cfg.ytab_tol, 1e-16 / max(GSN.r_from_rstar(a, a0) - rp, floatmin()))
        farout = GSN.r_from_rstar(a, b0) - rp > 0.01          # beyond the horizon zone the two waves mix
        n = ceil(Int, 20 + (farout ? cfg.ytab_ppw * min(abs(omega), cfg.ytab_wsat) * L : 0.0)); tprev = Inf
        while true
            f = [_ytriple(yr, a, rp, rm, m, omega, x) for x in cheb_points(n, a0, b0)]; nev += n
            o = length(c); resize!(c, o + n); _cheb3_coeffs!(c, o, f); M = _max3(f); tl = _tailrel(c, o, n, M)
            # converged, or the tail has reached the scatter of the Y values (more points no longer help)
            if tl <= tol || tl > 0.3tprev || n >= 400
                off[q] = o; ns[q] = _cut3(c, o, n, M, cfg.ytab_cut); break
            end
            resize!(c, o); n = ceil(Int, 1.5n); tprev = tl
        end
    end
    _YTab(lo, L, off, ns, c, nev)
end

@inline function _y_eval(tb::_YTab, x::Float64)
    nint = length(tb.n); u = (x - tb.lo) / tb.L; q = clamp(floor(Int, u) + 1, 1, nint)
    t = 2 * (u - (q - 1)) - 1
    @inbounds _cheb3_eval(tb.c, tb.off[q], tb.n[q], t)
end
"Chebyshev table in theta of (S, S', S''); S'' from the angular equation. S is real for real c, and so is the table."
struct _STab
    a0::Float64; b0::Float64; n::Int
    c::Vector{NTuple{3,Float64}}
end

# (1/sin)(sin S')' + (c^2 cos^2 - 2 c s cos - (m + s cos)^2 / sin^2 + s + A) S = 0, A fitted to SWSH's own S'' at one angle
_ang_pot(s, m, c, A, th) = (cs = cos(th); sn = sin(th); c^2 * cs^2 - 2c * s * cs - (m + s * cs)^2 / sn^2 + s + A)

function _swsh_table(sw, s, m, c, th_lo, th_hi, cfg::ConvolutionConfig)
    if th_hi - th_lo < 1e-14
        t = (th_lo + th_hi) / 2
        return _STab(t - 0.5, t + 0.5, 1, [(_re(sw(t, 0.0)), _re(sw(t, 0.0; theta_derivative=1)), _re(sw(t, 0.0; theta_derivative=2)))])
    end
    # separation constant of this SWSH normalisation, from one direct S'' (well inside the range, away from zeros of S)
    tf = th_lo + 0.37 * (th_hi - th_lo); S0f, S1f = SWSH.value_and_theta_derivative(sw, tf); S2f = _c(sw(tf, 0.0; theta_derivative=2))
    A = real(-(S2f + cot(tf) * S1f) / S0f - _ang_pot(s, m, c, 0.0, tf))
    n = cfg.ntheta; tprev = Inf
    while true
        xs = cheb_points(n, th_lo, th_hi); S0, S1 = SWSH.value_and_theta_derivative(sw, xs)
        f = [(_re(S0[j]), _re(S1[j]), -cot(xs[j]) * _re(S1[j]) - _ang_pot(s, m, c, A, xs[j]) * _re(S0[j])) for j in 1:n]
        cc = Vector{NTuple{3,Float64}}(undef, n); _cheb3_coeffs!(cc, 0, f); M = _max3(f); tl = _tailrel(cc, 0, n, M)
        # converged, or the tail has reached the scatter of the SWSH values (more points only make each node dearer)
        (tl <= cfg.stab_tol || tl > 0.3tprev || n >= 96) && return _STab(th_lo, th_hi, _cut3(cc, 0, n, M, cfg.stab_cut), cc)
        n = ceil(Int, 1.5n); tprev = tl
    end
end
@inline _swsh_eval(tb::_STab, th) = tb.n == 1 ? @inbounds(tb.c[1]) : _cheb3_eval(tb.c, 0, tb.n, (2th - tb.a0 - tb.b0) / (tb.b0 - tb.a0))

# everything a frequency needs before the node loop
struct ModeSetup{YR}
    s::Int; l::Int; m::Int; omega::Float64; a::Float64; c::Float64
    yr::YR
    Bsn::ComplexF64; Sobs::ComplexF64
    stab::_STab
    ytab::_YTab
end

function mode_setup(nd::SourceNodes, s::Int, l::Int, m::Int, omega::Float64; cfg::ConvolutionConfig=ConvolutionConfig())
    a = nd.a
    yr = GSN.Y_radial(s, l, m, a, omega, GSN.IN; cfg.yopts...); lam = yr.mode.lambda
    Bsn = _c(yr.incidence_amplitude / GSN.ConversionFactors.Binc(s, m, a, omega, lam))
    c = a * omega; sw = SWSH.spin_weighted_spheroidal_harmonic(s, l, m, c); Sobs = _c(sw(cfg.theta_obs, cfg.phi_obs))
    th_lo, th_hi = extrema(nd.theta); stab = _swsh_table(sw, s, m, c, th_lo, th_hi, cfg)
    ytab = _y_table(yr, a, nd, omega, m, cfg)
    ModeSetup(s, l, m, omega, a, c, yr, Bsn, Sobs, stab, ytab)
end

"Kernel N^2 What_nn + N Mbar What_nmbar + Mbar^2 What_mbarmbar at node i (no weight, no e^{i(omega v - m psi)})."
@inline kernel_value(ms::ModeSetup, nd::SourceNodes, i::Int) =
    @inbounds _kernel_reduced(ms, nd, i) * cis(-_bigphi(ms.omega, ms.m, nd.rstar[i], nd.phiH[i]))

# the kernel times e^{i Phi}
@inline function _kernel_reduced(ms::ModeSetup, nd::SourceNodes, i::Int)
    @inbounds Y, Yp, Xt = _y_eval(ms.ytab, nd.rstar[i])
    @inbounds S0, S1, S2 = _swsh_eval(ms.stab, nd.theta[i])
    _kernel_alg(ms, nd, i, Y, Yp, Xt, S0, S1, S2)
end

# The kernel N^2 Wnn + N Mbar Wnm + Mbar^2 Wmm (times e^{i Phi}) with rho = -1/(r - i a cos), rhob its conjugate pair:
#   Wnn = -rhob L1pL2pS r^2 Y / 2,   Wnm = r rhob/rho ((L2S + i a sin (rho - rhob) S0) tB + L2S (rho + rhob) r Y),
#   Wmm = -S0 rhob/rho (Xt + Y + 2r Y' + rho r tB),   tB = 2Y + r Y',   L1pL2pS = L1L2S/rho + i a (sin ((3L1 - L2) S0 + 2S1) + 3 cos S0).
# The products that do not depend on omega are kept per node: (P1, P2, P3, Q1, Q2, Q3) = (-rhob r^2 N^2 / 2, r rhob/rho N Mbar,
# -rhob/rho Mbar^2, i a sin (rho - rhob), (rho + rhob) r, rho r), with 1/rho = -(r - i a cos).
function _kernel_factors(a, r, sn, cs, N, Mb)
    ρ = -1 / complex(r, -a * cs); ρb = -1 / complex(r, a * cs); iρ = complex(-r, a * cs)
    (-ρb * r^2 * N^2 / 2, r * ρb * iρ * N * Mb, -ρb * iρ * Mb^2, im * a * sn * (ρ - ρb), (ρ + ρb) * r, ρ * r)
end

# the kernel times e^{i Phi} from the table values at node i
@inline function _kernel_alg(ms::ModeSetup, nd::SourceNodes, i::Int, Y, Yp, Xt, S0, S1, S2)
    a = ms.a; c = ms.c; m = ms.m
    @inbounds begin
        r = nd.r[i]; sn = nd.sn[i]; cs = nd.cs[i]; isn = nd.isn[i]; ct = cs * isn
        P1, P2, P3, Q1, Q2, Q3 = nd.kf[i]
        L1 = -m * isn + c * sn + ct; L2 = L1 + ct; L2p = (m * cs - 2) * isn^2 + c * cs
        L2S = S1 + L2 * S0; L1L2S = S2 + (L1 + L2) * S1 + (L2p + L1 * L2) * S0
        L1pL2pS = complex(-r * L1L2S, a * (cs * L1L2S + sn * ((3L1 - L2) * S0 + 2S1) + 3cs * S0))
        tB = 2Y + r * Yp
        return P1 * L1pL2pS * Y + P2 * ((L2S + Q1 * S0) * tB + L2S * Q2 * Y) + P3 * S0 * (Xt + Y + 2r * Yp + Q3 * tB)
    end
end

"""
    mode_amplitude(nd, s, l, m, omega; cfg=ConvolutionConfig(), seg=nothing)

Source integral, Z and H of mode (s, l, m) at real frequency omega for the source nodes `nd`. With `seg` (SourceSegments)
the H of every segment is returned as well (`Hc`, same radial solve and node pass; H itself is the unsplit sum).
"""
function mode_amplitude(nd::SourceNodes, s::Int, l::Int, m::Int, omega::Float64; cfg::ConvolutionConfig=ConvolutionConfig(),
        seg::Union{Nothing,SourceSegments}=nothing)
    mode_amplitude(mode_setup(nd, s, l, m, omega; cfg=cfg), nd, seg, cfg)
end

"""
    blended_amplitude(nd1, seg1, nd2, seg2, f, s, l, m, omega; cfg)

(1 - f) A(nd1) + f A(nd2) from one radial solve (the tables of nd2, the finer set, which cover the nodes of nd1): the
amplitude where the frequency passes from one node set to the next (`coarse_nodes`). Each set gives an H that is smooth in
omega, the two differ at the level of their noise, and the C-infinity weight f keeps H smooth across the change.
"""
function blended_amplitude(nd1::SourceNodes, seg1, nd2::SourceNodes, seg2, f, s::Int, l::Int, m::Int, omega::Float64;
        cfg::ConvolutionConfig=ConvolutionConfig())
    ms = mode_setup(nd2, s, l, m, omega; cfg=cfg)
    A = mode_amplitude(ms, nd1, seg1, cfg); B = mode_amplitude(ms, nd2, seg2, cfg)
    mix(x, y) = (1 - f) * x + f * y
    ModeAmplitude(omega, mix(A.I, B.I), mix(A.Z, B.Z), mix(A.H, B.H), A.Bsn, A.Sobs, max(A.noise, B.noise), mix(A.absum, B.absum),
                  mix.(A.Hc, B.Hc), max.(A.noisec, B.noisec))
end

function mode_amplitude(ms::ModeSetup, nd::SourceNodes, seg, cfg::ConvolutionConfig)
    omega = ms.omega; m = ms.m
    K = seg === nothing ? 0 : ncomponents(seg)
    # function barrier: cfg.yopts is an abstract NamedTuple, so the type of ms is not inferred here
    sr, si, absum, kr, ki, kab = _node_pass(ms, nd, omega, m, seg, K)
    A = finish_amplitude(ms, complex(sr, si), absum, length(nd.r), cfg)
    K > 1 || return A
    lin = 4im * cfg.mu * ms.Sobs / (ms.Bsn * omega); pref = abs(lin)       # H = lin x sum (finish_amplitude)
    Hk = [lin * complex(kr[k], ki[k]) for k in 1:K]
    nk = [pref * kab[k] * max(eps(Float64) * sqrt(length(nd.r)), cfg.y_rel_noise) for k in 1:K]
    ModeAmplitude(A.omega, A.I, A.Z, A.H, A.Bsn, A.Sobs, A.noise, A.absum, Hk, nk)
end

# the node loop of mode_amplitude: Kahan sums of the whole integrand and of each segment
function _node_pass(ms::ModeSetup, nd::SourceNodes, omega::Float64, m::Int, seg, K::Int)
    sr = 0.0; si = 0.0; cr = 0.0; ci = 0.0; absum = 0.0        # Kahan sums of the real and imaginary parts
    kr = zeros(K); ki = zeros(K); kcr = zeros(K); kci = zeros(K); kab = zeros(K)
    @inbounds for i in eachindex(nd.r)
        term = nd.weight[i] * _kernel_reduced(ms, nd, i) * cis(omega * nd.v[i] - m * nd.psi[i] - _bigphi(omega, m, nd.rstar[i], nd.phiH[i]))
        at = sqrt(abs2(term)); absum += at
        y = real(term) - cr; t = sr + y; cr = (t - sr) - y; sr = t
        y = imag(term) - ci; t = si + y; ci = (t - si) - y; si = t
        K > 1 || continue
        for j in seg.off[i]+1:seg.off[i+1]
            k = seg.comp[j]; tk = seg.fac[j] * term; kab[k] += seg.fac[j] * at
            y = real(tk) - kcr[k]; t = kr[k] + y; kcr[k] = (t - kr[k]) - y; kr[k] = t
            y = imag(tk) - kci[k]; t = ki[k] + y; kci[k] = (t - ki[k]) - y; ki[k] = t
        end
    end
    sr, si, absum, kr, ki, kab
end

function finish_amplitude(ms::ModeSetup, sum::ComplexF64, absum::Float64, nnodes::Int, cfg::ConvolutionConfig)
    omega = ms.omega
    I = -cfg.mu * sum; Z = 2im * omega * I / ms.Bsn; H = -2 * ms.Sobs * Z / omega^2
    pref = abs(H / sum); noise = pref * absum * max(eps(Float64) * sqrt(nnodes), cfg.y_rel_noise)
    ModeAmplitude(omega, I, Z, H, ms.Bsn, ms.Sobs, noise, pref * absum, [H], [noise])
end
