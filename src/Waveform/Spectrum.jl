# Adaptive frequency sampling of H(omega) (V5 method, plunge_ext version with the noise-plateau exit).
#   demodulation  each panel interpolates G = H e^{-i omega tau_p}; tau_p is the |H|-weighted group delay on the previous panel
#   panels        Clenshaw-Curtis (Chebyshev-Lobatto) points; n doubled (old points reused) until the old interpolant predicts
#                 the new points to max(rtol max|G|, rtol_glob max|H|, cnoise noise); split in halves when n would exceed nmax.
#                 accept = :subset (default): before evaluating all n new points of level 2n, evaluate `nsub` of them, spread
#                 over the panel; if the level-n interpolant predicts those within tol, the level-n panel is accepted. Otherwise
#                 the remaining new points are evaluated and the step proceeds exactly as with :double (the V5 rule, which
#                 accepts the level-2n interpolant), so the noise-plateau exit below is unchanged.
#                 Noise plateau: when doubling no longer helps (err(2n) >= 0.5 err(n), 2n >= 64) and err <= 30 cnoise noise, the
#                 panel is accepted as noise limited. This must not be loosened (a looser rule left a 6% tail ripple at a = 0.99).
#   outer stop    time-domain change on [u_lo, u_hi] below max(rel_local |h|, abs_floor peak) for nstop panels, or omega_max
#   inner stop    power law |H| ~ c omega^p; stop when the remainder is below trem x the error budget, or at omega_min
#                 inner panels are [b / q_in, b] with n0_in (|H| ~ omega^p is very smooth there; V5: q_in = 2, n0_in = n0)
# Peaks are resolved automatically: panels split wherever H varies quickly.

Base.@kwdef struct SpectrumConfig
    w_start::Float64 = 0.1
    n0::Int = 16; nmax::Int = 256; maxdepth::Int = 6; hmax::Float64 = 1.0; minwidth_frac::Float64 = 1 / 16
    rtol::Float64 = 1e-12; rtol_glob::Float64 = 1e-13; cnoise::Float64 = 10.0   # production values (Letter Figure 1 "fid")
    rel_local::Float64 = 1e-9; abs_floor::Float64 = 1e-14; nstop::Int = 2
    omega_max::Float64 = 12.0            # hard cap on |omega| (reported when reached); source nodes are built to resolve it
    w_stop_min::Float64 = Inf            # the outer stopping rule may end the march only beyond this |omega|; Inf = always march to omega_max
                                         # (the rule stopped long OT sources at W ~ 2.5 with 10% tail errors, t22)
    omega_min::Float64 = 1e-6            # hard floor of the inner march (1e-3 breaks the tail at u - u_LR ~ 1000)
    trem::Float64 = 1e-2
    accept::Symbol = :double             # :double (V5: accept the level-2n panel after checking all new points) or :subset (spot check of nsub points;
                                         # cheaper, but it left a 14% ripple on the circular OT a=0 tail, t22c)
    nsub::Int = 8
    q_in::Float64 = 8.0                  # inner panels [b / q_in, b] (V5: 2)
    n0_in::Int = 8                       # n0 of the inner panels (V5: n0)
    du_check::Float64 = 2.0
    max_evals::Int = 200000              # soft budget of new real-frequency evaluations
    max_seconds::Float64 = Inf           # soft wall-time budget of the sampler
    progress::Float64 = 60.0             # print a progress line at most every `progress` seconds of a mode (Inf: silent)
    verbose::Bool = false
end

struct FrequencyFailure <: Exception
    omega::Float64
    err::Any
end

mutable struct SpectrumState{F}
    evalH::F
    tau0::Vector{Float64}   # initial delay of every source component (segment)
    L::Float64              # half-duration of the longest component: sets the first panel width and the smallest one
    us::Float64; ue::Float64
    hpeak::Float64
    cache::Dict{Float64,ModeAmplitude}
    failures::Vector{FrequencyFailure}
    neval::Int; teval::Float64
    log::Vector{String}
    max_evals::Int
    max_seconds::Float64
    t0::Float64
    exhausted::Bool       # a soft budget was reached: no further refinement, the sampler finishes with what it has
    progress::Float64; tprint::Float64; label::String
end
SpectrumState(evalH, us, ue; max_evals=30000, max_seconds=Inf, tau0=[(us + ue) / 2], L=(ue - us) / 2, progress=Inf, label="") =
    SpectrumState(evalH, collect(Float64, tau0), Float64(L), us, ue, 0.0, Dict{Float64,ModeAmplitude}(), FrequencyFailure[], 0, 0.0, String[], max_evals, max_seconds,
                  time(), false, Float64(progress), time(), String(label))

# a progress line every S.progress seconds, and a note on any single batch of frequencies slower than that
function _progress(S::SpectrumState, todo, dt)
    isfinite(S.progress) || return
    if dt >= S.progress
        msg = @sprintf("%s: %d frequencies took %.0f s (omega in [%.4g, %.4g])", S.label, length(todo), dt, minimum(todo), maximum(todo))
        push!(S.log, msg); println("  GenericITP spectrum ", msg); flush(stdout)
    end
    if time() - S.tprint >= S.progress
        wmax = isempty(S.cache) ? 0.0 : maximum(abs, keys(S.cache))
        @printf("  GenericITP spectrum %s: %d frequencies, |omega| up to %.3g, %.0f s\n", S.label, S.neval, wmax, time() - S.t0); flush(stdout)
        S.tprint = time()
    end
end
ncomp(S::SpectrumState) = length(S.tau0)

function _check_budget!(S::SpectrumState)
    S.exhausted && return true
    if S.neval >= S.max_evals || time() - S.t0 >= S.max_seconds
        S.exhausted = true
        push!(S.log, @sprintf("soft budget reached after %d evaluations, %.0f s: refinement stopped, result flagged", S.neval, time() - S.t0))
    end
    S.exhausted
end

# (H, noise) of every component at ws, as n x K matrices
function _getH(S::SpectrumState, ws)
    todo = unique(filter(w -> !haskey(S.cache, w), ws))
    if !isempty(todo)
        t0 = time(); res = S.evalH(todo)                 # Vector{Union{ModeAmplitude,FrequencyFailure}}
        bad = FrequencyFailure[]
        for (w, A) in zip(todo, res)
            if A isa ModeAmplitude && isfinite(A.H) && all(isfinite, A.Hc)
                length(A.Hc) == ncomp(S) || error("evaluator returned $(length(A.Hc)) components, sampler expects $(ncomp(S))")
                S.cache[w] = A; S.hpeak = max(S.hpeak, abs(A.H))      # successes are kept even if the batch fails
            else
                push!(bad, A isa FrequencyFailure ? A : FrequencyFailure(w, "non-finite H"))
            end
        end
        S.neval += length(todo); S.teval += time() - t0
        _progress(S, todo, time() - t0)
        isempty(bad) || (append!(S.failures, bad); throw(bad[1]))
    end
    K = ncomp(S)
    ([S.cache[w].Hc[k] for w in ws, k in 1:K], [S.cache[w].noisec[k] for w in ws, k in 1:K])
end

# One frequency panel; column k of f is component k demodulated with its own delay tau[k]: G_k = H_k e^{-i omega tau_k}.
struct Panel
    a::Float64; b::Float64; tau::Vector{Float64}
    t::Vector{Float64}; f::Matrix{ComplexF64}
    err::Float64; tol::Float64; converged::Bool    # worst component (largest err / tol)
end

# max over new points of |old interpolant - new value| and the tolerance, per component
function _panel_err(C::SpectrumConfig, hpeak, t, f, tn, fnew, nz, nzn)
    K = size(f, 2); err = zeros(K); tol = zeros(K)
    for k in 1:K
        fk = view(f, :, k)
        err[k] = maximum(abs(bary(t, fk, tn[j]) - fnew[j, k]) for j in eachindex(tn))
        tol[k] = max(C.rtol * max(maximum(abs, fk), maximum(abs, view(fnew, :, k))), C.rtol_glob * hpeak,
                     C.cnoise * max(maximum(view(nz, :, k)), maximum(view(nzn, :, k))))
    end
    err, tol
end
_worst(err, tol) = (k = argmax(err ./ tol); (err[k], tol[k]))

function _fit_panel(S::SpectrumState, C::SpectrumConfig, a, b, tau::Vector{Float64}; depth=0, n0=C.n0)
    n = n0; mp(x) = (a + b) / 2 + (b - a) / 2 * x; demod(ws, H) = H .* cis.(-ws .* tau')
    t = lobatto(n); w1 = mp.(t); H1, nz = _getH(S, w1); f = demod(w1, H1); errprev = fill(Inf, ncomp(S))
    while true
        t2 = lobatto(2n); tn = t2[2:2:end]
        if C.accept === :subset && 2 <= C.nsub < n      # spot check: accept the level-n panel if nsub new points agree
            isub = unique(round.(Int, range(1, n, length=C.nsub)))
            wsb = mp.(tn[isub]); Hs, nzs = _getH(S, wsb); fs = demod(wsb, Hs)
            errs, tols = _panel_err(C, S.hpeak, t, f, tn[isub], fs, nz, nzs)
            all(errs .<= tols) && return [Panel(a, b, tau, t, f, _worst(errs, tols)..., true)]
        end
        wn = mp.(tn); Hn, nzn = _getH(S, wn); fnew = demod(wn, Hn)
        err, tol = _panel_err(C, S.hpeak, t, f, tn, fnew, nz, nzn)
        nzmax = [max(maximum(view(nz, :, k)), maximum(view(nzn, :, k))) for k in 1:ncomp(S)]
        f2 = Matrix{ComplexF64}(undef, 2n + 1, ncomp(S)); f2[1:2:end, :] = f; f2[2:2:end, :] = fnew
        ew, tw = _worst(err, tol)
        all(err .<= tol) && return [Panel(a, b, tau, t2, f2, ew, tw, true)]
        _check_budget!(S) && return [Panel(a, b, tau, t2, f2, ew, tw, false)]
        # noise plateau, per component: every component is converged or no longer improves at the noise level
        if 2n >= 64 && all((err .<= tol) .| ((err .>= 0.5 .* errprev) .& (err .<= 30 * C.cnoise .* nzmax)))
            push!(S.log, @sprintf("panel [%.6g, %.6g] noise-limited at n=%d: err %.2e > tol %.2e, accepted", a, b, 2n, ew, tw))
            return [Panel(a, b, tau, t2, f2, ew, tw, true)]
        end
        if 2n >= C.nmax
            if depth >= C.maxdepth || (b - a) / 2 < C.minwidth_frac * C.n0 / max(S.L, 1.0)
                push!(S.log, @sprintf("panel [%.6g, %.6g] not converged: err %.2e > tol %.2e", a, b, ew, tw))
                return [Panel(a, b, tau, t2, f2, ew, tw, false)]
            end
            p1 = _fit_panel(S, C, a, (a + b) / 2, tau; depth=depth + 1, n0=n0)
            p2 = _fit_panel(S, C, (a + b) / 2, b, _clamp_tau(S, _group_delay(p1[end]), tau); depth=depth + 1, n0=n0)
            return vcat(p1, p2)
        end
        errprev = err; n = 2n; t = t2; f = f2; nz = vcat(nz, nzn)
    end
end

function _group_delay(p::Panel)
    o = sortperm(p.t); x = p.t[o]; hw = (p.b - p.a) / 2
    map(1:length(p.tau)) do k
        g = p.f[o, k]; s = 0.0; ws = 0.0
        for j in 1:length(x)-1
            dphi = angle(g[j+1] / g[j]); wt = abs(g[j]) * abs(g[j+1]); s += wt * dphi / (hw * (x[j+1] - x[j])); ws += wt
        end
        ws > 0 ? p.tau[k] + s / ws : p.tau[k]
    end
end
_clamp_tau(S, tau, prev) = (Lc = (S.ue - S.us) / 2; [(S.us - Lc <= tau[k] <= S.ue + Lc) ? tau[k] : prev[k] for k in eachindex(tau)])

# quadrature nodes (omega, weight, G, tau) for output times in [umin, umax]; Planck taper on [0.75W, W] in |omega|.
# The components of a panel are summed at the nodes, G = sum_k G_k e^{i omega (tau_k - tau_1)}, delay tau_1; the node count
# resolves the largest |u - tau_k|, so the time-domain cost does not grow with the number of components.
# The barycentric interpolation of all components at a block of nodes is one real matrix product (the weights of a node
# are shared by all components); summed node by node it was a serial chain of n products per component and node, most of
# the transform time of long sources (hundreds of components). On a symmetric rule (n > 200, gausslegendre) the nodes are
# taken in mirror pairs omega = mid -+ s: e^{i omega dtau} = e^{i mid dtau} e^{-+i s dtau} needs one cis per pair.
# Node count: on a panel the integrand of every u is a polynomial of degree n - 1 (the interpolant) times e^{i k x}, k <= hw UR,
# and N Gauss-Legendre nodes integrate it to rounding once 2N > k + n + 12 k^(1/3): the Legendre coefficients of e^{i k x} fall
# off within a few k^(1/3) past degree k (tested: 8 k^(1/3) reaches the 1e-15 floor for k up to 16000). Panels
# under the Planck taper, which is not a polynomial, keep the earlier N = n + k + 24 (twice the nodes elsewhere).
function quad_nodes(ps::Vector{Panel}, umin, umax, Wtap)
    ws = Float64[]; wq = Float64[]; G = ComplexF64[]; ts = Float64[]
    for p in ps
        hw = (p.b - p.a) / 2; mid = (p.a + p.b) / 2
        UR = maximum(max(abs(umax - tk), abs(umin - tk)) for tk in p.tau); n = length(p.t); k = hw * UR
        tapered = Wtap !== nothing && max(abs(p.a), abs(p.b)) > 0.75Wtap
        x, w = gausslegendre(tapered ? n + ceil(Int, k) + 24 : ceil(Int, (k + n + 12cbrt(k)) / 2) + 12); N = length(x)
        # barycentric weights on the Lobatto points, shared by all components; columns that are zero (the model panels of
        # the inner march carry only the first) are skipped
        bw = [(isodd(j) ? 1.0 : -1.0) * ((j == 1 || j == n) ? 0.5 : 1.0) for j in 1:n]
        live = [k for k in axes(p.f, 2) if any(!iszero, view(p.f, :, k))]; K = length(live)
        dτ = [p.tau[k] - p.tau[1] for k in live]
        F2 = Matrix{Float64}(undef, n, 2K)                 # real parts of the live columns, then their imaginary parts
        for (c, k) in enumerate(live), j in 1:n
            F2[j, c] = real(p.f[j, k]); F2[j, K+c] = imag(p.f[j, k])
        end
        g = Vector{ComplexF64}(undef, N)
        sym = N > 200 && all(i -> x[N+1-i] == -x[i], 1:N÷2)
        nlow = sym ? N ÷ 2 : N                            # nodes taken directly (with their mirror images when sym)
        B = min(nlow, 256); Λ = Matrix{Float64}(undef, B, n); V = Matrix{Float64}(undef, B, 2K)
        Λm = sym ? similar(Λ) : Λ; Vm = sym ? similar(V) : V
        E = sym ? [cis(mid * d) for d in dτ] : ComplexF64[]
        for i0 in 1:B:nlow
            nb = min(B, nlow - i0 + 1)
            _bary_rows!(Λ, x, i0:i0+nb-1, p.t, bw)
            mul!(view(V, 1:nb, :), view(Λ, 1:nb, :), F2)
            if !sym
                @inbounds for r in 1:nb
                    i = i0 + r - 1; om = mid + hw * x[i]; s = zero(ComplexF64)
                    for c in 1:K
                        v = complex(V[r, c], V[r, K+c])
                        s += dτ[c] == 0 ? v : v * cis(om * dτ[c])
                    end
                    g[i] = s
                end
                continue
            end
            _bary_rows!(Λm, x, N+1-i0:-1:N+2-i0-nb, p.t, bw)        # the mirror images, in the same order
            mul!(view(Vm, 1:nb, :), view(Λm, 1:nb, :), F2)
            @inbounds for r in 1:nb
                i = i0 + r - 1; sl = 0.0im; su = 0.0im; sx = hw * x[N+1-i]
                for c in 1:K
                    vl = complex(V[r, c], V[r, K+c]); vu = complex(Vm[r, c], Vm[r, K+c])
                    if dτ[c] == 0
                        sl += vl; su += vu
                    else
                        z = cis(sx * dτ[c]); e = E[c]
                        sl += vl * (e * conj(z)); su += vu * (e * z)
                    end
                end
                g[i] = sl; g[N+1-i] = su
            end
        end
        if sym && isodd(N)                                  # the middle node, omega = mid
            i = N ÷ 2 + 1; _bary_rows!(Λ, x, i:i, p.t, bw); mul!(view(V, 1:1, :), view(Λ, 1:1, :), F2)
            g[i] = sum((dτ[c] == 0 ? 1.0 + 0.0im : E[c]) * complex(V[1, c], V[1, K+c]) for c in 1:K; init=0.0im)
        end
        for i in 1:N
            om = mid + hw * x[i]
            push!(ws, om); push!(wq, hw * w[i] * (Wtap === nothing ? 1.0 : planck(abs(om), 0.75Wtap, Wtap))); push!(G, g[i]); push!(ts, p.tau[1])
        end
    end
    (ws, wq, G, ts)
end

"Rows 1:length(I) of Λ: the normalised barycentric weights (Lobatto points t, weights bw) of the nodes x[I]."
function _bary_rows!(Λ, x, I, t, bw)
    n = length(t)
    @inbounds for (r, i) in enumerate(I)
        xi = x[i]; den = 0.0; hit = 0
        for j in 1:n
            d = xi - t[j]
            d == 0 && (hit = j; break)
            l = bw[j] / d; Λ[r, j] = l; den += l
        end
        if hit > 0
            for j in 1:n; Λ[r, j] = j == hit ? 1.0 : 0.0; end
        else
            for j in 1:n; Λ[r, j] /= den; end
        end
    end
    Λ
end

"""
    transform(nodes, u)

h(u) = sum_k wq_k G_k e^{-i omega_k (u - tau_k)} (oscillatory kernel kept exactly). On a uniform grid u_j = u_1 + (j-1) du
the grid is cut into blocks of B = 256 points; at the first point of a block the phase factor of node k comes from cis,
within the block it is advanced by powers of e^{-i omega_k du}, so that h on all blocks is one complex matrix product,
H[m, b] = sum_k (e^{-i omega_k du})^(m-1) c_k e^{-i omega_k (u_b - tau_k)}, done by BLAS on chunks of nodes. The rounding
of the powers (~256 eps) stays below that of the phase argument itself (eps |omega (u - tau)|). Other grids: the direct sum.
"""
function transform(nodes, u::AbstractVector{Float64})
    ws, wq, G, ts = nodes; n = length(u); nk = length(ws)
    du = n > 1 ? (u[end] - u[1]) / (n - 1) : 0.0
    if n < 3 || any(j -> abs(u[j] - u[1] - (j - 1) * du) > 1e-12 * max(1.0, abs(u[j])), 1:n)
        out = zeros(ComplexF64, n)
        @inbounds for j in 1:n, k in 1:nk
            out[j] += wq[k] * G[k] * cis(-ws[k] * (u[j] - ts[k]))
        end
        return out
    end
    B = 256; nb = cld(n, B); C = 1024
    H = zeros(ComplexF64, B, nb); P = Matrix{ComplexF64}(undef, B, C); V = Matrix{ComplexF64}(undef, C, nb)
    for k0 in 1:C:nk
        kc = min(C, nk - k0 + 1)
        @inbounds for c in 1:kc
            k = k0 + c - 1; r = cis(-ws[k] * du); z = complex(1.0)
            for m in 1:B; P[m, c] = z; z *= r; end
            ck = wq[k] * G[k]
            for b in 1:nb; V[c, b] = ck * cis(-ws[k] * (u[(b-1)*B+1] - ts[k])); end
        end
        mul!(H, view(P, :, 1:kc), view(V, 1:kc, :), true, true)
    end
    vec(H)[1:n]
end

# The time-domain check (a full transform of all panels so far) only feeds the outer stopping rule, so it is done only where
# that rule may stop the march (|omega| >= w_stop_min) or when verbose; with the default w_stop_min = Inf it is skipped
# (it was O(panels^2) and took a large part of the run time of long sources).
function _march_out(S::SpectrumState, C::SpectrumConfig, sg, u_lo, u_hi; other=nothing)
    uchk = collect(u_lo:C.du_check:u_hi); h = min(C.hmax, C.n0 / max(S.L, 1.0)); a = C.w_start; tau = copy(S.tau0)
    ps = Panel[]; prev = nothing; nok = 0; hist = Tuple{Float64,Float64,Int}[]; cur = nothing
    while true
        b = min(a + h, C.omega_max)
        new = sg > 0 ? _fit_panel(S, C, a, b, tau) : _fit_panel(S, C, -b, -a, tau); append!(ps, new)
        h = length(new) > 1 ? minimum(p.b - p.a for p in new) : (length(new[1].t) - 1 <= C.nmax ÷ 4 ? min(2h, C.hmax) : h); a = b
        tau = _clamp_tau(S, _group_delay(sg > 0 ? new[end] : new[1]), tau)
        if C.verbose || a >= C.w_stop_min
            cur = transform(quad_nodes(ps, u_lo, u_hi, a), uchk)
            if prev !== nothing
                href = other === nothing ? abs.(cur) : max.(abs.(cur), other); pk = maximum(href)
                e = max.(C.rel_local .* href, C.abs_floor * pk); d = maximum(abs.(cur .- prev) ./ e); push!(hist, (a, d, S.neval))
                k = length(hist); mm = min(5, k - 1); r = mm >= 1 ? (hist[k][2] / hist[k-mm][2])^(1 / mm) : 1.0
                rest = r < 1 ? d * r / (1 - r) : Inf; nok = (d < 1 && rest < 1) ? nok + 1 : 0
                C.verbose && (@printf("  side %+d  W=%7.3f  width %.4f  tau %8.1f  change/budget %.2e (rest %.1e)  evals %d\n", sg, a, h, tau[end], d, rest, S.neval); flush(stdout))
            end
            prev = cur
        end
        habs() = cur === nothing ? nothing : abs.(cur)
        nok >= C.nstop && a >= C.w_stop_min && return (panels=ps, W=a, hist=hist, capped=false, habs=habs())
        _check_budget!(S) && return (panels=ps, W=a, hist=hist, capped=true, habs=habs())
        a >= C.omega_max && (push!(S.log, @sprintf("side %+d: omega_max = %.3g reached", sg, C.omega_max)); return (panels=ps, W=a, hist=hist, capped=true, habs=habs()))
    end
end

function _march_in(S::SpectrumState, C::SpectrumConfig, sg, emin)
    ps = Panel[]; b = C.w_start; p = 2.0; Hb = abs(S_total(S, sg * b)); rem = Inf; tau = copy(S.tau0); K = ncomp(S)
    while b > C.omega_min
        a = max(b / C.q_in, C.omega_min); nin = C.n0_in > 0 ? C.n0_in : C.n0
        new = sg > 0 ? _fit_panel(S, C, a, b, tau; n0=nin) : _fit_panel(S, C, -b, -a, tau; n0=nin); append!(ps, new)
        tau = _clamp_tau(S, _group_delay(sg > 0 ? new[1] : new[end]), tau)
        Ha = abs(S_total(S, sg * a)); p = log(Hb / Ha) / log(b / a); rem = p > -1 ? Ha * a / (p + 1) : Inf; b = a; Hb = Ha
        rem <= C.trem * emin && break
        _check_budget!(S) && break
    end
    p <= -1 && push!(S.log, @sprintf("side %+d: low-frequency power p = %.2f <= -1 (memory-type), remainder not integrable", sg, p))
    Hbv = S_total(S, sg * b); n = 16; t = lobatto(n); lo, hi = sg > 0 ? (0.0, b) : (-b, 0.0); om = (lo + hi) / 2 .+ (hi - lo) / 2 .* t
    f = zeros(ComplexF64, length(om), K)      # model panel: the total H in column 1, delay 0
    if p < 0                      # |H| grows towards omega = 0 (memory-type, e.g. m = 0): no finite power-law completion
        push!(S.log, @sprintf("side %+d: low-frequency power p = %.2f < 0; [0, %.2e] completed with the constant |H(omega_min)| (flagged)", sg, p, b))
        f[:, 1] .= Hbv
    else
        f[:, 1] = [Hbv * (abs(o) / b)^p for o in om]    # power-law completion (a model panel, not a fit), phase frozen at omega_min
    end
    push!(ps, Panel(lo, hi, zeros(K), t, f, 0.0, 0.0, true))
    (panels=ps, wmin=b, p=p, rem=rem)
end
S_total(S::SpectrumState, w) = (_getH(S, [w]); S.cache[w].H)

struct SpectrumResult
    l::Int; m::Int; s::Int
    plus::NamedTuple; minus::NamedTuple        # outer marches
    inner_plus::NamedTuple; inner_minus::NamedTuple
    panels_plus::Vector{Panel}; panels_minus::Vector{Panel}
    W_plus::Float64; W_minus::Float64
    cache::Dict{Float64,ModeAmplitude}
    failures::Vector{FrequencyFailure}
    neval::Int; teval::Float64; wall::Float64
    log::Vector{String}
    status::Symbol                              # :ok, :capped (omega_max reached), :not_converged (a panel), :budget (soft budget hit), :failed
end

"""
    adaptive_spectrum(evalH, us, ue, u_lo, u_hi; cfg, s, l, m, segments=nothing)

Adaptive sampling of H on both frequency sides. `evalH(ws)` returns, for each omega, a ModeAmplitude or a FrequencyFailure.
With `segments` (SourceSegments; evalH must then return their components in `Hc`) every segment is demodulated with its
own delay on shared panels.
"""
function adaptive_spectrum(evalH, us, ue, u_lo, u_hi; cfg::SpectrumConfig=SpectrumConfig(), s=-2, l=2, m=2,
        segments::Union{Nothing,SourceSegments}=nothing)
    cfg.accept in (:subset, :double) || error("SpectrumConfig.accept must be :subset or :double")
    tau0, hw = segment_layout(segments, us, ue)
    t0 = time(); S = SpectrumState(evalH, us, ue; max_evals=cfg.max_evals, max_seconds=cfg.max_seconds, tau0=tau0, L=maximum(hw),
                                    progress=cfg.progress, label="(s,l,m) = ($s,$l,$m)")
    try
        P = _march_out(S, cfg, +1, u_lo, u_hi); M = _march_out(S, cfg, -1, u_lo, u_hi; other=P.habs)
        uchk = collect(u_lo:cfg.du_check:u_hi)
        hchk = transform(quad_nodes(P.panels, u_lo, u_hi, P.W), uchk) .+ transform(quad_nodes(M.panels, u_lo, u_hi, M.W), uchk)
        emin = minimum(max.(cfg.rel_local .* abs.(hchk), cfg.abs_floor * maximum(abs.(hchk))))
        IP = _march_in(S, cfg, +1, emin); IM = _march_in(S, cfg, -1, emin)
        allp = vcat(IP.panels, P.panels); allm = vcat(IM.panels, M.panels)
        conv = all(p -> p.converged, P.panels) && all(p -> p.converged, M.panels) && all(p -> p.converged, IP.panels) && all(p -> p.converged, IM.panels)
        capped = P.capped || M.capped
        SpectrumResult(l, m, s, P, M, IP, IM, allp, allm, P.W, M.W, S.cache, S.failures, S.neval, S.teval, time() - t0, S.log, S.exhausted ? :budget : !conv ? :not_converged : capped ? :capped : :ok)
    catch err
        push!(S.log, err isa FrequencyFailure ? @sprintf("spectrum aborted: frequency omega = %.17g failed: %s", err.omega, string(err.err)) :
                                                "spectrum aborted: " * sprint(showerror, err))
        nt = NamedTuple()
        SpectrumResult(l, m, s, nt, nt, nt, nt, Panel[], Panel[], NaN, NaN, S.cache, S.failures, S.neval, S.teval, time() - t0, S.log, :failed)
    end
end

"""
    mode_evaluator(nd, s, l, m; conv, fallback_yopts, log, segments=nothing)

Batch evaluator for mode (s, l, m) on source nodes, threaded over frequencies. If `fallback_yopts` is set (default
`conv.fallback_yopts`, which is `nothing`: GSN ISEM only), a frequency whose default GSN solve throws or gives a non-finite
H is retried once with those Y_radial keywords (e.g. the Riccati ODE route, ~20 s) and the retry is written to `log`.
A frequency that still fails is returned as a FrequencyFailure (successes are kept). With `segments` the H of every source
segment is returned too (ModeAmplitude.Hc). `coarse` = [(band, nodes, segments), ...], coarsest first (`coarse_nodes`): a
frequency with |omega| <= band/2 is summed on the first such set instead of `nd`; between 0.8 band/2 and band/2 it passes
smoothly to the next finer set (`blended_amplitude`), so that H stays smooth in omega where the node set changes (a jump
at the noise of H, ~1e-12 of its peak, would ring into the late-time tail).
"""
function mode_evaluator(nd::SourceNodes, s, l, m; conv::ConvolutionConfig=ConvolutionConfig(),
        fallback_yopts::Union{Nothing,NamedTuple}=conv.fallback_yopts, log::Vector{String}=String[],
        segments::Union{Nothing,SourceSegments}=nothing, coarse=())
    lk = ReentrantLock()
    function amplitude(w, cfg)
        k = findfirst(c -> abs(w) <= c[1] / 2, coarse)
        k === nothing && return mode_amplitude(nd, s, l, m, w; cfg=cfg, seg=segments)
        f = smoothstep((abs(w) / (coarse[k][1] / 2) - 0.8) / 0.2)
        f == 0 && return mode_amplitude(coarse[k][2], s, l, m, w; cfg=cfg, seg=coarse[k][3])
        nd2, sg2 = k < length(coarse) ? (coarse[k+1][2], coarse[k+1][3]) : (nd, segments)
        blended_amplitude(coarse[k][2], coarse[k][3], nd2, sg2, f, s, l, m, w; cfg=cfg)
    end
    function attempt(w, cfg)
        try
            A = amplitude(w, cfg)
            isfinite(A.H) ? A : FrequencyFailure(w, "non-finite H")
        catch err
            err isa InterruptException && rethrow()
            FrequencyFailure(w, sprint(showerror, err))
        end
    end
    function (ws)
        out = Vector{Union{ModeAmplitude,FrequencyFailure}}(undef, length(ws))
        Threads.@threads for k in eachindex(ws)
            A = attempt(ws[k], conv)
            if A isa FrequencyFailure && fallback_yopts !== nothing
                B = attempt(ws[k], with(conv; yopts=merge(conv.yopts, fallback_yopts)))
                lock(lk) do
                    push!(log, @sprintf("omega %.17g: default radial solve failed (%s); fallback %s %s", ws[k], first(A.err, 160),
                        string(fallback_yopts), B isa ModeAmplitude ? "succeeded" : "failed too: " * first(B.err, 160)))
                end
                A = B
            end
            out[k] = A
        end
        out
    end
end

"Infinity energy and angular-momentum spectra of the sampled frequencies (per unit mu^2; integrate over both signs of omega)."
function energy_spectrum(R::SpectrumResult)
    ws = sort(collect(keys(R.cache)))
    Z = [R.cache[w].Z for w in ws]
    dE = abs2.(Z) ./ (2 .* ws .^ 2)    # E = (1/16 pi) int du oint |r dh/du|^2 = (1/2) int |Z|^2 / omega^2 domega (h = int H e^{-i omega u} domega, oint |S e^{i m phi}|^2 = 1)
    (omega=ws, dE_domega=dE, dLz_domega=(R.m ./ ws) .* dE)
end
