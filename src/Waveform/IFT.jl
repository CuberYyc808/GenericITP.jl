# Time domain: r h(u) = int domega H(omega) e^{-i omega u} from the panel representation of the spectrum (oscillatory-kernel
# Gauss-Legendre on each panel, Planck taper on [0.75 W, W], power-law completion below omega_min). No FFT: the sum over the
# quadrature nodes is direct, on a uniform grid with the phase factors advanced by recurrence (`transform`).

Base.@kwdef struct IFTConfig
    u_before_start::Float64 = 20.0      # grid starts at u_start - this
    u_after_LR::Union{Nothing,Float64} = nothing   # grid ends at u_LR + this; nothing = auto, max(1000, n_qnm / omega_I(a)) (see below)
    n_qnm::Float64 = 35.0               # auto end: the (2,2) fundamental QNM has decayed by e^-n_qnm, so the tail window after it
                                        # is long enough as a -> 1 (a = 0.99: 1170 M; a <= 0.98: 1000 M; t25, round 2)
    du::Float64 = 0.25
    check_before_LR::Float64 = 300.0    # spectrum stopping rule watches u in [max(u_start, u_release + check_after_release, u_LR - check_before_LR), grid end]
    check_after_release::Float64 = 20.0 # keeps the window turn-on (u_start .. u_release) out of the stopping rule; -Inf = V5
    u_grid::Union{Nothing,Vector{Float64}} = nothing
end

struct ModeWaveform
    l::Int; m::Int
    u::Vector{Float64}
    h::Vector{ComplexF64}
end

# (2,2,0) Kerr QNM fit (Berti, Cardoso & Will 2006): omega_R = f1 + f2 (1-a)^f3, Q = q1 + q2 (1-a)^q3, omega_I = omega_R / 2Q
function qnm22_omega_I(a)
    j = min(abs(a), 0.9999); wr = 1.5251 - 1.1568 * (1 - j)^0.1292; Q = 0.7000 + 1.4187 * (1 - j)^(-0.4990)
    wr / (2Q)
end
u_after_LR(cfg::IFTConfig, a) = cfg.u_after_LR !== nothing ? cfg.u_after_LR : max(1000.0, cfg.n_qnm / qnm22_omega_I(a))

function time_grid(cfg::IFTConfig, u_start, u_LR; a=0.0)
    cfg.u_grid !== nothing && return cfg.u_grid
    collect((u_start - cfg.u_before_start):cfg.du:(u_LR + u_after_LR(cfg, a)))
end

function mode_waveform(R::SpectrumResult, u::Vector{Float64})
    R.status === :failed && error("spectrum of mode ($(R.l),$(R.m)) failed; see its log")
    umin, umax = extrema(u)
    h = transform(quad_nodes(R.panels_plus, umin, umax, R.W_plus), u) .+ transform(quad_nodes(R.panels_minus, umin, umax, R.W_minus), u)
    ModeWaveform(R.l, R.m, u, h)
end
