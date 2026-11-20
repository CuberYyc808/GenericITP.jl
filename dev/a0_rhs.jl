# a = 0: the right-hand side at the same physical state (r, u_r, E, L^2) for different x; which term depends on x (Cluster).
using GenericITP, Printf
import GenericITP as G
e = 0.3; xs = (1.0, 0.999, 0.9, 0.5, 0.1)
Ts = Dict(x => itp_trajectory(0.0, e, x, 1e-5, 0.5, 0.3; flux=flux_grid(0.0, x)) for x in xs)
T1 = Ts[1.0]
for λ in (-20.0, -5.0, 0.0, 2.0, 5.0, 7.0)
    s = source_state(T1, λ); y1 = λ >= T1.λsplit ? T1.forward(λ) : T1.backward(λ)
    r, ur, E, L = y1[1], y1[2], y1[6], y1[7]; Lt = abs(L)
    println("lambda = $λ: r = $r, u_r = $ur")
    for x in xs
        M = Ts[x].model
        y = [r, ur, 0.7, 0.0, 0.0, E, x * Lt, (1 - x^2) * Lt^2]; du = zeros(8)
        G.rhs!(du, y, M, λ)
        A = G.polar_amplitude(0.0, E, y[7], y[8])[1]
        o = G.osculating_orbit(0.0, E, y[7], y[8]); d = G.separatrix_distance(M.tb, o)
        N = norms(M.tb, d, o, A, y[7]); F = fluxes(M.tb, d, o)
        @printf("  x %+.3f: u_r' %.15e E' %.15e (L^2)' %.15e | d %.12f e %.12f F_E %.12e N_E %.12e N_L %.12e k_R %.8e\n",
                x, du[2], du[6], 2y[7] * du[7] + du[8], d, o === nothing ? NaN : o.e, F[1], N[1], N[2], N[3])
    end
end
