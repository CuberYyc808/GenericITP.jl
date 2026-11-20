# a = 0: the radial motion must not depend on x (spherical symmetry): t_LR, E_LR and L^2 = Lz^2 + Q at the light ring
# over x, and the grid norms at a few (d, e) (Cluster).
using GenericITP, Printf
import GenericITP as G
e = parse(Float64, ARGS[1])
xs = (1.0, 0.999, 0.9, 0.5, 0.1, 0.01, -0.5, -1.0)
grids = Dict(x => flux_grid(0.0, x) for x in xs)
for x in xs
    tb = grids[x]
    T = itp_trajectory(0.0, e, x, 1e-5, 0.5, 0.3; flux=tb)
    @printf("x %+6.3f: t_LR %.10f  E_LR %.13f  L^2_LR %.12f  lambda_LR %.10f  lambda_past %.8f  dE- %.6e dE+ %.6e\n", x, T.info["t_LR_raw"],
            T.info["E_LR"], T.info["L_LR"]^2 + T.info["Q_LR"], T.info["lambda_LR"], lambda_past(T), T.info["dE_minus"], T.info["dE_plus"])
end
for (d, ee) in ((0.001, 0.1), (0.01, 0.3), (0.1, 0.3), (0.2, 0.6))
    for x in xs
        tb = grids[x]; o = (e=ee, p=6 + 2ee + d)
        N = norms(tb, d, o, x, x * 3.5); F = fluxes(tb, d, o)
        @printf("d %.3f e %.2f x %+6.3f: F_E %.12e  N_E %.12e N_L %.12e k_R %.6e\n", d, ee, x, F[1], N[1], N[2], N[3])
    end
end
