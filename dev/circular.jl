# e = 0 limits (Cluster): ISCO (x = 1) and ISSO (x = 0.5), start independence (Ori-Thorne time L0), mass ratio, and the
# x -> 1 continuity of the inclined construction.  julia --project=<Fig. 1 env> dev/circular.jl <out.csv>
using GenericITP, Printf
out = ARGS[1]
rows = Any[]
function run(a, x, mu, L0, chi)
    I = isso_data_cached(a, x)
    t = @elapsed T = isso_trajectory(a, x, mu, chi; isso=I, L0=L0)
    s = source_state(T, T.info["lambda_ref"]); sL = source_state(T, T.info["lambda_LR"])
    # time and azimuth from the reference crossing (r = r_I, last downward) to the light ring: origin independent
    r = (a=a, x=x, mu=mu, L0=L0, chi=chi, seconds=t, turns=T.info["turns_before_ref"], dt_ref_LR=sL.t - s.t, dphi_ref_LR=sL.phi - s.phi,
         du_ref_LR=sL.u - s.u, E_LR=T.E, L_LR=T.L, Q_LR=T.Q, theta_LR=sL.theta, polar_error=T.info["polar_match_error"])
    @printf("a %.2f x %.5f mu %.0e L0 %5.0f: %.1f s, %.1f turns, t(ref->LR) %.6f, phi %.6f, E %.12f L %.12f Q %.6e\n",
            a, x, mu, L0, t, r.turns, r.dt_ref_LR, r.dphi_ref_LR, T.E, T.L, T.Q)
    push!(rows, r)
end
for x in (1.0, 0.5), L0 in (-30.0, -60.0, -120.0)
    run(0.9, x, 1e-5, L0, pi / 2)
end
for x in (1.0, 0.5), mu in (1e-4, 1e-6)
    run(0.9, x, mu, -60.0, pi / 2)
end
for x in (0.9999, 0.999, 0.99)
    run(0.9, x, 1e-5, -60.0, pi / 2)
end
open(out, "w") do io
    println(io, join(string.(keys(rows[1])), ","))
    for r in rows; println(io, join(values(r), ",")); end
end
