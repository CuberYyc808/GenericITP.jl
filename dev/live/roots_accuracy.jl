# Accuracy of the osculating orbit along a trajectory (Cluster): the radial roots from Newton and Vieta (the package) and
# from the eigenvalues of the companion matrix (the production code), against BigFloat roots.
#   julia dev/live/roots_accuracy.jl
using GenericITP, Printf
import GenericITP as G
setprecision(BigFloat, 256)
function big_orbit(a, E, L, Q, z)                    # Newton in BigFloat on each root from the Float64 roots
    E, L, Q, a = big(E), big(L), big(Q), big(a); c4 = E^2 - 1
    c1 = 2 / c4; c2 = (a^2 * c4 - L^2 - Q) / c4; c3 = 2((L - a * E)^2 + Q) / c4; c0 = -a^2 * Q / c4
    P(x) = (((x + c1) * x + c2) * x + c3) * x + c0; dP(x) = ((4x + 3c1) * x + 2c2) * x + c3
    r = [big(real(w)) for w in z]
    for k in 1:4, _ in 1:60
        r[k] -= P(r[k]) / dP(r[k])
    end
    ra, rp = r[1], r[2]
    (p=2ra * rp / (ra + rp), e=(ra - rp) / (ra + rp), r2=rp, r3=r[3])
end
for (a, e, x, U, chi) in ((0.9, 0.85, 1.0, 0.5, 0.0), (0.9, 0.85, 0.5, 0.5, pi / 3), (0.9, 0.6, -0.6, 0.5, 1.0))
    T = itp_trajectory(a, e, x, 1e-5, U, chi; n_back=3)
    worst = zeros(4); n = 0
    for λ in range(T.λpast, T.λtaper; length=2000)
        y = λ >= T.λsplit ? T.forward(λ) : T.backward(λ); E, L, Q = y[6], y[7], y[8]
        zf = G.fast_radial_roots(a, E, L, Q); ze = G.radial_roots_sorted(a, E, L, Q)
        (zf === nothing || any(w -> abs(imag(w)) > 0, zf[1:3])) && continue
        of = G._osculating(a, E, L, Q, zf); oe = G._osculating(a, E, L, Q, ze)
        (of === nothing || oe === nothing) && continue
        ob = big_orbit(a, E, L, Q, zf); n += 1
        worst[1] = max(worst[1], Float64(abs(of.p - ob.p))); worst[2] = max(worst[2], Float64(abs(of.e - ob.e)))
        worst[3] = max(worst[3], Float64(abs(oe.p - ob.p))); worst[4] = max(worst[4], Float64(abs(oe.e - ob.e)))
    end
    @printf("a %.2f e %.2f x %+.2f: %d points; Newton-Vieta |dp| %.1e |de| %.1e; eigenvalues |dp| %.1e |de| %.1e\n", a, e, x, n, worst...)
end
