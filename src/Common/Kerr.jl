# Kerr background (M = 1) and the geodesic potentials in Mino time. These are evaluated at every step of the
# trajectory integration, so they are plain scalar functions; KerrGeodesics gives the same quantities with more
# bookkeeping and is used where a call happens once per trajectory.

horizons(a) = (1 + sqrt(1 - a^2), 1 - sqrt(1 - a^2))

"Tortoise coordinate with the GSN / KerrGeodesics convention."
function rstar_of_r(a, r)
    rp, rm = horizons(a)
    r + 2rp / (rp - rm) * log((r - rp) / 2) - 2rm / (rp - rm) * log((r - rm) / 2)
end

"Horizon-regular azimuth shift: psi = phi + horizon_azimuth(a, r)."
function horizon_azimuth(a, r)
    rp, rm = horizons(a)
    a / (rp - rm) * log((r - rp) / (r - rm))
end

"Radial potential R(r) = P^2 - Delta (r^2 + (Lz - a E)^2 + Q), with (dr/dlambda)^2 = R."
Rpot(a, E, L, Q, r) = (P = E * (r^2 + a^2) - a * L; Δ = r^2 - 2r + a^2; P^2 - Δ * (r^2 + (L - a * E)^2 + Q))
"dR/dr."
Rr(a, E, L, Q, r) = 4(E^2 - 1) * r^3 + 6r^2 + 2(a^2 * (E^2 - 1) - L^2 - Q) * r + 2((L - a * E)^2 + Q)
"d^2R/dr^2."
Rrr(a, E, L, Q, r) = 12(E^2 - 1) * r^2 + 12r + 2(a^2 * (E^2 - 1) - L^2 - Q)
"dR/dr differentiated with respect to (E, Lz, Q)."
RrC(a, E, L, Q, r) = (8E * r^3 + 4a^2 * E * r - 4a * (L - a * E), -4L * r + 4(L - a * E), -2(r - 1))
"R differentiated with respect to (E, Lz, Q)."
function RC(a, E, L, Q, r)
    P = E * (r^2 + a^2) - a * L; Δ = r^2 - 2r + a^2
    (2P * (r^2 + a^2) + 2a * Δ * (L - a * E), -2a * P - 2Δ * (L - a * E), -Δ)
end

"Polar potential Theta(theta), with (dtheta/dlambda)^2 = Theta."
Theta_pot(a, E, L, Q, th) = Q - cos(th)^2 * (a^2 * (1 - E^2) + L^2 / sin(th)^2)

"Roots z_-, z_+ of beta z^2 - (Q + Lz^2 + beta) z + Q = 0 in z = cos^2 theta, beta = a^2 (1 - E^2)."
function polar_roots_z(a, E, L, Q)
    β = a^2 * (1 - E^2); b = Q + L^2 + β
    β < 1e-300 && return (zminus=Q / b, zplus=Inf)
    zp = (b + sqrt(b^2 - 4β * Q)) / (2β)
    (zminus=Q / (β * zp), zplus=zp)
end

"""
    polar_amplitude(a, E, L, Q) -> (sqrt(z_-), beta z_+, beta z_-)

With cos(theta) = sqrt(z_-) sin(chi), Eq. (28): dchi/dlambda = sqrt(beta z_+ - beta z_- sin^2 chi).
"""
function polar_amplitude(a, E, L, Q)
    β = a^2 * (1 - E^2); b = L^2 + Q + β
    bzp = (b + sqrt(max(b^2 - 4β * Q, 0.0))) / 2; zm = Q / bzp
    (sqrt(max(zm, 0.0)), bzp, β * zm)
end

"dt/dlambda and dphi/dlambda, Eqs. (1), (4); s2 = sin^2 theta."
function dt_dphi(a, E, L, Q, r, s2)
    Δ = r^2 - 2r + a^2; P = E * (r^2 + a^2) - a * L
    ((r^2 + a^2) * P / Δ - a * (a * E * s2 - L), a * P / Δ - (a * E - L / s2))
end

"Roots of R(r) (companion-matrix eigenvalues), sorted by decreasing real part."
function radial_roots_sorted(a, E, L, Q)
    c4 = E^2 - 1
    c = (2 / c4, (a^2 * (E^2 - 1) - L^2 - Q) / c4, 2((L - a * E)^2 + Q) / c4, -a^2 * Q / c4)
    C = [-c[1] -c[2] -c[3] -c[4]; 1.0 0.0 0.0 0.0; 0.0 1.0 0.0 0.0; 0.0 0.0 1.0 0.0]
    sort(complex.(eigvals(C)); by=z -> -real(z))
end

"""
    fast_radial_roots(a, E, L, Q) -> the four roots (complex, sorted by decreasing real part) or `nothing`

The roots of R(r) for E < 1 without the eigenvalue solver. With p = R/(E^2 - 1) = x^4 + c1 x^3 + c2 x^2 + c3 x + c0, two
real roots come from Newton's method, the largest from above (starting at the sum of the roots) and the smallest from
x = 0 (both monotone when the roots are real), and the other two from Vieta's formulas, sigma = -c1 - r1 - r4 and
pi = c2 - r1 r4 - (r1 + r4) sigma. The two remaining Vieta relations check the result; `nothing` when they fail or
Newton leaves its monotone branch (the caller then uses the eigenvalues). This is the call made at every step of the
trajectory integration.
"""
function fast_radial_roots(a, E, L, Q)
    c4 = E^2 - 1
    c4 < 0 || return nothing
    c1 = 2 / c4; c2 = (a^2 * c4 - L^2 - Q) / c4; c3 = 2((L - a * E)^2 + Q) / c4; c0 = -a^2 * Q / c4
    P(x) = (((x + c1) * x + c2) * x + c3) * x + c0
    dP(x) = ((4x + 3c1) * x + 2c2) * x + c3
    r1 = -c1                                              # p > 0 and p' > 0 to the right of the largest root
    for _ in 1:200
        f = P(r1); g = dP(r1)
        (g > 0 && isfinite(f)) || return nothing
        dx = f / g; r1 -= dx
        abs(dx) <= 1e-12 * abs(r1) && break               # quadratic convergence: the step applied leaves ~ dx^2
    end
    r4 = 0.0                                              # p > 0 and p' < 0 to the left of the smallest root
    if c0 != 0
        for _ in 1:200
            f = P(r4); g = dP(r4)
            g < 0 || return nothing
            dx = f / g; r4 -= dx
            abs(dx) <= 1e-12 * abs(r4) && break
        end
    end
    σ = -c1 - r1 - r4; π_ = c2 - r1 * r4 - (r1 + r4) * σ
    e3 = r1 * r4 * σ + (r1 + r4) * π_; e4 = r1 * r4 * π_
    abs(e3 + c3) <= 1e-10 * (abs(r1 * r4 * σ) + abs((r1 + r4) * π_) + abs(c3)) || return nothing
    abs(e4 - c0) <= 1e-10 * (abs(e4) + abs(c0)) || return nothing
    D = σ^2 - 4π_
    if D >= 0
        s = sqrt(D); ra = (σ + s) / 2; rb = ra == 0 ? 0.0 : π_ / ra
        z2 = complex(ra); z3 = complex(rb)
    else
        z2 = complex(σ / 2, sqrt(-D) / 2); z3 = conj(z2)
    end
    _sort4(complex(r1), z2, z3, complex(r4))
end

# four numbers by decreasing real part (sorting network)
function _sort4(a, b, c, d)
    real(a) < real(b) && ((a, b) = (b, a)); real(c) < real(d) && ((c, d) = (d, c))
    real(a) < real(c) && ((a, c) = (c, a)); real(b) < real(d) && ((b, d) = (d, b))
    real(b) < real(c) && ((b, c) = (c, b))
    (a, b, c, d)
end

"Aberth iterations on the quartic R(r)/(E^2 - 1) from the starting roots z."
function polished_roots(a, E, L, Q, z; iterations=30)
    c4 = E^2 - 1
    c = (1.0, 2 / c4, (a^2 * (E^2 - 1) - L^2 - Q) / c4, 2((L - a * E)^2 + Q) / c4, -a^2 * Q / c4)
    P(x) = (((c[1] * x + c[2]) * x + c[3]) * x + c[4]) * x + c[5]
    dP(x) = ((4c[1] * x + 3c[2]) * x + 2c[3]) * x + c[4]
    w = ComplexF64.(z) .+ 1e-9im .* (1:4)          # break the conjugate symmetry so that pairs can separate or merge
    for _ in 1:iterations
        for i in 1:4
            q = P(w[i]) / dP(w[i])
            s = sum(1 / (w[i] - w[j]) for j in 1:4 if j != i)
            w[i] -= q / (1 - q * s)
        end
    end
    w
end

"""
    osculating_orbit(a, E, L, Q)

Semi-latus rectum and eccentricity of the bound orbit with these constants, from the two largest roots
r_a = p/(1-e), r_p = p/(1+e). `nothing` when the orbit has no bound part (r_2, r_3 complex or r_3 >= r_2). The roots
come from `fast_radial_roots`, or from the eigenvalues where it fails (there a circular orbit, r_a = r_p found as a
conjugate pair within rounding, gives e = 0).
"""
function osculating_orbit(a, E, L, Q)
    z = fast_radial_roots(a, E, L, Q)
    z === nothing && return _osculating(a, E, L, Q, radial_roots_sorted(a, E, L, Q))
    # r_2, r_3 from Vieta are the roots of a quadratic: a complex pair is a negative discriminant, beyond the separatrix
    (imag(z[2]) != 0 || imag(z[3]) != 0 || real(z[2]) <= real(z[3])) && return nothing
    ra, rp = real(z[1]), real(z[2])
    (p=2ra * rp / (ra + rp), e=(ra - rp) / (ra + rp), r1=ra, r2=rp, r3=real(z[3]), r4=real(z[4]))
end

function _osculating(a, E, L, Q, z)
    # nearly circular: the double root r_a = r_p comes out as a pair with a tiny imaginary part
    if abs(imag(z[1])) > 0 && abs(imag(z[1])) < 1e-6 * real(z[1]) && imag(z[3]) == 0 && real(z[3]) < real(z[1])
        rc = real(z[1])
        return (p=rc, e=0.0, r1=rc, r2=rc, r3=real(z[3]), r4=real(z[4]))
    end
    im = max(abs(imag(z[1])), abs(imag(z[2])), abs(imag(z[3])))
    im > 1e-6 * abs(real(z[1])) && return nothing             # a complex pair beyond any rounding: no bound orbit
    # near e = 0 and the separatrix three roots crowd together and carry ~eps^(1/3) errors: polish them
    im > 1e-12 * abs(real(z[1])) && return _osculating_polished(a, E, L, Q, z)
    real(z[2]) <= real(z[3]) && return nothing
    ra, rp = real(z[1]), real(z[2])
    (p=2ra * rp / (ra + rp), e=(ra - rp) / (ra + rp), r1=ra, r2=rp, r3=real(z[3]), r4=real(z[4]))
end

# eigenvalue roots: Aberth polish; a root is real when its nearest conjugate is itself (conjugate pairing, as KerrGeodesics
# does)
function _osculating_polished(a, E, L, Q, z)
    w = polished_roots(a, E, L, Q, z)
    all(i -> argmin(j -> abs(w[i] - conj(w[j])), 1:4) == i, 1:3) || return nothing
    r = sort(real.(w); rev=true)
    r[2] <= r[3] && return nothing
    (p=2r[1] * r[2] / (r[1] + r[2]), e=(r[1] - r[2]) / (r[1] + r[2]), r1=r[1], r2=r[2], r3=r[3], r4=r[4])
end

"""
    separatrix_energy(a, L, Q, r0, E0) -> (E_sep, r_u)

Top of the radial potential barrier at fixed (Lz, Q): R = dR/dr = 0, solved by Newton in (r, E) from (r0, E0).
E_sep is the energy of the unstable spherical orbit at r_u (Eq. 9).
"""
function separatrix_energy(a, L, Q, r0, E0)
    r, E = Float64(r0), Float64(E0)
    for _ in 1:60
        F1 = Rpot(a, E, L, Q, r); F2 = Rr(a, E, L, Q, r)
        J11 = F2; J12 = RC(a, E, L, Q, r)[1]; J21 = Rrr(a, E, L, Q, r); J22 = RrC(a, E, L, Q, r)[1]
        det = J11 * J22 - J12 * J21
        dr = (-F1 * J22 + J12 * F2) / det; dE = (-J11 * F2 + J21 * F1) / det
        r += dr; E += dE
        (abs(dr) < 1e-15 && abs(dE) < 1e-16) && break
    end
    (E, r)
end

"""
    barrier_energy(a, E, L, Q, r0) -> E_sep(Lz, Q)

The energy of the top of the barrier at fixed (Lz, Q), as `separatrix_energy`, for the right-hand side: Newton from
(r0, E) next to the separatrix, stopped at rounding.
"""
function barrier_energy(a, E, L, Q, r0)
    r = r0; Es = E
    for _ in 1:12
        F1 = Rpot(a, Es, L, Q, r); F2 = Rr(a, Es, L, Q, r)
        J11 = F2; J12 = RC(a, Es, L, Q, r)[1]; J21 = Rrr(a, Es, L, Q, r); J22 = RrC(a, Es, L, Q, r)[1]
        det = J11 * J22 - J12 * J21
        dr = (-F1 * J22 + J12 * F2) / det; dE = (-J11 * F2 + J21 * F1) / det
        r += dr; Es += dE
        abs(dE) <= 4eps(Es) && break
    end
    Es
end

"""
    photon_ring_radius(a, Lz, Q)

Spherical photon orbit with the particle's inclination cos I = Lz / sqrt(Lz^2 + Q), bisected to machine precision
(prograde or retrograde equatorial light ring for Q = 0).
"""
function photon_ring_radius(a, L, Q)
    rpro = 2 * (1 + cos(2 / 3 * acos(-a))); rret = 2 * (1 + cos(2 / 3 * acos(a)))
    (Q == 0 || a == 0) && return (L >= 0 ? rpro : rret)
    target = L / sqrt(L^2 + Q)
    cosI(r) = (ξ = -(r^3 - 3r^2 + a^2 * r + a^2) / (a * (r - 1)); η = r^3 * (4a^2 - r * (r - 3)^2) / (a^2 * (r - 1)^2);
               ξ / sqrt(ξ^2 + max(η, 0.0)))
    lo, hi = rpro + 1e-9, rret - 1e-9; flo = cosI(lo) - target
    for _ in 1:200
        mid = (lo + hi) / 2; (mid == lo || mid == hi) && break
        fm = cosI(mid) - target
        (fm > 0) == (flo > 0) ? (lo = mid; flo = fm) : (hi = mid)
    end
    (lo + hi) / 2
end

"C-infinity step from 0 (x <= 0) to 1 (x >= 1); the turn-off sigma(r) of Eq. (56)."
smoothstep(x) = x <= 0 ? 0.0 : x >= 1 ? 1.0 : (f = exp(-1 / x); g = exp(-1 / (1 - x)); f / (f + g))
