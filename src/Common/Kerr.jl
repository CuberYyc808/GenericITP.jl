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

With cos(theta) = sqrt(z_-) sin(chi), Eq. (35): dchi/dlambda = sqrt(beta z_+ - beta z_- sin^2 chi).
"""
function polar_amplitude(a, E, L, Q)
    β = a^2 * (1 - E^2); b = L^2 + Q + β
    bzp = (b + sqrt(max(b^2 - 4β * Q, 0.0))) / 2; zm = Q / bzp
    (sqrt(max(zm, 0.0)), bzp, β * zm)
end

"dt/dlambda and dphi/dlambda, Eqs. (1a), (1d); s2 = sin^2 theta."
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
r_a = p/(1-e), r_p = p/(1+e). `nothing` when the orbit has no bound part (r_2, r_3 complex or r_3 >= r_2). A circular
orbit (r_a = r_p, found as a conjugate pair within rounding) gives e = 0.
"""
function osculating_orbit(a, E, L, Q)
    z = radial_roots_sorted(a, E, L, Q)
    # nearly circular: the double root r_a = r_p comes out as a pair with a tiny imaginary part
    if abs(imag(z[1])) > 0 && abs(imag(z[1])) < 1e-6 * real(z[1]) && imag(z[3]) == 0 && real(z[3]) < real(z[1])
        rc = real(z[1])
        return (p=rc, e=0.0, r1=rc, r2=rc, r3=real(z[3]), r4=real(z[4]))
    end
    if maximum(abs(imag(z[k])) for k in 1:3) > 1e-12 * abs(real(z[1]))
        # near e = 0 and the separatrix three roots crowd together and the eigenvalues carry ~eps^(1/3) errors: polish them
        # and call a root real when its nearest conjugate is itself (conjugate pairing, as KerrGeodesics does)
        z = polished_roots(a, E, L, Q, z)
        isreal_(i) = argmin(j -> abs(z[i] - conj(z[j])), 1:4) == i
        all(isreal_, 1:3) || return nothing
        z = sort(real.(z); rev=true)
    end
    real(z[2]) <= real(z[3]) && return nothing
    ra, rp = real(z[1]), real(z[2])
    (p=2ra * rp / (ra + rp), e=(ra - rp) / (ra + rp), r1=ra, r2=rp, r3=real(z[3]), r4=real(z[4]))
end

"""
    separatrix_energy(a, L, Q, r0, E0) -> (E_sep, r_u)

Top of the radial potential barrier at fixed (Lz, Q): R = dR/dr = 0, solved by Newton in (r, E) from (r0, E0).
E_sep is the energy of the unstable spherical orbit at r_u (Eq. 4 at the separatrix).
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

"C-infinity step from 0 (x <= 0) to 1 (x >= 1); the turn-off sigma(r) of Eq. (22)."
smoothstep(x) = x <= 0 ? 0.0 : x >= 1 ? 1.0 : (f = exp(-1 / x); g = exp(-1 / (1 - x)); f / (f + g))
