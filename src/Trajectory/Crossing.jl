# The two separatrix-crossing scenarios (Sec. II C).
#
# The sign of dE = E - E_sep(Lz, Q) at the anchor decides the scenario, and it is read off the root structure of R(r)
# of the anchor constants, which KerrGeodesics classifies:
#   "Real1"   (four real roots, three outside r_+): dE_a < 0, the gap [r_2, r_3] is still open. The ingoing crossing
#             happens after the anchor, while the particle moves from r_4 towards r_3.
#   "Complex" (two real roots and a complex pair): dE_a > 0, r_2 and r_3 have already met and moved off the real axis.
#             The outgoing crossing happened after the previous pericentre, before the anchor.
# The crossing itself is where dE(lambda) changes sign, located by bisection on the dense legs.

energy_offset(T::ITPTrajectory, y) = energy_offset(T.model, y[6], y[7], y[8])

function _sign_change(f, lo, hi)
    flo = f(lo)
    for _ in 1:100
        mid = (lo + hi) / 2
        (f(mid) > 0) == (flo > 0) ? (lo = mid; flo = f(mid)) : (hi = mid)
        hi - lo < 1e-12 * max(1.0, abs(mid)) && break
    end
    (lo + hi) / 2
end

"""
    crossing(T::ITPTrajectory) -> (scenario, root_class, dE_anchor, lambda_cross)

Scenario `:ingoing` or `:outgoing`, the KerrGeodesics root class of the anchor constants and the Mino time at which
dE(lambda) crosses zero.
"""
function crossing(T::ITPTrajectory)
    y0 = T.forward(0.0)
    _, class = KG.classify_orbit(T.a, y0[6], y0[7], y0[8])
    dEa = energy_offset(T, y0)
    if class == "Real1"
        f = λ -> energy_offset(T, T.forward(λ))
        λc = _sign_change(f, 0.0, T.λtaper)
        return (scenario=:ingoing, root_class=class, dE_anchor=dEa, lambda_cross=λc)
    end
    f = λ -> energy_offset(T, T.backward(λ))
    λp = T.info["pericentres"][end]               # the pericentre before the anchor
    (scenario=:outgoing, root_class=class, dE_anchor=dEa, lambda_cross=_sign_change(f, λp, 0.0))
end
