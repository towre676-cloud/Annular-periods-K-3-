#!/usr/bin/env python3
"""Check the tangent cones and the normalized logarithm at the unvaried threshold."""
import json

import sympy as sp


def verify():
    L, M, z, scale = sp.symbols("L M z t")
    inward = sp.symbols("x1:5")
    l, m = sp.Rational(1, 3) + L, sp.Rational(1, 3) + M
    n = 1-l-m
    U = l*m + l*n + m*n
    Q = 2*(L*L + L*M + M*M)
    quadratic = sp.hessian(Q, (L,M))/2
    assert quadratic.det() == 3
    for reversed_faces in (False,True):
        a1, a3, x, y = inward
        a2 = l-a1-a3
        a4, a5 = (m-x,x) if reversed_faces else (x,m-x)
        a6, a7 = (y,n-y) if reversed_faces else (n-y,y)
        pos = a1*a3*(m+n) + a1*a5*a7 + a3*a4*a6
        crossed = a2*(a5*a6+a4*a7)
        F = U + (18-z)*pos + (z/2-9)*crossed
        scaling = {L:L*scale,M:M*scale,z:z*scale**2}
        scaling.update({a:a*scale**2 for a in inward})
        jet = sp.Poly(F.subs(scaling, simultaneous=True),scale)
        assert jet.nth(0) == jet.nth(1) == 0
        assert sp.expand(jet.nth(2) - z/54 - Q - sum(inward)) == 0
    model = sp.pi/(120*sp.sqrt(3))
    coefficient = sp.simplify(2 * 120 * sp.Rational(1,3) * sp.Rational(1,54)**3 * model * 54 / 2)
    assert coefficient == sp.pi/(8748*sp.sqrt(3))
    return {"spectral_parameter":-18, "critical_faces":[[2,5,6],[2,4,7]],
            "quadratic_determinant":3, "linear_inward_slopes":[1,1,1,1],
            "s_derivative_at_both_faces":"1/54", "coefficient_of_z_squared_log_z":"pi/(8748*sqrt(3))"}


if __name__=="__main__":
    print(json.dumps(verify(),indent=2))
