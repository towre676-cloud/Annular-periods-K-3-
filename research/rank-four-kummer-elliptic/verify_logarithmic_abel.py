#!/usr/bin/env python3
"""Check the log-weighted Abel integral directly against the rank-eleven source."""
import json
from pathlib import Path

import sympy as sp


def zero(expression, label):
    if sp.cancel(expression) != 0:
        raise AssertionError(label)


def main():
    s, a, u, eps = sp.symbols("s a u eps")
    S = s * (s + 12)
    X = u + a
    q_squared = u * (u + 64)
    w_u = -1/(2*X) - q_squared.diff(u)/(2*q_squared)
    w_a = -1/(2*X)
    h = -q_squared/(2*X)
    zero(a*(a-64)*(w_a.diff(a)+w_a**2) + (2*a-64)*w_a + sp.Rational(1,4)
         - h.diff(u) - h*w_u, "exact telescoper on the cubic")
    # (-h * xi * dlog(r)/du) = du/(4 X^(3/2)).
    zero(-h/(2*q_squared) - 1/(4*X), "logarithmic integration by parts")
    zero(sp.diff(-1/(2*sp.sqrt(X)), u) - 1/(4*X**sp.Rational(3, 2)),
         "elementary endpoint primitive")

    path = (Path(__file__).resolve().parent.parent / "rank-three-elliptic-character"
            / "source" / "B11_polynomial_gauge.json")
    b11 = sp.Matrix([[sp.sympify(value, locals={"s": s}) for value in row]
                     for row in json.loads(path.read_text())["B11"]])
    gauge = sp.Matrix([[-s/4, 0], [s*(4-s)/128, 1/s]])
    ae = (gauge.diff(s) + gauge*b11.extract([9, 10], [9, 10])) * gauge.inv()
    coupling = gauge*b11.extract([9, 10], [1, 5])
    char1, char5 = b11[1, 1], b11[5, 5]
    D = s/8
    scalar_matrix = ae + sp.eye(2)*D.diff(s)/D
    aa, b = scalar_matrix[0, 0], scalar_matrix[0, 1]

    k = sp.factor(S.diff(s)**2/(S*(S-64)))
    M = (2*S-64)*S.diff(s)/(S*(S-64))-S.diff(s, 2)/S.diff(s)
    N = k/4
    zero(M + aa + scalar_matrix[1,1]+b.diff(s)/b, "homogeneous first derivative")
    zero(N + aa.diff(s)+b*scalar_matrix[1,0]-(b.diff(s)/b+scalar_matrix[1,1])*aa,
         "homogeneous zeroth derivative")

    def forcing(column, character):
        p = D*coupling[0,column]
        return sp.factor(p.diff(s)+(M+aa+character)*p+b*D*coupling[1,column])

    R1 = forcing(0, char1)
    R5 = forcing(1, char5)
    zero(b11[5,1] - 8/(s*(s+4)), "Kummer off diagonal")

    # q(P) = -4s w, sqrt(X_P) = i sqrt(3) s f1 on s>4.
    eta = -4*s**2
    f1_sq = (s-4)/s
    w_sq = s**2 - 16
    qp_sq = q_squared.subs(u, eta)
    zero(qp_sq - 16*s**2*w_sq, "endpoint q squared")
    zero(S+eta+3*s**2*f1_sq, "endpoint X")
    # r(P) = -(s+w)^2/16 is checked using the defining relation of w.
    w = sp.Symbol("w")
    zero(sp.rem(eta+32-4*s*w+2*(s+w)**2, w**2-w_sq, w), "r(P)")
    # The same telescoper recovers the unweighted rank-three forcing.
    # alpha*rho(P)/f5 = -(s+4)/(96 s²(s-4)) with the declared sheets.
    scalar_abel = (k*h + 2*S.diff(s)*eta.diff(s)*w_a
                   + eta.diff(s)**2*w_u + eta.diff(s,2) + M*eta.diff(s))
    scalar_abel = scalar_abel.subs({a:S, u:eta})
    zero(-(s+4)*scalar_abel/(96*s**2*(s-4)) - R5,
         "ordinary Abel forcing for the second Kummer column")
    # 4*alpha / (sqrt(X_P) f1) = 1/[3(s-4)].
    delta = (eta.diff(s)**2/qp_sq - k)/(6*(s-4))
    p5 = D*coupling[0,1]
    zero(R1 + 8*p5/(s*(s+4)) - 8*R5/(s+4) - delta,
         "log-weighted Abel forcing compared with source B11")

    # The fixed-X endpoint shifts V by a homogeneous solution in the limit.
    local = sp.cancel((S.diff(s)**2/q_squared.subs(u, eps-S)-k)/eps)
    assert sp.denom(local).subs(eps, 0) != 0
    print("PASS: exact telescoper, logarithmic primitive, scalar reduction from B11, "
          "endpoint branches squared, both character forcings, homogeneous base endpoint.")


if __name__ == "__main__":
    main()
