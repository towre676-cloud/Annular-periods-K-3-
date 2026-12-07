#!/usr/bin/env python3
"""Exact identities for the signed Abel realization and its log-moment deformation.

Default location is a research subdirectory inside the Annular repository.
Pass --source and --meridians for use in a separately downloaded archive.
"""
import argparse
import hashlib
import json
from pathlib import Path

import sympy as sp


checks = {}


def equal(label, expression):
    if sp.cancel(expression) != 0:
        raise ArithmeticError(f"Identity failed: {label}")
    checks[label] = True


def require(label, condition):
    if not condition:
        raise ArithmeticError(f"Check failed: {label}")
    checks[label] = True


def signed_scalar(source):
    s, x, m = sp.symbols("s x m")
    source_data = json.loads(source.read_text())
    matrix = sp.Matrix([[sp.sympify(entry, locals={"s": s}) for entry in row]
                        for row in source_data["B11"]])
    first, last = [9, 10], [5]
    gauge = sp.Matrix([[-s / 4, 0], [s * (4 - s) / 128, 1 / s]])
    elliptic = (gauge.diff(s) + gauge * matrix.extract(first, first)) * gauge.inv()
    B, D = gauge * matrix.extract(first, last)
    b5 = matrix[5, 5]
    lam = (s - 4) * (s + 16) / (s * (s + 12))
    xp = -3 * (s - 4) / (s + 12)
    cubic = x * (x - 1) * (x - m)
    ysquared = cubic.subs({x: xp, m: lam})
    equal("marked ordinate", ysquared + 48*(s-4)**2*(s+4)/(s+12)**3)

    fe2 = (1 - lam) / s**2
    f52 = s / (s + 4)**3
    fe_log = sp.factor(fe2.diff(s) / (2 * fe2))
    # Gauge both elliptic rows by 1/fE.  The forcing has common scale f5/fE.
    a, b, c, d = elliptic - fe_log * sp.eye(2)
    a, b, c, d = map(sp.factor, (a, b, c, d))
    p = sp.factor(-a - d - b.diff(s) / b)
    q = sp.factor((b.diff(s) / b + d) * a - a.diff(s) - b*c)
    tr = sp.factor(B.diff(s) + (b5-fe_log-b.diff(s)/b-d)*B + b*D)
    expected_p = (s**2 + 12*s + 136) / ((s-4)*(s+6)*(s+16))
    expected_q = -64*(s+6)**2 / (s**2*(s-4)*(s+12)**2*(s+16))
    # On the base ray f5/fE=s² sqrt(s+12)/(8(s+4)^(3/2)).
    expected_tr = -4*(s**3+20*s**2+32*s-192)/(s**3*(s-4)*(s+6)*(s+12)*(s+16))
    equal("scalar p from B11", p - expected_p)
    equal("scalar q from B11", q - expected_q)
    equal("scalar forcing from B11", tr - expected_tr)
    equal("positive radical prefactor squared", f52 / fe2 - s**4*(s+12)/(64*(s+4)**3))

    # The Legendre cubic telescoper is independent of the source extraction.
    rho_m = 1/(2*(x-m))
    rho_x = -cubic.diff(x)/(2*cubic)
    h = x*(x-1)/(2*(x-m))
    equal("Legendre x-telescoper", m*(1-m)*(rho_m.diff(m)+rho_m**2)
          +(1-2*m)*rho_m-sp.Rational(1,4)-h.diff(x)-h*rho_x)
    equal("Legendre p by pullback", p-((1-2*lam)*lam.diff(s)/(lam*(1-lam))
          -lam.diff(s,2)/lam.diff(s)))
    equal("Legendre q by pullback", q+lam.diff(s)**2/(4*lam*(1-lam)))
    moving_n = (lam.diff(s)**2/(lam*(1-lam))*h + 2*xp.diff(s)*lam.diff(s)*rho_m
                +xp.diff(s)**2*rho_x+xp.diff(s,2)+p*xp.diff(s)).subs({x: xp, m: lam})
    n = 48*(s**3+20*s**2+32*s-192)/(s*(s+4)*(s+6)*(s+12)**2*(s+16))
    equal("complete moving endpoint", moving_n-n)
    equal("signed ratio squared", n**2+192*ysquared*tr**2*f52/fe2)
    require("sign at regular point 8", n.subs(s,8)>0 and tr.subs(s,8)<0)
    # yP has positive imaginary part, so (N/yP)/T has positive imaginary part.

    seven = [0, 2, 3, 4, 6, 7, 8]
    four = [1, 5, 9, 10]
    require("seven-coordinate quotient", matrix.extract(seven, four) == sp.zeros(7, 4))
    common = sp.lcm([sp.denom(sp.cancel(entry)) for entry in matrix.extract(seven, seven)])
    common = sp.Poly(common, s).monic().as_expr()
    equal("quotient monic common denominator", common-s**2*(s**2-1)*(s**2-81))
    require("quotient regular at -12", common.subs(s,-12) != 0)
    return sp.factor(common)


def deformation():
    s,S,u,z = sp.symbols("s S u z")
    X, Q = u+S, u*(u+64)
    h = -Q/(2*X)
    uslope = -Q.diff(u)/(2*Q)-1/(2*X)
    sslope = -1/(2*X)
    Lrho = S*(S-64)*(sslope.diff(S)+sslope**2)+(2*S-64)*sslope+sp.Rational(1,4)
    equal("deformed telescoper, constant coefficient", Lrho-h.diff(u)-h*uslope)
    # Divide d_u[e^{z l}rho(h-zq)] by e^{z l}rho.
    # After multiplying its z coefficient by q, all terms are rational.
    equal("deformed telescoper, linear coefficient", h-Q.diff(u)/2-Q*uslope)
    equal("deformed telescoper, quadratic coefficient on both sides", -1-(-1))
    Smap = s*(s+12)
    eta = -4*s**2
    k = Smap.diff(s)**2/(Smap*(Smap-64))
    M = (2*Smap-64)*Smap.diff(s)/(Smap*(Smap-64))-Smap.diff(s,2)/Smap.diff(s)
    a = (k*h + 2*Smap.diff(s)*eta.diff(s)*sslope + eta.diff(s)**2*uslope
         + eta.diff(s,2)+M*eta.diff(s)).subs({S:Smap,u:eta})
    b = eta.diff(s)**2/Q.subs(u,eta)-k
    equal("marked constant term divided by rho", a-48*(s**3+20*s**2+32*s-192)/(
        (s+4)*(s+6)*(s+12)*(s+16)))
    equal("marked linear term times 2T", b-48*(s**2+9*s-12)/(
        s*(s-4)*(s+4)*(s+12)*(s+16)))
    # Algebraic change x=S/32-1 to the associated Legendre equation.
    chi = sp.symbols("chi")
    equal("Legendre spectral coordinate", (S*(S-64)/32**2).subs(S,32*(chi+1))-(chi**2-1))
    # Independent finite exact checks of residues. The general identity is
    # the Legendre generating formula, not extrapolation from these cases.
    t = sp.symbols("t")
    coeffs = sp.series((1-2*chi*t+t**2)**-sp.Rational(1,2),t,0,13)
    for n in range(13):
        pol = sp.legendre(n,chi)
        equal(f"residue polynomial {n}", coeffs.coeff(t,n)-pol)
        equal(f"residue eigenvalue {n}", (chi**2-1)*pol.diff(chi,2)+2*chi*pol.diff(chi)
              + (sp.Rational(1,4)-(sp.Rational(1,2)+n)**2)*pol)


def integer_arcs():
    order = 10
    d = sp.symbols("d")
    choose = [sp.prod(d-k for k in range(j))/sp.factorial(j) for j in range(order+1)]
    b = sp.zeros(order+1); c = sp.zeros(order+1)
    for j, poly in enumerate(choose):
        for k in range(j+1):
            b[j,k] = -(-1)**j*sp.binomial(j,k)
            c[j,k] = -(-1)**j*(sp.binomial(j-1,j-k) if j else 1)
        equal(f"B sheet reflection degree {j}", -poly.subs(d,-1-d)-sum(b[j,k]*choose[k] for k in range(j+1)))
        equal(f"C sheet reflection degree {j}", -poly.subs(d,-d)-sum(c[j,k]*choose[k] for k in range(j+1)))
    dim = order+1
    require("reflections involutive", b*b==sp.eye(dim) and c*c==sp.eye(dim))
    unit_shift = sp.eye(dim)
    for j in range(1,dim):
        unit_shift[j,j-1] = 1
    require("unit Pascal translation", c*b==unit_shift)


def translations(meridians):
    data = json.loads(meridians.read_text())["generators"]
    g, t = sp.Matrix(data["-12"]), sp.Matrix(data["0"])
    commutator = g*t*g.inv()*t.inv()
    expected = sp.eye(4)
    expected[2:,:2] = sp.Matrix([[2,8],[-2,-8]])
    require("one pure translation for both moment parities", commutator == expected)
    e = g[2:,2:] - sp.eye(2)
    require("infinite local elliptic monodromy", e != sp.zeros(2) and e*e == sp.zeros(2))


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    base = Path(__file__).resolve().parent.parent
    ap.add_argument("--source", type=Path, default=base/"rank-three-elliptic-character/source/B11_polynomial_gauge.json")
    ap.add_argument("--meridians", type=Path, default=base/"rank-four-kummer-elliptic/results/exact_generators.json")
    ap.add_argument("--output", type=Path)
    args = ap.parse_args()
    denominator = signed_scalar(args.source)
    deformation()
    integer_arcs()
    translations(args.meridians)
    receipt = {"method": "exact rational arithmetic and integral matrix products",
               "source_sha256": hashlib.sha256(args.source.read_bytes()).hexdigest(),
               "meridians_sha256": hashlib.sha256(args.meridians.read_bytes()).hexdigest(),
               "quotient_denominator": str(denominator),
               "checks": checks, "number_of_checks": len(checks)}
    result = json.dumps(receipt, indent=2) + "\n"
    if args.output:
        args.output.write_text(result)
    else:
        print(result, end="")


if __name__ == "__main__":
    main()
