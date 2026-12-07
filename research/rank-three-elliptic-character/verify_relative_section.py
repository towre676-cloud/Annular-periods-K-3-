#!/usr/bin/env python3
"""Verify the incomplete-Legendre realization of the rank-three connection.

The identities below are in rational function fields. The signs of the
two square roots are specified at s > 4 in the accompanying proof.
Run with Python 3 and SymPy. No numerical recognition is used.
"""
import json
from pathlib import Path

import sympy as S


def check_zero(expression, label):
    entries = list(expression) if isinstance(expression, S.MatrixBase) else [expression]
    if any(S.cancel(entry) != 0 for entry in entries):
        raise AssertionError(label)


def verify_variation_form(s, mu, lam, forcing, f_e_sq, f_5_sq):
    """Recover both signed components of (77.6) from the Legendre Wronskian."""
    a, a_prime, c, c_prime = S.symbols("K Kprime Kc Kcprime")
    # a=K(mu), c=K(1-mu); the primes denote argument derivatives.
    # Differentiating c or c_prime in mu introduces one chain-rule minus sign.
    a_second = (a/4 - (1-2*mu)*a_prime)/(mu*(1-mu))
    c_second = (c/4 - (2*mu-1)*c_prime)/(mu*(1-mu))
    cross = a*c_prime+a_prime*c
    cross_derivative = a_prime*c_prime-a*c_second+a_second*c-a_prime*c_prime
    check_zero((1-2*mu)*cross + mu*(1-mu)*cross_derivative,
               "complementary Wronskian is constant after scaling")
    # Euler's transformation gives mu*K'(1-mu)=(pi/8)*2F1(1/2,1/2;2;1-mu).
    # At mu=0 Gauss' value and K(0)=pi/2 fix the Wronskian constant.
    gauss_value = S.gamma(2)*S.gamma(1)/S.gamma(S.Rational(3, 2))**2
    check_zero((S.pi/2)*(S.pi/8)*gauss_value - S.pi/4, "Wronskian constant")
    frame = S.Matrix([[a, S.I*c], [lam*a_prime, -S.I*lam*c_prime]])
    check_zero(frame.det() + S.I*lam*cross, "complementary column orientation")
    det_e = -S.I*S.pi/(4*s**2)
    check_zero(f_e_sq*(-S.I*lam)*S.pi/(4*lam*(1-lam))-det_e,
               "full elliptic frame determinant")
    b, d = forcing
    # The full inverse is fE*adj(frame)/det_e. Strip the common scalar
    # 4*s²*fE*f5/pi before testing both literal (77.6) components.
    bracket = S.Matrix([lam*c_prime*b+c*d, S.I*(-lam*a_prime*b+a*d)])
    check_zero(frame.adjugate()*forcing/det_e - (4*s**2/S.pi)*bracket,
               "signed inverse-frame numerator for both components")
    check_zero((4*s**2)**2*f_e_sq*f_5_sq -
               (32*s)**2/((s+12)*(s+4)**3), "positive prefactor in (77.6)")
    # Both candidate prefactors are positive for real s>4.


def verify_nontorsion(s, lam, x, y_squared):
    """Specialize at s=8 and check the duplication identity for the 2-adic proof."""
    check_zero(lam.subs(s, 8)-S.Rational(3, 5), "specialized modulus")
    check_zero(-5*x.subs(s, 8)-3, "specialized X(P)")
    check_zero((-5)**3*y_squared.subs(s, 8)-12**2, "specialized Y(P)^2")
    X, u = S.symbols("X u")
    cubic = X*(X+3)*(X+5)
    check_zero((-5)**3*u*(u-1)*(u-lam.subs(s, 8)) - cubic.subs(X, -5*u),
               "specialized twist equation")
    if S.discriminant(cubic, X) == 0:
        raise AssertionError("singular specialized twist")
    duplication = (X**2-15)**2/(4*cubic)
    check_zero(cubic.diff(X)**2/(4*cubic)-8-2*X - duplication,
               "specialized doubling law")
    check_zero(duplication.subs(X, 3)-S.Rational(1, 16), "x(2P)")
    # Put X=1/u with v2(u)>0. 4*x(2Q)/x(Q) is a quotient of
    # 2-adic units: both the numerator and denominator have constant term 1.
    unit_num = (1-15*u**2)**2
    unit_den = (1+3*u)*(1+5*u)
    check_zero(4*u*duplication.subs(X, 1/u)-unit_num/unit_den, "2-adic unit ratio")
    if (unit_num.subs(u, 0), unit_den.subs(u, 0)) != (1, 1):
        raise AssertionError("2-adic units")


def main():
    s, z, mu = S.symbols("s z mu")
    lam = (s - 4) * (s + 16) / (s * (s + 12))
    x = -3 * (s - 4) / (s + 12)
    y_squared = x * (x - 1) * (x - lam)
    check_zero(y_squared + 48 * (s - 4)**2 * (s + 4) / (s + 12)**3,
               "Legendre point")
    # H = integral from 0 to t of w dz, w = ((1-z²)(1-mu*z²))^(-1/2).
    # Keep logarithmic derivatives rational throughout.
    w_mu = z**2 / (2 * (1 - mu * z**2))
    w_z = z / (1 - z**2) + mu * z / (1 - mu * z**2)
    boundary = -z * (1 - z**2) / (4 * (1 - mu * z**2))
    pf = (mu * (1 - mu) * (w_mu.diff(mu) + w_mu**2)
          + (1 - 2 * mu) * w_mu - S.Rational(1, 4))
    check_zero(pf - boundary.diff(z) - boundary * w_z, "telescoping identity")

    # Read the actual source. Original inhomogeneity uses column index 5.
    source_path = Path(__file__).parent / "source" / "B11_polynomial_gauge.json"
    source = json.loads(source_path.read_text())
    b11 = S.Matrix([[S.sympify(value, locals={"s": s}) for value in row]
                    for row in source["B11"]])
    gauge = S.Matrix([[-s/4, 0], [s*(4-s)/128, 1/s]])
    ae = (gauge.diff(s) + gauge * b11.extract([9, 10], [9, 10])) * gauge.inv()
    forcing = gauge * b11.extract([9, 10], [5])
    b5 = b11[5, 5]

    # First-order homogeneous system for (K,mu*K_mu), with scalar fE.
    hyper = S.Matrix([[0, 1/mu], [1/(4*(1-mu)), 1/(1-mu)]])
    f_e_sq = (1-lam)/s**2
    f_5_sq = s/(s+4)**3
    check_zero(f_5_sq.diff(s) / (2*f_5_sq) - b5, "character solution")
    check_zero(ae - S.eye(2) * f_e_sq.diff(s)/(2*f_e_sq)
               - lam.diff(s)*hyper.subs(mu, lam), "Legendre homogeneous frame")
    verify_variation_form(s, mu, lam, forcing, f_e_sq, f_5_sq)

    # t=i/sqrt(-x), w(t)>0 and y=x/(t*w(t)) lies on +i*R_{>0}.
    # Thus J=i*sqrt(3)*fE/(f5*y) is positive on s>4.
    j = 2 * (s+4) * (s+12) / (s**2 * (s-4))
    check_zero(j**2 + 3*f_e_sq/(f_5_sq*y_squared), "section scalar")
    if j.subs(s, 8) <= 0:
        raise AssertionError("base branch sign")

    # In x=1/t², the moving endpoint gives w(t)t'=-x'/(2y).
    # The PF boundary term is -x(x-1)/(4(x-lambda)y).
    r1 = -j*x.diff(s)/2
    r2 = (lam*r1/(2*(x-lam))
          - j*lam.diff(s)*x*(x-1)/(4*(1-lam)*(x-lam)))
    relative_forcing = S.Matrix([r1, r2])
    check_zero(relative_forcing - S.Matrix([
        48*(s+4)/(s**2*(s-4)*(s+12)), 3*(s+8)/(s**2*(s+12))
    ]), "boundary forcing")

    rational_section = S.Matrix([0, (s-2)/16])
    check_zero(rational_section.diff(s) - (ae-b5*S.eye(2))*rational_section
               + relative_forcing/12 - forcing, "B11 relative section comparison")
    verify_nontorsion(s, lam, x, y_squared)
    print("PASS: Legendre point, Picard-Fuchs primitive, homogeneous frame, "
          "relative boundary forcing, and rank-11 source comparison.")
    print("PASS: complementary Wronskian, both signed (77.6) components, "
          "and infinite-order specialization by 2-adic duplication.")
    print("Lift: f5*(0,(s-2)/16) + (i*sqrt(3)/12)*fE*(H,lambda*partial_lambda H).")


if __name__ == "__main__":
    main()
