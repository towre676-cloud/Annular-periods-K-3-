#!/usr/bin/env python3
"""Construct the characteristic-p Abel primitive by exact polynomial arithmetic."""
import argparse
import json
from math import comb
from pathlib import Path

import sympy as sp


def at_prime(p):
    if not (sp.isprime(p) and p>2):
        raise ValueError("odd prime required")
    x,m=sp.symbols("x m")
    def poly(expr):
        return sp.Poly(expr,x,m,modulus=p)
    one=poly(1);X=poly(x);M=poly(m)
    inv2=pow(2,-1,p)
    inv4=pow(4,-1,p)
    def pf(V):
        return M*(one-M)*V.diff(m).diff(m)+(one-2*M)*V.diff(m)-inv4*V
    h=(p-1)//2
    f=X*(X-one)*(X-M)
    f_h=f**h
    gf=inv2*X**(h+1)*(X-one)**(h+1)*(X-M)**(h-1)
    def coeff_x(pol,degree):
        return poly(sum(c*m**j for (i,j),c in pol.terms() if i==degree))
    H=coeff_x(f_h,p-1)
    expected_H=poly((-1)**h*sum(comb(h,j)**2*m**j for j in range(h+1)))
    if H!=expected_H or not pf(H).is_zero:
        raise ArithmeticError("Hasse solution")
    U=poly(sum(c*pow(i+1,-1,p)*x**(i+1)*m**j
               for (i,j),c in f_h.terms() if i!=p-1))
    rhs=coeff_x(gf,p)
    if not (pf(U)-gf+X**p*rhs).is_zero:
        raise ArithmeticError("x^p integration obstruction")
    # L(m^j) = j² m^(j−1) − (j+1/2)² m^j.
    residual=rhs
    V=poly(0)
    for j in reversed(range(h)):
        c=int(residual.coeff_monomial(m**j))
        diagonal=-((j+inv2)**2)
        update=c*pow(diagonal,-1,p)*M**j
        V+=update
        residual-=pf(update)
    regular=U+X**p*V
    if not (pf(regular)-gf).is_zero or not residual.is_zero:
        raise ArithmeticError("homogeneous variable identity")
    # d_x(x^p log x)=x^(p−1).
    if not (regular.diff(x)+X**(p-1)*H-f_h).is_zero:
        raise ArithmeticError("relative differential identity")
    return {"prime":p,"degree_H":H.degree(m),"degree_V":V.degree(m),
            "V_coeff_low_to_high":[int(V.coeff_monomial(m**i))%p for i in range(h)],
            "all_polynomial_identities":True}


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--output",type=Path)
    args=ap.parse_args()
    rows=[at_prime(p) for p in (3,5,7,11,13,17,19,23,29,31,37,41,43,47)]
    data={"method":"constructive proof, with exact example polynomials over the indicated prime fields",
          "rows":rows}
    out=json.dumps(data,indent=2)+"\n"
    if args.output:
        args.output.write_text(out)
    else:
        print(out,end="")


if __name__=="__main__":
    main()
