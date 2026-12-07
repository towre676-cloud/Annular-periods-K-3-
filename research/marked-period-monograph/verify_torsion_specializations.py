#!/usr/bin/env python3
"""Exact-order divisors and a real-root count verified by Sturm's theorem.

Uses univariate arithmetic over the integers and rationals in python-flint.
"""
import argparse
import json
import math
from pathlib import Path

from flint import fmpz_poly, fmpq_poly


def positive_leading_primitive(f):
    f = f // f.content()
    return f if f.leading_coefficient() > 0 else -f


def evaluate_division_polynomials(limit):
    s = fmpz_poly([0, 1])
    a = s*(s+12)
    b = a-64
    x = -3*s*(s-4)
    y2 = x*(x-a)*(x-b)
    b2, b4, b8 = -4*(a+b), 2*a*b, -(a*b)**2
    unit = fmpz_poly([1])
    f = {1:unit, 2:unit}
    f[3] = 3*x**4+b2*x**3+3*b4*x*x+b8
    f[4] = 2*x**6+b2*x**5+5*b4*x**4+10*b8*x*x+b2*b8*x+b4*b8
    for n in range(5, limit+1):
        k = n//2
        if n%2:
            left = f[k+2]*f[k]**3
            right = f[k-1]*f[k+1]**3
            if k%2:
                right = 16*y2*y2*right
            else:
                left = 16*y2*y2*left
            f[n] = left-right
        else:
            f[n] = f[k]*(f[k+2]*f[k-1]**2-f[k-2]*f[k+1]**2)
    return s,f


def jordan_two(n):
    return sum(math.gcd(math.gcd(a,b),n)==1 for a in range(n) for b in range(n))


def positive_roots_above_four(f):
    # Sturm sign at +infinity depends only on the leading coefficient.
    sturm = [fmpq_poly(f), fmpq_poly(f.derivative())]
    while True:
        r = -(sturm[-2] % sturm[-1])
        if not r:
            break
        sturm.append(r)
    def variations(values):
        signs = [v>0 for v in values if v]
        return sum(a != b for a,b in zip(signs,signs[1:]))
    return (variations([h(4) for h in sturm])
            - variations([h.leading_coefficient() for h in sturm]))


def run(limit):
    s,f = evaluate_division_polynomials(limit)
    exact, result = {}, []
    for n in range(2, limit+1):
        numerator = positive_leading_primitive(f[n])
        if not n%2:
            numerator *= s+4
        for root in (0,4,-12,-16):
            while not numerator(root):
                numerator = numerator//(s-root)
        for m in range(2,n):
            if not n%m:
                numerator, remainder = divmod(numerator, exact[m])
                assert not remainder
        exact[n] = numerator = positive_leading_primitive(numerator)
        degree = int(numerator.degree())
        squarefree = numerator.gcd(numerator.derivative()).degree() == 0
        assert degree == (1 if n==2 else 11 if n==6 else jordan_two(n)//2)
        ks = [k for k in range(1,n) if 6*k>n and 2*k<n and math.gcd(k,n)==1]
        # The theorem treats all orders. Sturm independently counts the first twelve.
        physical = positive_roots_above_four(numerator) if n<=12 else None
        if physical is not None:
            assert physical == len(ks)
        assert squarefree
        row = {
            "order":n, "degree":degree, "squarefree":squarefree,
            "physical_numerators":ks, "physical_count_by_exact_Sturm":physical,
        }
        if n <= 8:
            row["primitive_polynomial_in_s_low_to_high"] = [str(c) for c in numerator]
        # Input degrees at most four require only divisors of 2,4,...,18.
        if any(not exponent % n for exponent in range(2,19,2)):
            content, factors = numerator.factor()
            assert content == 1 and all(e==1 for _,e in factors)
            rebuilt = fmpz_poly([1])
            for h,e in factors:
                rebuilt *= h**e
            assert rebuilt == numerator
            row["irreducible_factor_degrees_over_Q"] = sorted(int(h.degree()) for h,_ in factors)
            row["factors_degree_at_most_four_low_to_high"] = [
                [str(c) for c in h] for h,_ in factors if h.degree() <= 4
            ]
        result.append(row)
    return result


if __name__ == "__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--limit",type=int,default=20)
    parser.add_argument("--output",type=Path)
    args=parser.parse_args()
    assert args.limit>=2
    body=json.dumps(run(args.limit),indent=2)+"\n"
    if args.output:
        args.output.write_text(body, encoding="utf-8")
    print(body,end="")
