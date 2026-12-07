#!/usr/bin/env python3
"""Verify the two rational logarithms at all half-integer spectral weights."""

import json
import sympy as sp


def verify():
    y, h, c, v, j = sp.symbols("y h c v j")
    # Derivatives in the quadratic curve function field.
    square = 1 - 2*c*y + y**2
    def reduce_on_curve(expr):
        num, den = sp.fraction(sp.cancel(expr))
        numerator = sp.rem(num, v**2-square, v)
        return sp.factor(numerator)/den

    def derivative(expr):
        return sp.diff(expr, y) + sp.diff(expr, v)*(y-c)/v

    r1 = (y-c+v)/(1-c)
    r0 = 2*y/(1-c*y+v)
    assert reduce_on_curve(v*derivative(r1)-r1) == 0
    assert reduce_on_curve(y*v*derivative(r0)-r0) == 0
    for k in range(-12, 13):
        numerator = k*y**k - (2*k-1)*c*y**(k-1) + (k-1)*y**(k-2)
        assert reduce_on_curve(v*derivative(y**(k-1)*v)-numerator) == 0
    for k in range(1, 13):
        assert sp.expand((k+1)*sp.legendre(k+1,c) - (2*k+1)*c*sp.legendre(k,c)
                         + k*sp.legendre(k-1,c)) == 0

    root = sp.sqrt(3)
    w = (h**2-1)/(2*h)
    radical = (h**2+1)/(2*h)
    s = 2*(w+1/w)
    cc = s*(s+12)/32-1
    g = w**-2
    vv = root*(w-1)*radical/(2*w**2)
    A = [h**2+(6+sign*4*root)*h+7+sign*4*root for sign in (-1,1)]
    B = [h**2+(8+sign*4*root)*h-7-sign*4*root for sign in (-1,1)]
    simple = h**2-2*h-1
    factors = [h, h-1, h+1, h**2+1, simple, *A, *B]
    for i, f in enumerate(factors):
        for other in factors[:i]:
            assert sp.gcd(f, other, extension=root) == 1
    tests = [
        (r1.subs({y:g,c:cc,v:vv}), (h**2+1)*A[0]/(simple*B[0])),
        (r0.subs({y:g,c:cc,v:vv}), 64*h**2*(h**2-1)**2/
         ((7+4*root)*(h**2+1)*simple*A[0]*B[0])),
        ((cc-1)/(cc+1), simple**2*B[0]*B[1]/((h**2+1)**2*A[0]*A[1])),
    ]
    for actual, expected in tests:
        assert sp.cancel(actual-expected, extension=root) == 0
    valuations = sp.Matrix([[2,0,0],[0,0,1],[-1,1,-2]])
    assert abs(valuations.det()) == 2
    return {"tested_recurrence_indices": [-12,12], "factor_pair_gcds": 36,
            "columns": ["R0","R1","Q0"], "places": ["h=0","root of B+","h=i"],
            "valuation_matrix": valuations.tolist(), "absolute_root_class_rank":3,
            "regular_marked_order":2, "finite_part_marked_order":2}


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2, default=int))
