#!/usr/bin/env python3
"""Derive the order-eleven operator of source component 9 by fraction-free elimination."""
import argparse
import json
from functools import reduce
from math import prod
from pathlib import Path

import sympy as S
from flint import fmpz_poly as Poly


def poly(expr, s):
    return Poly([int(c) for c in reversed(S.Poly(expr, s).all_coeffs())])


def coefficients(q):
    return [int(c) for c in q.coeffs()]


def factor_data(q):
    content, factors = q.factor()
    return [int(content), [[coefficients(p), e] for p, e in factors]]


def exact_div(a, b):
    q, remainder = divmod(a, b)
    assert not remainder
    return q


def content(polys):
    return reduce(lambda a, b: a.gcd(b), polys)


def check(path):
    B = S.Matrix(json.loads(path.read_text())["B11"])
    s = S.symbols("s")
    common = S.lcm([S.denom(x) for x in B])
    common *= S.ilcm(*[S.denom(c) for x in B for c in S.Poly(S.cancel(common*x), s).all_coeffs()])
    A = [[poly(S.cancel(common*B[i, j]), s) for j in range(11)] for i in range(11)]
    d = poly(common, s)
    n = [Poly([int(j == 9)]) for j in range(11)]
    b = Poly([1])
    rows, denominators = [n], [b]
    for order in range(11):
        developed = [(n[j].derivative()*b - n[j]*b.derivative())*d
                     + b*sum((n[i]*A[i][j] for i in range(11)), Poly([])) for j in range(11)]
        raw_denom = b*b*d
        common_factor = content([raw_denom]+developed)
        n = [exact_div(p, common_factor) for p in developed]
        b = exact_div(raw_denom, common_factor)
        rows.append(n)
        denominators.append(b)
    # Bareiss reduction of the transposed numerator rows. Keep the last column.
    M = [list(col) for col in zip(*rows)]
    previous = Poly([1])
    sign = 1
    for k in range(11):
        pivot_row = next(i for i in range(k, 11) if M[i][k])
        if pivot_row != k:
            M[k], M[pivot_row] = M[pivot_row], M[k]
            sign *= -1
        pivot = M[k][k]
        for i in range(k+1, 11):
            for j in range(k+1, 12):
                M[i][j] = exact_div(M[i][j]*pivot - M[i][k]*M[k][j], previous)
            M[i][k] = Poly([])
        previous = pivot
    numerator = sign*M[-1][-2]
    assert numerator
    denominator = prod(denominators[:11], start=Poly([1]))
    g = numerator.gcd(denominator)
    numerator, denominator = exact_div(numerator, g), exact_div(denominator, g)
    solution = [Poly([]) for _ in range(11)] + [M[-1][-2]]
    for k in range(10, -1, -1):
        solution[k] = exact_div(-sum((M[k][j]*solution[j] for j in range(k+1, 12)), Poly([])), M[k][k])
    assert all(not sum((row[k]*v for row, v in zip(rows, solution)), Poly([])) for k in range(11))
    equation = [u*v for u, v in zip(solution, denominators)]
    primitive = content(equation)
    equation = [exact_div(v, primitive) for v in equation]
    if equation[-1].leading_coefficient() < 0:
        equation = [-p for p in equation]
    nums = factor_data(numerator)
    denoms = factor_data(denominator)
    lead = factor_data(equation[-1])
    apparent = [f for f, e in lead[1] if len(f)>2]
    assert len(apparent) == 1 and len(apparent[0]) == 89
    assert any(f == apparent[0] and e == 1 for f, e in nums[1])
    assert [v.degree() for v in equation] == [94,95,98,99,100,101,102,103,104,105,106,107]
    return {"state_index": 9, "coefficient_order": "ascending derivative order, ascending powers of s",
            "coefficients": [coefficients(p) for p in equation], "cyclic_wronskian_numerator_factorization": nums,
            "cyclic_wronskian_denominator_factorization": denoms, "leading_factorization": lead}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    root = Path(__file__).resolve().parent
    parser.add_argument("source", type=Path, nargs="?", default=root.parent/"rank-three-elliptic-character/source/B11_polynomial_gauge.json")
    if not __debug__:
        raise RuntimeError("Run with Python assertions enabled")
    print(json.dumps(check(parser.parse_args().source), indent=2))
