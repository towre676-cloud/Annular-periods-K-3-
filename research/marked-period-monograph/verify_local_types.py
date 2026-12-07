#!/usr/bin/env python3
"""Compute the indicial polynomials, all local logarithm filtrations and two parabolic dimensions."""
import argparse
import json
from fractions import Fraction
from math import factorial, lcm, prod
from pathlib import Path

from flint import fmpz_mat, fmpz_poly as Poly

X = Poly([0, 1])


def falling_derivative(r, order, cutoff, orientation):
    """Coefficients of the polynomial (orientation*(r + D))_order in D=d/dlog."""
    values = [Fraction(1)]
    for k in range(order):
        nxt = [Fraction(0)]*(min(len(values), cutoff)+1)
        for i, x in enumerate(values):
            nxt[i] += x*(orientation*r-k)
            if i+1 <= cutoff:
                nxt[i+1] += orientation*x
        values = nxt
    return values


def analyze(polynomials, place):
    infinity = place == "infinity"
    shifted = polynomials if infinity else [p(X+place) for p in polynomials]
    orders = [i-p.degree() if infinity else next(k for k in range(p.degree()+1) if p[k])-i for i, p in enumerate(shifted)]
    base = min(orders)
    assert orders[-1] == base  # Fuchs criterion in either local coordinate.
    def term(j, delay):
        k = j-base-delay if infinity else base+delay+j
        return int(shifted[j][k]) if 0 <= k <= shifted[j].degree() else 0
    def operator_coeffs(r, delay, degree):
        values = [Fraction(0)]*(degree+1)
        for j in range(12):
            coeff = term(j, delay)
            if coeff:
                for k, x in enumerate(falling_derivative(r, j, degree, -1 if infinity else 1)):
                    values[k] += coeff*x
        return values
    indicial = sum((term(j, 0)*prod(((-X if infinity else X)-k) for k in range(j))
                    for j in range(12)), Poly([]))
    _, factors = indicial.factor()
    assert all(p.degree() == 1 for p, m in factors)
    roots = {Fraction(-int(p[0]), int(p[1])): m for p, m in factors}
    assert sum(roots.values()) == 11
    result = {}
    for residue in sorted({r % 1 for r in roots}):
        exponents = sorted(r for r in roots if r % 1 == residue)
        first = min(exponents)
        length = int(max(exponents)-first)+1
        total = sum(roots[r] for r in exponents)
        dimensions = [0]
        for maxlog in range(total):
            width = maxlog+1
            system = fmpz_mat(length*width, length*width)
            for n in range(length):
                entries = []
                for u in range(n+1):
                    values = operator_coeffs(first+u, n-u, maxlog)
                    for k, value in enumerate(values):
                        if value:
                            for h in range(k, width):
                                entries.append((n*width+h-k, u*width+h,
                                                value*(factorial(h)//factorial(h-k))))
                common = lcm(1, *[q.denominator for i, j, q in entries])
                for i, j, q in entries:
                    system[i, j] += int(common*q)
            dimensions.append(system.ncols()-system.rank())
            if dimensions[-1] == total:
                break
        assert dimensions[-1] == total
        counts = [v-u for u, v in zip(dimensions, dimensions[1:])]
        blocks = [sum(v > k for v in counts) for k in range(counts[0])]
        assert sum(blocks) == total
        result[str(residue)] = {"exponents": [str(r) for r in exponents for _ in range(roots[r])],
                                "log_kernel_dimensions": dimensions[1:], "jordan_blocks": blocks}
    return result


def block_centralizer(blocks):
    return sum(min(i, j) for i in blocks for j in blocks)


def check(path):
    data = json.loads(path.read_text())
    ps = [Poly(p) for p in data["coefficients"]]
    types = {str(a): analyze(ps, a) for a in (0, 1, -1, 9, -9, 4, -4, -12, -16, "infinity")}
    assert set(types) == {"0", "1", "-1", "9", "-9", "4", "-4", "-12", "-16", "infinity"}
    natural, adjoint = 0, 0
    cover_natural, cover_adjoint = 0, 0
    for place, info in types.items():
        families = [v["jordan_blocks"] for v in info.values()]
        natural += len(info["0"]["jordan_blocks"])
        adjoint += sum(map(block_centralizer, families))
        degree = 4 if place in {"0", "4", "-4", "infinity"} else 8
        union = [j for row in families for j in row]
        cover_natural += degree*(11-len(union))
        cover_adjoint += degree*(121-block_centralizer(union))
    exponent_sum = sum(Fraction(r) for d in types.values() for e in d.values() for r in e["exponents"])
    apparent_sum = sum(range(10))+11
    assert exponent_sum + 88*apparent_sum == (10+88-2)*55
    report = {"local_types": types, "parabolic_natural": 8*11-natural,
              "parabolic_endomorphism": 2+8*121-adjoint, "minimal_sign_cover_natural": cover_natural,
              "minimal_sign_cover_endomorphism": cover_adjoint+2,
              "sum_actual_exponents": str(exponent_sum), "apparent_count": 88}
    assert (report["parabolic_natural"], report["parabolic_endomorphism"], cover_natural) == (1,112,84)
    return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path, nargs="?", default=Path(__file__).resolve().parent/"certificates/scalar_operator.json")
    if not __debug__:
        raise RuntimeError("Run with Python assertions enabled")
    print(json.dumps(check(parser.parse_args().source), indent=2))
