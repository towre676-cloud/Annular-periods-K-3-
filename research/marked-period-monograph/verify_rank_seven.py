#!/usr/bin/env python3
"""Verify a rational frame and exhaust all rational splittings of its four adjacent extensions."""
import argparse
import json
from functools import reduce
from math import gcd
from pathlib import Path

import sympy as S
from flint import fmpz_mat

HERE = Path(__file__).resolve().parent
s = S.symbols("s")


def canonical(matrix):
    return matrix.applyfunc(S.cancel)


def source_frame():
    """Rows act on the seven coordinates in their original relative order."""
    rows = S.eye(7)
    d = (s - 9)*(s - 1)
    v = S.Matrix([[0, 270*s**3 + 247*s**2 + 178*s - 159,
                   130*s**2 - 197*s - 197, -(2*s - 3)*(5*s + 3),
                   -50*s**2*(s + 1)*(2*s + 3), -50*(s + 1)*(2*s + 3),
                   200*s*(s + 1)]])/1120800
    a = (-2*(229*s**3 - 644*s**2 + 2353*s + 606)*rows[0, :]
         + 2*(229*s**2 - 563*s + 1746)*v)/d**2
    b = s*((229*s**2 + 396*s + 647)*rows[0, :] - (229*s + 477)*v)/d
    z = rows[2, :] + 3*(s + 1)*rows[1, :]/2
    w = rows[3, :] - 3*(5*s + 1)*rows[1, :]/2
    c = -(13*s - 3)*z/((s + 1)*(s + 9)) + w/(s + 1)
    e = 13*s*z - s*w
    return S.Matrix.vstack(a, b, c, e, s*rows[4, :],
                           rows[5, :] - (3*s + 1)*rows[1, :]/(s + 1) + s**2*rows[4, :],
                           s*rows[1, :]/(2*(s + 1)))


def pole_order(expr, place):
    denominator = S.Poly(S.denom(S.cancel(expr)), s)
    factor = S.Poly(s - place, s)
    order = 0
    while denominator.rem(factor).is_zero:
        denominator = denominator.exquo(factor)
        order += 1
    return order


def growth_degree(expr):
    if not expr:
        return -10000
    num, den = S.fraction(S.cancel(expr))
    return int(S.degree(num, s) - S.degree(den, s))


def rational_relations(source, target, forcings):
    """Solve H' + HA - BH = sum_i c_i C_i, including constants c_i.

    Laurent leading terms bound every pole and polynomial degree. Unknown entries
    are stored in row-major order. Each coefficient matrix below is over Z.
    """
    n, m = target.rows, source.rows
    size = n*m
    J = canonical(S.kronecker_product(target, S.eye(m))
                  - S.kronecker_product(S.eye(n), source.T))
    entries = list(J) + [x for block in forcings for x in block]
    common = S.lcm([S.denom(S.cancel(entry)) for entry in entries])
    places = S.ground_roots(common, s)
    assert len(places) == len(S.factor_list(common)[1])
    bounds = {}
    for place in places:
        assert all(pole_order(entry, place) <= 1 for entry in J)
        residue = J.applyfunc(lambda x: S.cancel((s - place)*x).subs(s, place))
        resonances = [-int(v) for v in residue.eigenvals() if v.is_integer]
        poles = [pole_order(x, place) - 1 for block in forcings for x in block]
        bounds[place] = max([0] + resonances + poles)
    denominator = S.sympify(S.prod((s - place)**k for place, k in bounds.items()))
    assert all(growth_degree(x) <= -1 for x in J)
    leading = J.applyfunc(lambda x: S.limit(s*x, s, S.oo))
    growth = max([0] + [int(v) for v in leading.eigenvals() if v.is_integer]
                 + [growth_degree(x) + 1 for block in forcings for x in block])
    degree = int(growth + S.degree(denominator, s))
    # Clear denominators after H = vector(polynomial entries)/denominator.
    multiplier = S.expand(common*denominator**2)
    derivative = S.cancel(multiplier/denominator)
    linear = canonical((-J - S.diff(denominator, s)/denominator*S.eye(size))*derivative)
    rhs = [block.applyfunc(lambda x: S.cancel(-x*multiplier)) for block in forcings]
    coefficients = [S.Poly(x, s) for x in list(linear) + [derivative] + [x for b in rhs for x in b]]
    scale = S.ilcm(1, 1, *[S.denom(x) for p in coefficients for x in p.all_coeffs()])
    row_degree = max([0] + [int(p.degree()) for p in coefficients if p]) + degree
    slots = size*(degree + 1)
    matrix = fmpz_mat(size*(row_degree + 1), slots + len(forcings))

    def add(row, col, power, value):
        matrix[row*(row_degree + 1) + power, col] += int(value)

    for row in range(size):
        for col in range(size):
            for (k,), value in S.Poly(scale*linear[row, col], s).terms():
                for power in range(degree + 1):
                    add(row, col*(degree + 1) + power, power + k, value)
        for (k,), value in S.Poly(scale*derivative, s).terms():
            for power in range(1, degree + 1):
                add(row, row*(degree + 1) + power, k + power - 1, power*value)
        for idx, block in enumerate(rhs):
            for (k,), value in S.Poly(scale*block[row], s).terms():
                add(row, slots + idx, k, value)
    kernel, nullity = matrix.nullspace()
    solutions = []
    for j in range(nullity):
        values = [int(kernel[i, j]) for i in range(kernel.nrows())]
        divisor = reduce(gcd, values)
        values = [x//divisor for x in values]
        H = S.Matrix(n, m, [S.factor(sum(values[i*(degree+1)+k]*s**k
                      for k in range(degree+1))/denominator) for i in range(size)])
        weights = values[slots:]
        assert canonical(H.diff(s) + H*source - target*H) == canonical(
            sum((c*b for c, b in zip(weights, forcings)), S.zeros(n, m)))
        solutions.append((weights, H))
    report = {"pole_bounds": {str(k): v for k, v in bounds.items()}, "growth": growth,
              "rows": matrix.nrows(), "columns": matrix.ncols(), "rank": matrix.ncols()-nullity,
              "solutions": [{"coefficients": w, "H": str(h)} for w, h in solutions]}
    return solutions, report


def check(path):
    B = S.Matrix(json.loads(path.read_text())["B11"])
    order = [0, 2, 3, 4, 6, 7, 8]
    assert B.extract(order, [1, 5, 9, 10]) == S.zeros(7, 4)
    G = source_frame()
    determinant = S.factor(G.det(method="domain-ge"))
    assert determinant == -2000*s**5/((s-9)**2*(s-1)**2*(s+1)*(s+9))
    D = canonical(canonical(G.diff(s) + G*B.extract(order, order))*G.inv(method="DM"))
    assert canonical(G.diff(s) + G*B.extract(order, order) - D*G) == S.zeros(7)
    plus = S.Matrix([[0, 1/(s*(s-1)*(s-9))], [3-s, 0]])
    minus = S.Matrix([[0, 1/(s*(s+1)*(s+9))], [-3-s, 0]])
    assert canonical(D[:2, :2]-plus) == canonical(D[2:4, 2:4]-minus) == S.zeros(2)
    assert D[:2, 2:] == S.zeros(2, 5) and D[2:4, 4:] == S.zeros(2, 3)
    assert D[4:, 4:] == S.diag(-1/(2*s), -1/(2*s), 0)
    F = S.diag(1, 1/((s-1)*(s-9)), 1, 1/((s+1)*(s+9)), 1, 1, 1)
    A = canonical((F.diff(s) + F*D)*F.inv())
    P, M = A[:2, :2], A[2:4, 2:4]
    reports = {}
    bridge, reports["plus_to_minus"] = rational_relations(P, M, [A[2:4, :2]])
    eta, reports["minus_to_eta_pair"] = rational_relations(M, A[4:5, 4:5], [A[i:i+1, 2:4] for i in (4, 5)])
    trivial, reports["minus_to_trivial"] = rational_relations(M, S.zeros(1), [A[6:7, 2:4]])
    assert not bridge and not eta and len(trivial) == 1
    weights, H = trivial[0]
    H = H/weights[0]
    assert H == S.Matrix([[0, (s+9)/60]])
    final, reports["plus_to_trivial_after_shear"] = rational_relations(P, S.zeros(1), [canonical(A[6:7, :2] - H*A[2:4, :2])])
    assert not final
    return {"source_indices": order, "determinant": str(determinant), "split_tests": reports,
            "unipotent_dimension": 14, "connected_dimension": 20,
            "commutator_dimension_of_radical": 4, "center_dimension_of_radical": 6}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path, nargs="?", default=HERE.parent/"rank-three-elliptic-character/source/B11_polynomial_gauge.json")
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError("Run with Python assertions enabled")
    print(json.dumps(check(args.source), indent=2))
