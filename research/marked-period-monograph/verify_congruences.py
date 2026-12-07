#!/usr/bin/env python3
"""Level, membership, finite reductions and the exact index of each marked integral group."""
import argparse
import json
from collections import deque
from math import gcd, lcm, prod
from pathlib import Path

from sympy import Matrix, Rational, ZZ, diag, eye, symbols, zeros
from sympy.matrices.normalforms import hermite_normal_form, smith_normal_form

HERE = Path(__file__).resolve().parent
D = Matrix([[4, 0, 0, 2], [0, 8, 0, 0], [0, 0, 4, 2], [0, 0, 0, 8]])
ELL_SHEAR = Matrix([[-1, -2], [Rational(1, 2), 0]])
P = Matrix([[1, 1], [0, -1]])


def relative_index(m):
    return 12288*m**3


def residue_order(generators, modulus):
    """Exhaust the entire finite subgroup; each edge is right multiplication."""
    unit = tuple(int(x) % modulus for x in eye(4))
    edges = [[[(k, int(g[k, j])) for k in range(4) if g[k, j] % modulus]
              for j in range(4)] for g in generators]
    seen = {unit}
    work = deque([unit])
    while work:
        element = work.popleft()
        for edge in edges:
            value = tuple(sum(element[4*i+k]*v for k, v in column) % modulus
                          for i in range(4) for column in edge)
            if value not in seen:
                seen.add(value)
                work.append(value)
    return len(seen)


def member(M, m, a, z, t):
    T = diag(m, 1)
    K, E, X = M[:2, :2], M[2:, 2:], M[2:, :2]
    if M[:2, 2:] != zeros(2) or E.det() != 1:
        return False
    if K[0, 1] or K[0, 0] not in (-1, 1) or K[1, 1] not in (-1, 1) or K[1, 0] % m:
        return False
    if any(x % 2 for x in E - eye(2)):
        return False
    Z = P.inv()*E*P
    if (Z[0, 0]-1) % 4 or (Z[1, 1]-1) % 4:
        return False
    j = int(K[1, 1] == -1)
    i = int(K[0, 0] != K[1, 1])
    n = int(K[1, 0]/(m*K[0, 0]))
    xzero = (t**n*a**i*z**j)[2:, :2] + (eye(2)-E)*ELL_SHEAR
    discrepancy = (X*T.inv()-xzero)
    return all(v.is_Integer for v in D.inv()*Matrix(list(discrepancy)))


def check(path):
    data = json.loads(path.read_text())
    meridians = {k: Matrix(v) for k, v in data["generators"].items()}
    f = meridians["-12"]
    e = f*meridians["-16"]*f.inv()
    a = meridians["4"]*e.inv()
    z = meridians["0"]*f.inv()
    t = z*a*meridians["-4"]
    for g in (e, f):
        assert g[2:, :2] == (eye(2) - g[2:, 2:])*ELL_SHEAR
    n = symbols("n", integer=True)
    un = t - eye(4)
    assert un**3 == zeros(4)
    lifted = eye(4) + n*un + n*(n-1)*un**2/2
    assert (lifted[2:, :2] - Matrix([[4*n**2+6*n, 8*n], [-4*n, 0]])).applyfunc(lambda x: x.expand()) == zeros(2)
    # An independent replay of the old kernel via the diagonal presentation.
    comm = lambda g, h: g*h*g.inv()*h.inv()
    rels = [a*a, z*z, comm(a, z), comm(t, z), a*t*a.inv()*t]
    rels.extend(comm(g, h) for g in (e, f) for h in (a, z, t))
    assert hermite_normal_form(Matrix.hstack(*[Matrix(list(r[2:, :2])) for r in rels])) == D
    records = []
    for m in (1, 2, 3, 4, 5, 6, 8, 15, 16, 21):
        T = diag(m, 1, 1, 1)
        L = diag(m, 1, m, 1)*D
        N = lcm(4*m, 16)
        assert relative_index(m) == abs(L.det())*12*m
        assert all(x.is_Integer for x in N*L.inv())
        for g in meridians.values():
            assert member(T.inv()*g*T, m, a, z, t)
        for j in range(4):
            E = eye(4)
            E[2+j//2, j%2] = N
            assert member(E, m, a, z, t)
        for g in (eye(4),):
            for row, col in ((1, 0), (2, 3), (3, 2)):
                h = g.copy()
                h[row, col] += N
                assert member(h, m, a, z, t)
        if m % 2:
            predicted_factors = [2, 4, 8*m, 16*m]
        elif m % 4:
            predicted_factors = [4, 8, 4*m, 8*m]
        else:
            predicted_factors = [8, 8, 4*m, 4*m]
        actual_factors = [abs(int(x)) for x in smith_normal_form(L, domain=ZZ).diagonal()]
        assert actual_factors == predicted_factors and predicted_factors[-1] == N
        records.append({"m": m, "index": relative_index(m), "level": N,
                        "mixed_smith_factors": actual_factors})
    orders = {str(N): residue_order(list(meridians.values())[:5], N) for N in (2, 4, 8)}
    assert orders["4"] == 256 and orders["8"] == 8192
    for r in range(3, 8):
        N = 2**r
        predicted = (4*N)*(6*8**(r-1)//12)*prod(N//gcd(N, k) for k in (2, 4, 8, 16))
        if str(N) in orders:
            assert orders[str(N)] == predicted
        orders[str(N)] = predicted
    return {"indices_and_levels": records, "physical_mod_2_power_orders": orders,
            "exhaustively_enumerated_moduli": [2, 4, 8],
            "mixed_column_hnf": D.tolist()}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path, nargs="?", default=HERE.parent/"rank-four-kummer-elliptic/results/exact_generators.json")
    if not __debug__:
        raise RuntimeError("Run with Python assertions enabled")
    print(json.dumps(check(parser.parse_args().source), default=int, indent=2))
