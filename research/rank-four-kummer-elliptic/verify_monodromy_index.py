#!/usr/bin/env python3
"""Compute the mixed translation kernel and the index of rank-four monodromy."""
import json

from sympy import Matrix, ZZ, diag, eye, zeros
from sympy.matrices.normalforms import hermite_normal_form, smith_normal_form

from verify_integral_lattice import load_generators


def commutator(left, right):
    return left*right*left.inv()*right.inv()


def vector(m):
    return Matrix(list(m))   # stack the two rows in order


def compute_index():
    m = load_generators()
    f = m["-12"]
    e = f*m["-16"]*f.inv()
    a = m["4"]*e.inv()
    z = m["0"]*f.inv()
    t = z*a*m["-4"]
    lifts = (e, f, a, z, t)
    ident = eye(2)
    u = Matrix([[1, 2], [0, 1]])
    v = Matrix([[3, 2], [-2, -1]])
    expected = ((ident, u), (ident, v), (diag(-1, 1), ident),
                (-ident, ident), (Matrix([[1, 0], [1, 1]]), ident))
    for lift, (kummer, elliptic) in zip(lifts, expected):
        assert lift[:2, :2] == kummer and lift[2:, 2:] == elliptic
    # These generators recover all five original meridians by words.
    assert [a*e, z*f, a.inv()*z.inv()*t, f, f.inv()*e*f] == list(m.values())[:5]
    p = Matrix([[1, 1], [0, -1]])
    assert p.inv()*u*p == Matrix([[1, -2], [0, 1]])
    assert p.inv()*v*p == Matrix([[1, 0], [2, 1]])

    # A presentation of the diagonal image K x F_2. The freeness and
    # index of its elliptic factor are proved in ARITHMETIC_MONODROMY.md.
    relators = [a**2, z**2, commutator(a, z), commutator(t, z), a*t*a.inv()*t]
    relators += [commutator(g, h) for g in (e, f) for h in (a, z, t)]
    columns = []
    for r in relators:
        assert r[:2, :2] == r[2:, 2:] == eye(2) and r[:2, 2:] == zeros(2)
        columns.append(vector(r[2:, :2]))
    basis = hermite_normal_form(Matrix.hstack(*columns))
    assert basis.shape == (4, 4)
    # Verify stability in both directions. Consequently the original
    # relator lattice already equals the full normal closure.
    for lift in lifts:
        for g in (lift, lift.inv()):
            for i in range(4):
                x = Matrix(2, 2, list(basis[:, i]))
                gx = g[2:, 2:]*x*g[:2, :2].inv()
                assert all(n.is_Integer for n in basis.inv()*vector(gx))

    smith = smith_normal_form(basis, domain=ZZ)
    factors = [abs(int(smith[i, i])) for i in range(4)]
    assert factors == [2, 4, 8, 16]
    return {
        "physical_integral_basis": "original character-first comparison, before index-two restriction",
        "row_order": ["X11", "X12", "X21", "X22"],
        "number_of_diagonal_relators": len(relators),
        "mixed_kernel_column_hnf": basis.tolist(),
        "mixed_quotient_smith_factors": factors,
        "mixed_index": int(abs(basis.det())),
        "kummer_projection_index": 1,
        "elliptic_projection_index_in_SL2Z": 12,
        "full_index_in_block_group": int(abs(basis.det()))*12,
    }


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run with Python assertions enabled")
    print(json.dumps(compute_index(), indent=2, default=int))
