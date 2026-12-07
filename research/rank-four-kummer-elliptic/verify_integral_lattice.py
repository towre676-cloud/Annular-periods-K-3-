#!/usr/bin/env python3
"""Verify the index-two Kummer lattice and primitive parabolic class over Z."""
from functools import reduce
from math import gcd

from sympy import Matrix, diag, eye, zeros

from verify_weighted_braids import compute


SHEARS = {
    "4": [[1, 0], [-1, -2]],
    "0": [[0, 0], [0, 0]],
    "-4": [[0, 0], [0, 2]],
    "-12": [[1, 2], [0, 0]],
    "-16": [[1, 2], [1, 0]],
    "infinity": [[2, 2], [0, 0]],
}


def load_generators():
    return {p: Matrix(rows) for p, rows in compute()["generators"].items()}


def verify():
    matrices = load_generators()
    product = eye(4)
    for m in matrices.values():
        assert m.det() in (-1, 1)
        assert m[:2, 2:] == zeros(2)
        product = product*m
    assert product == eye(4)

    # An index-two lattice in Z² contains 2Z² and is a mod-two line.
    lines = [Matrix([1, 0]), Matrix([0, 1]), Matrix([1, 1])]
    stable = [v for v in lines if all(
        all(entry % 2 == 0 for entry in m[:2, :2]*v-v) for m in matrices.values()
    )]
    assert stable == [Matrix([0, 1])]
    assert matrices["-4"][:2, :2].applyfunc(lambda v: v % 2) == Matrix([[1, 0], [1, 1]])

    # The original local Sylvester equation at 4 has no integer solution.
    four = matrices["4"]
    assert four[:2, :2] == diag(-1, 1)
    e4_plus = four[2:, 2:] + eye(2)
    assert e4_plus == Matrix([[2, 2], [0, 2]])
    assert four[3, 0] == -1

    basis = diag(2, 1, 1, 1)
    repaired = {p: basis.inv()*m*basis for p, m in matrices.items()}
    all_mixed = []
    for p, m in repaired.items():
        k, e, x = m[:2, :2], m[2:, 2:], m[2:, :2]
        assert all(entry.is_Integer for entry in m)
        shear = Matrix(SHEARS[p])
        assert e*shear - shear*k == x
        all_mixed.extend(int(entry) for entry in x)
    # Zero-normalization forces an arbitrary local-split division into
    # componentwise division. The generator at 4 excludes the only divisor.
    zero = repaired["0"]
    assert zero[2:, :2] == zeros(2) and zero[:2, :2] == -eye(2)
    assert (zero[2:, 2:]+eye(2)).det() == 4
    assert reduce(gcd, all_mixed, 0) == 2
    assert repaired["4"][:2, :2] == diag(-1, 1)
    assert repaired["4"][2:, 2:] + eye(2) == e4_plus
    assert repaired["4"][3, 0]/2 == -1


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run with Python assertions enabled")
    verify()
    print("PASS: six-generator relation, original local obstruction, unique stable "
          "index-two Kummer lattice, six integral splitting shears, "
          "primitive integral parabolic class.")
