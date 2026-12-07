#!/usr/bin/env python3
"""Check finite jet realizations, Lie generation and field dimensions by independent integer linear algebra."""
from itertools import product
import json
from flint import fmpz_mat


def check(n):
    a = n//2+1
    size = n+1
    # Columns are monomials 1,z,...,z^n in each of the three block coordinates.
    def unit(i,j,power):
        m = fmpz_mat(3*size,3*size)
        for k in range(size-power):
            m[i*size+k+power,j*size+k] = 1
        return m
    plus = [unit(0,1,2*k) for k in range(a)]
    minus = [unit(1,0,2*k) for k in range(a)]
    torus = [unit(0,0,2*k)-unit(1,1,2*k) for k in range(a)]
    translations = [unit(i,2,j) for i in range(2) for j in range(size)]
    log = unit(2,2,1)
    comm = lambda A,B:A*B-B*A
    for i,j in product(range(a),repeat=2):
        target = torus[i+j] if i+j<a else unit(0,0,size)
        assert comm(plus[i],minus[j]) == target
    for j in range(n):
        for i in range(2):
            assert comm(translations[i*size+j],log) == translations[i*size+j+1]
    lie = plus+minus+torus+translations+([log] if n else [])
    columns = fmpz_mat([[v[i,j] for i in range(v.nrows()) for j in range(v.ncols())] for v in lie])
    assert columns.rank() == 3*a+2*size+int(n>0)
    return {"n":n, "absolute_order":2*a,"marked_order":2*a+size,
            "absolute_single":2*a,"absolute_continued":3*a,"marked_single":2*a+int(n>0),
            "marked_continued":columns.rank()}


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with Python assertions enabled")
    print(json.dumps({"truncated_ring_examples":[check(n) for n in range(11)]},indent=2))
