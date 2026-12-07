#!/usr/bin/env python3
"""Exact generic p-curvature and independent local Taylor checks of B11."""
import argparse
import hashlib
import json
import random
from functools import reduce
from math import comb
from pathlib import Path

import sympy as sp
from flint import nmod_mat, nmod_poly

HERE = Path(__file__).resolve().parent
PRIMES = (29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97,101)
S = sp.Symbol("s")


def source_coefficients(path):
    raw = json.loads(path.read_text())["B11"]
    rational = [[tuple(sp.Poly(part, S, domain=sp.QQ)
                       for part in sp.fraction(sp.sympify(entry))) for entry in row] for row in raw]
    common = sp.Poly(1, S, domain=sp.QQ)
    for row in rational:
        for _, den in row:
            common = sp.lcm(common, den.monic())
    cleared = [[(common*num).exquo(den) for num,den in row] for row in rational]
    return rational, common, cleared


def reduce_poly(f, p):
    return nmod_poly([int(c.p)*pow(int(c.q),-1,p)%p for c in reversed(f.all_coeffs())], p)


def mul(left,right):
    zero = 0*left[0][0]
    columns = list(zip(*right))
    return [[sum((c*d for c,d in zip(row,col) if c and d),zero) for col in columns] for row in left]


def iterated_connection(d, a, p):
    zero = 0*d
    n = len(a)
    current = [[zero+int(i==j) for j in range(n)] for i in range(n)]
    derivative = d.derivative()
    for k in range(p):
        mixed = mul(current, a)
        current = [[mixed[i][j]+d*f.derivative()-k*derivative*f
                    for j,f in enumerate(row)] for i,row in enumerate(current)]
    return current


def polynomial_rank(mat):
    """Gaussian elimination over F_p(s), with row contents removed in F_p[s]."""
    rows = [row.copy() for row in mat]
    rank = 0
    for j in range(len(mat[0])):
        candidate = next((i for i in range(rank,len(rows)) if rows[i][j]), None)
        if candidate is None:
            continue
        rows[rank], rows[candidate] = rows[candidate], rows[rank]
        pivot = rows[rank][j]
        for i in range(rank+1,len(rows)):
            value = rows[i][j]
            if not value:
                continue
            gcd = pivot.gcd(value)
            scale, factor = pivot//gcd, value//gcd
            updated = [scale*x-factor*y for x,y in zip(rows[i],rows[rank])]
            nonzero = [x for x in updated if x]
            if nonzero:
                divisor = reduce(lambda x,y:x.gcd(y), nonzero)
                if divisor.degree() > 0:
                    updated = [x//divisor for x in updated]
            rows[i] = updated
        rank += 1
        if rank == len(rows):
            break
    return rank


def pivot_minor(matrix, p, seed):
    """Select a generically nonsingular minor using the regular point s=2."""
    row_ids = list(range(len(matrix)))
    column_ids = list(range(len(matrix[0])))
    if seed:
        generator = random.Random(seed)
        generator.shuffle(row_ids)
        generator.shuffle(column_ids)
    rows = [[int(matrix[i][j](2)) for j in column_ids] for i in row_ids]
    rank = 0
    columns = []
    for j, column_id in enumerate(column_ids):
        pos = next((i for i in range(rank, len(rows)) if rows[i][j]), None)
        if pos is None:
            continue
        rows[pos], rows[rank] = rows[rank], rows[pos]
        row_ids[pos], row_ids[rank] = row_ids[rank], row_ids[pos]
        for i in range(rank+1, len(rows)):
            scale = rows[i][j]*pow(rows[rank][j], -1, p) % p
            rows[i] = [(u-scale*v) % p for u,v in zip(rows[i], rows[rank])]
        columns.append(column_id)
        rank += 1
    return [[matrix[i][j] for j in columns] for i in row_ids[:rank]]


def determinant(minor):
    """Bareiss elimination; the selected order has nonzero leading pivots at 2."""
    rows = [row.copy() for row in minor]
    size = len(rows)
    previous = rows[0][0]**0
    for i in range(size-1):
        pivot = rows[i][i]
        assert pivot
        for j in range(i+1, size):
            for k in range(i+1, size):
                rows[j][k], remainder = divmod(rows[j][k]*pivot-rows[j][i]*rows[i][k], previous)
                assert not remainder
        previous = pivot
    return rows[-1][-1]


def remove_pole_factors(poly, d):
    while (part := poly.gcd(d)).degree() > 0:
        poly //= part
    return poly//poly.leading_coefficient()


def certify_constant_geometric_rank(matrix, p, d, rank):
    """The unit ideal of maximal minors on the regular base proves constant rank."""
    content = None
    for seed in range(32):
        minor = pivot_minor(matrix, p, seed)
        assert len(minor) == rank
        value = remove_pole_factors(determinant(minor), d)
        content = value if content is None else content.gcd(value)
        if content.degree() == 0:
            return seed+1
    raise AssertionError("selected maximal minors have a residual common zero")


def taylor_obstruction(raw, p, s0):
    """Use Y'=B Y with Y(0)=I; this left-product recursion reads raw entries."""
    shift = nmod_poly([s0,1], p)
    jets = [[num(shift).mul_low(den(shift).inverse_series_trunc(p), p)
             for num,den in row] for row in raw]
    n = len(raw)
    coefficients = [nmod_mat([[int(f[k]) for f in row] for row in jets],p) for k in range(p)]
    unit = nmod_mat([[int(i==j) for j in range(n)] for i in range(n)],p)
    y = [unit]
    for k in range(p):
        rhs = sum((coefficients[j]*y[k-j] for j in range(k+1)), 0*unit)
        if k == p-1:
            return -rhs  # Wilson's theorem, (p-1)! = -1
        y.append(pow(k+1,-1,p)*rhs)


def hasse_solution(p):
    # s=0 holomorphic local solution of the direct sunrise Picard-Fuchs equation.
    coeffs = [sum(comb(n,k)**2*comb(2*k,k) for k in range(n+1))*pow(9,-n,p)%p
              for n in range(p)]
    h = nmod_poly(coeffs,p)
    s = nmod_poly([0,1],p)
    assert ((s*(s-1)*(s-9))*h.derivative()).derivative()+(s-3)*h == 0
    return h


def study(path):
    raw, denom, numerators = source_coefficients(path)
    primes = []
    for p in PRIMES:
        d = reduce_poly(denom,p)
        a = [[reduce_poly(f,p) for f in row] for row in numerators]
        local_input = [[(reduce_poly(num,p),reduce_poly(den,p)) for num,den in row] for row in raw]
        n = iterated_connection(d,a,p)
        powers = [n]
        while len(powers)<4:
            powers.append(mul(powers[-1],n))
        ranks = [11]+[polynomial_rank(m) for m in powers]
        assert ranks == [11,7,3,1,0]
        blocks = [[0,2,3,4,6,7,8],[1,5,9,10]]
        block_ranks = [[len(ids)]+[polynomial_rank([[m[i][j] for j in ids] for i in ids])
                                    for m in powers] for ids in blocks]
        assert block_ranks == [[7,4,2,1,0],[4,2,1,0,0]]
        cube_gcd = reduce(lambda x,y:x.gcd(y), [x for row in powers[2] for x in row if x])
        cube_gcd = remove_pole_factors(cube_gcd, d)
        minors_examined = [certify_constant_geometric_rank(mat, p, d, rank)
                           for mat,rank in zip(powers[:2], ranks[1:3])]
        variable = nmod_poly([0,1],p)
        assert cube_gcd == ((variable-18)**37 if p==37 else variable**0)
        exceptions = []
        regular = [s0 for s0 in range(p) if d(s0)]
        independent_samples = regular[::max(1,len(regular)//3)]
        if p==37:
            independent_samples=sorted(set(independent_samples+[18]))
        for s0 in regular:
            m = nmod_mat([[int(x(s0)) for x in row] for row in n],p)
            m = pow(int(d(s0)),-p,p)*m
            sample = [11]+[(m**k).rank() for k in range(1,5)]
            if sample != ranks:
                exceptions.append({"s":s0, "ranks":sample})
            if s0 in independent_samples:
                assert m == taylor_obstruction(local_input,p,s0)
        assert exceptions == ([{"s":18,"ranks":[11,7,3,0,0]}] if p==37 else [])
        hasse_solution(p)
        primes.append({
            "p":p,"generic_ranks":ranks,"generic_jordan_partition":[4,3,2,2],
            "rank_seven_and_four_generic_ranks":block_ranks,
            "maximal_minors_certifying_constant_geometric_ranks_7_and_3":minors_examined,
            "regular_rational_points":len(regular),"pointwise_exceptions":exceptions,
            "prime_to_poles_content_of_cube":"(s-18)^37" if p==37 else "1",
            "independent_raw_Taylor_points":independent_samples,
        })
    return {
        "source_SHA256":hashlib.sha256(path.read_bytes()).hexdigest(),
        "common_denominator":str(sp.factor(denom.as_expr())),"primes":primes,
        "regular_rational_points_total":sum(r["regular_rational_points"] for r in primes),
    }


if __name__ == "__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source",type=Path,nargs="?",default=HERE.parent/"rank-three-elliptic-character/source/B11_polynomial_gauge.json")
    parser.add_argument("--output",type=Path)
    args=parser.parse_args()
    if not __debug__:
        raise RuntimeError("Run with Python assertions enabled")
    body=json.dumps(study(args.source),indent=2)+"\n"
    if args.output:
        args.output.write_text(body,encoding="utf-8")
    print(body,end="")
