#!/usr/bin/env python3
"""Certify B11 fourth-power vanishing and evaluate both possible cubic rank-drop sites.

Run beside verify_rank_eleven_pcurvature.py, or specify its directory with
--previous. The source defaults to its sibling rank-three-elliptic-character/
tree. Use --mode fourth for the global interpolation certificate (p > 89),
or --mode roots for both geometric points s^2=-9. Ranges are inclusive.
Requirements: SymPy, python-flint. On a POSIX host --jobs distributes primes.
"""
import argparse
import hashlib
import json
import multiprocessing
import sys
from math import comb
from pathlib import Path

import sympy as sp
from flint import nmod_mat

DIMENSION = 11
MODEL = {}


def initialize(previous, source, gauge):
    sys.path.insert(0, str(previous))
    from verify_rank_eleven_pcurvature import source_coefficients
    if gauge == "original":
        _, denominator, numerators = source_coefficients(source)
    else:
        from verify_gluing import transformed_source
        n,t,c,_ = transformed_source(source)
        triangular = n.row_join(sp.zeros(7,4)).col_join(c.row_join(t))
        variable = sp.Symbol("s")
        den_expr = sp.lcm([sp.denom(x) for x in triangular])
        denominator = sp.Poly(den_expr,variable,domain=sp.QQ).monic()
        numerators = [[sp.Poly(sp.cancel(x*denominator.as_expr()),variable,domain=sp.QQ)
                       for x in row] for row in triangular.tolist()]
    polynomials = [denominator] + [f for row in numerators for f in row]
    MODEL["source"] = source
    MODEL["raw"] = [[(int(c.p), int(c.q)) for c in reversed(f.all_coeffs())]
                    for f in polynomials]
    MODEL["degree"] = max(len(f) - 1 for f in MODEL["raw"])
    assert denominator.degree() == (14 if gauge == "original" else 16) and MODEL["degree"] == 19


def product(a, b, p):
    return ((a[0]*b[0] - 9*a[1]*b[1]) % p, (a[1]*b[0] + a[0]*b[1]) % p)


def shift_coeffs(coeffs, p, alpha):
    size = MODEL["degree"] + 1
    coefficients = [(0, 0)]*size
    for k in range(len(coeffs)):
        a, b = 0, 0
        for i in range(len(coeffs)-1, k-1, -1):
            a, b = product((a, b), alpha, p)
            a = (a + coeffs[i]*comb(i, k)) % p
        coefficients[k] = (a, b)
    return coefficients


def matrix(data, field_degree, p):
    if field_degree == 1:
        return nmod_mat([[c[0] for c in row] for row in data], p)
    result = [[0]*(2*DIMENSION) for _ in range(2*DIMENSION)]
    for i, row in enumerate(data):
        for j, (u, v) in enumerate(row):
            result[2*i][2*j] = result[2*i+1][2*j+1] = u
            result[2*i][2*j+1] = -9*v % p
            result[2*i+1][2*j] = v
    return nmod_mat(result, p)


def curvature_ranks(p, alpha, field_degree, coeffs):
    """Truncated Taylor recursion in the shifted polynomial equation D Y'=A Y."""
    degree = MODEL["degree"]
    jets = [shift_coeffs(coef, p, alpha) for coef in coeffs]
    d = jets[0]
    norm_d = (d[0][0]**2 + 9*d[0][1]**2) % p
    if not norm_d:
        return None
    norm_inv = pow(norm_d, -1, p)
    d_inv = (d[0][0]*norm_inv % p, -d[0][1]*norm_inv % p)
    def scalar_matrix(c):
        return matrix([[c if i == j else (0, 0) for j in range(DIMENSION)]
                       for i in range(DIMENSION)], field_degree, p)
    ident = scalar_matrix((1,0))
    zero = ident*0
    d_inv_matrix = scalar_matrix(d_inv)
    a = [d_inv_matrix*matrix([[jets[1+i*DIMENSION+j][k] for j in range(DIMENSION)]
                              for i in range(DIMENSION)], field_degree, p)
         for k in range(degree+1)]
    scalars = [scalar_matrix(product(v, d_inv, p)) for v in d]
    history = [ident]
    for n in range(p):
        rhs = zero
        for k in range(min(n,degree)+1):
            rhs += a[k]*history[-k-1]
            if k < degree and n != k:
                rhs -= scalars[k+1]*history[-k-1]*(n-k)
        if n == p-1:
            obstruction = -rhs
            return [(obstruction**k).rank() // field_degree for k in range(1,5)]
        history.append(rhs*pow(n+1,-1,p))
        if len(history)>degree+1:
            history.pop(0)
    raise AssertionError("Taylor obstruction missing")


def study(pair):
    p, mode = pair
    try:
        coeffs = [[num*pow(den,-1,p) % p for num,den in row] for row in MODEL["raw"]]
    except ValueError:
        return {"prime":p, "status":"coefficient denominator divisible by p"}
    if mode == "polynomial":
        from flint import nmod_poly
        from verify_rank_eleven_pcurvature import iterated_connection, mul, remove_pole_factors
        from functools import reduce
        d = nmod_poly(coeffs[0],p)
        a = [[nmod_poly(coeffs[1+i*DIMENSION+j],p) for j in range(DIMENSION)]
             for i in range(DIMENSION)]
        first=iterated_connection(d,a,p)
        square=mul(first,first)
        cube=mul(first,square)
        fourth=mul(square,square)
        values=[v for row in cube for v in row if v]
        assert values and not any(v for row in fourth for v in row)
        content=remove_pole_factors(reduce(lambda v,w:v.gcd(w),values),d)
        return {"prime":p,"generic_index":4,
                "regular_cube_content_coefficients":[int(a) for a in content.coeffs()]}
    if mode == "roots":
        if p % 4 == 3:
            ranks = curvature_ranks(p,(0,1),2,coeffs)
            return {"prime":p, "irreducible_quadratic_ranks":ranks}
        a = int(sp.sqrt_mod(-9,p))
        return {"prime":p, "root_ranks":{
            str(point):curvature_ranks(p,(point,0),1,coeffs) for point in (a,p-a)}}
    if mode == "three":
        return {"prime":p, "point_ranks":{str(a):curvature_ranks(p,(a,0),1,coeffs)
                                          for a in (2,3,5)}}
    if p < 89:
        return {"prime":p,"status":"skipped: insufficient rational regular sites"}
    sites = []
    cube_witness = None
    for a in range(p):
        ranks = curvature_ranks(p,(a,0),1,coeffs)
        if ranks is None:
            continue
        if ranks[-1]:
            raise AssertionError(f"Nonzero fourth power at prime {p}, point {a}")
        if ranks[2] and cube_witness is None:
            cube_witness = {"point":a, "ranks":ranks}
        sites.append(a)
        if len(sites) == 77:
            break
    assert len(sites) == 77 and cube_witness is not None
    return {"prime":p, "site_count":len(sites), "largest_site":sites[-1],
            "cube_witness":cube_witness, "generic_index":4}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--previous", type=Path, default=Path(__file__).resolve().parent)
    parser.add_argument("--source",type=Path)
    parser.add_argument("--gauge",choices=["original","triangular"],default="original")
    parser.add_argument("--mode", choices=["roots","fourth","three","polynomial"], required=True)
    parser.add_argument("--lower",type=int,required=True)
    parser.add_argument("--upper",type=int,required=True)
    parser.add_argument("--jobs",type=int,default=1)
    parser.add_argument("--output",type=Path)
    args=parser.parse_args()
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    previous=args.previous.resolve()
    source=(args.source or previous.parent / "rank-three-elliptic-character"
            / "source" / "B11_polynomial_gauge.json").resolve()
    primes=list(sp.primerange(args.lower,args.upper+1))
    tasks=[(p,args.mode) for p in primes]
    if args.jobs==1:
        initialize(previous, source, args.gauge)
        rows=[study(t) for t in tasks]
    else:
        with multiprocessing.Pool(args.jobs, initializer=initialize,
                                  initargs=(previous,source,args.gauge)) as pool:
            rows=list(pool.imap(study,tasks))
    record={"source_SHA256":hashlib.sha256(source.read_bytes()).hexdigest(),
            "gauge":args.gauge,
            "prime_bounds_inclusive":[args.lower,args.upper], "mode":args.mode,
            "ranks_are_powers":[1,2,3,4], "records":rows}
    if args.gauge == "original":
        del record["gauge"]
    encoded=json.dumps(record,indent=2) + "\n"
    if args.output:
        args.output.write_text(encoded)
    else:
        print(encoded,end="")


if __name__=="__main__":
    main()
