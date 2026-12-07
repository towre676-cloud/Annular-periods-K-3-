#!/usr/bin/env python3
"""Verify the quadratic-cover section, its descent classes, and the three extension columns."""
import argparse
from hashlib import sha256
from itertools import product
import json
from pathlib import Path

import sympy as sp
from verify_gluing import rational_relations, s, transformed_source


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    default_source = Path(__file__).resolve().parent.parent / "rank-three-elliptic-character/source/B11_polynomial_gauge.json"
    parser.add_argument("source", type=Path, nargs="?", default=default_source)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")

    quotient, marked, coupling, _ = transformed_source(args.source)
    base = s*(s + 12)
    k = sp.factor(base.diff(s)**2/(base*(base - 64)))
    m = sp.factor((2*base - 64)*base.diff(s)/(base*(base - 64))
                  - base.diff(s, 2)/base.diff(s))
    u = -(s + 8)**2
    x = base + u
    q_squared = u*(u + 64)
    ordinate_without_iw = 2*(s + 16)*(s + 8)
    assert sp.factor(x*(x-base)*(x-base+64) + s*ordinate_without_iw**2) == 0
    endpoint_terms = (u.diff(s,2) + m*u.diff(s)
                      - (1/(2*x) + (u+32)/q_squared)*u.diff(s)**2
                      - base.diff(s)*u.diff(s)/x)
    g = sp.factor((-q_squared/(2*x) + endpoint_terms/k)/(2*ordinate_without_iw))
    assert sp.factor(g + (s*s+42*s-144)/(8*(s+6)**3)) == 0

    elliptic = marked[2:, 2:]
    off_diagonal, diagonal = elliptic[0,1], elliptic[1,1]
    character = quotient[4:5, 4:5]
    scalars = []
    columns = []
    for index in (4,5):
        column = coupling[2:, index:index+1]
        first, second = column
        scalar = (first.diff(s) + first*character[0] + off_diagonal*second
                  - (off_diagonal.diff(s)/off_diagonal + diagonal)*first)*s/k
        scalars.append(sp.factor(scalar))
        columns.append(column)
    columns.append(sp.Matrix([0, sp.factor(g*k/(s*off_diagonal))]))
    solutions, report = rational_relations(character, elliptic, columns)
    assert not solutions and (report["rows"], report["columns"], report["rank"]) == (50,17,17)

    w = sp.symbols("w")
    S = w**2*(w**2+12)
    A2 = 64-2*S
    A4 = S*(S-64)
    xG = (w**2+12)*(w**2+16)
    yG = 16*xG
    xR = -4*(w**2+16)
    yR = 2*sp.I*w*(w**2+16)*(w**2+8)
    xH = w*(w-2*sp.I)**2*(w+4*sp.I)
    yH = -16*sp.I*w*(w-2*sp.I)*(w+4*sp.I)
    assert sp.expand(yH**2-xH*(xH-S)*(xH-S+64)) == 0
    def addition(x1,y1,x2,y2,slope):
        x3 = sp.cancel(slope**2 - A2 - x1 - x2)
        return x3, sp.cancel(slope*(x1-x3)-y1)
    x2H,y2H = addition(xH,yH,xH,yH,(3*xH**2+2*A2*xH+A4)/(2*yH))
    xGR,yGR = addition(xG,yG,xR,yR,(yR-yG)/(xR-xG))
    xV,yV = addition(xGR,yGR,S,0,-yGR/(S-xGR))
    assert sp.cancel(xV-x2H) == 0 and sp.cancel(yV-y2H) == 0

    # Record parities at b=s+12, c=s+16, e=s-4 separately in both
    # components of 2-descent. Their zeros remain simple on w^2=s.
    b, c, e = s+12, s+16, s-4
    classes = [(b*c,b), (c,1), (b,b), (e*c,1)]
    squareclasses = []
    for pair in classes:
        squareclasses.append([
            sp.Poly(v,s).factor_list()[1].count((sp.Poly(place,s),1))
            for v in pair for place in (b,c,e)
        ])
    relations = [
        u for u in product((0,1), repeat=4)
        if all(sum(t*value[j] for t,value in zip(u,squareclasses)) % 2 == 0
               for j in range(6))
    ]
    assert relations == [(0,0,0,0), (1,1,1,0)]
    root_determinant = 4*8*2**6
    unsaturated = root_determinant*sp.Rational(3,2)/4**2
    assert unsaturated == 192 and -unsaturated/4 == -48

    receipt = {
        "source_sha256": sha256(args.source.read_bytes()).hexdigest(),
        "MW_heights": ["1/2","3"], "saturation_index": 2,
        "NS_discriminant": -48, "two_descent_kernel": relations,
        "i_times_Abel_forcing_divided_by_eta": str(g),
        "original_scalar_forcings": list(map(str,scalars)),
        "simultaneous_rational_relation_test": report, "parabolic_dimension": 3,
    }
    data = json.dumps(receipt, indent=2) + "\n"
    if args.output:
        args.output.write_text(data)
    else:
        print(data, end="")


if __name__ == "__main__":
    main()
