#!/usr/bin/env python3
"""Compute the integral eta-character parabolic lattice from the exact meridians."""
import argparse
import itertools
import json
from pathlib import Path

from flint import fmpz_poly
from sympy import Matrix

from verify_parabolic_lattices import (
    MARKS, column_hermite, gram_matrix, normalized_lattice,
)


def run(source):
    data=json.loads(source.read_text())["generators"]
    meridians=[Matrix(data[mark]) for mark in MARKS]
    characters=[Matrix([[s]]) for s in (1,-1,1,1,1,-1)]
    actions,prefixes,cocycles,raw=normalized_lattice(meridians,characters)
    expected=Matrix([[2,-6,-2],[0,0,0],[0,0,0],[0,0,0],[0,0,0],[0,0,0],
                     [-4,8,2],[4,-8,-2],[-2,0,0],[4,0,0],[0,-2,0],[0,0,-2]])
    assert column_hermite(raw)==column_hermite(expected)
    basis_change=raw.gauss_jordan_solve(expected)[0]
    q=-gram_matrix(actions,prefixes,cocycles*basis_change)
    b=q/2
    assert b==Matrix([[-2,3,1],[3,1,0],[1,0,0]]) and b.det()==-1
    diagonal=Matrix([b[i,i] for i in range(3)])
    characteristic=[v for v in itertools.product(range(2),repeat=3)
                    if all(x%2==0 for x in b*Matrix(v)-diagonal)]
    assert characteristic==[(0,1,1)]
    square_classes={int((Matrix(v).T*b*Matrix(v))[0])%8
        for v in itertools.product(range(0,8,2),range(1,8,2),range(1,8,2))}
    assert square_classes=={1}
    reduced=[]
    for a in (1,2):
        for off in range(a//2+1):
            c=(3+off**2)//a
            if c>=a and a*c-off**2==3:
                reduced.append([a,off,c])
    assert reduced==[[1,0,3],[2,1,2]]
    assert list(fmpz_poly.hilbert_class_poly(-12))==[-54000,1]
    return {"abelian_square_j":54000,"meridian_order":MARKS,"geometric_parabolic_gram":q.tolist(),
            "absolute_twist_discriminant":12,"primitive_algebraic_Q_norm":-6,
            "characteristic_parities":characteristic,"characteristic_B_square_mod_8":1,
            "transcendental_twist_diagonal":[2,6],"transcendental_cover_diagonal":[4,12]}


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Run with Python assertions enabled")
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source",type=Path,nargs="?",default=Path(__file__).resolve().parent.parent/
                        "rank-four-kummer-elliptic"/"results"/"exact_generators.json")
    print(json.dumps(run(parser.parse_args().source),default=int,indent=2))
