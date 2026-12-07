#!/usr/bin/env python3
"""Compute the integral source and dual word flags and their full pairing."""
import argparse
from hashlib import sha256
import json
import math
from pathlib import Path
import sympy as sp
from sympy.matrices.normalforms import hermite_normal_form, smith_normal_form

HERE=Path(__file__).resolve().parent


def invariants(matrix):
    return [abs(int(z)) for z in smith_normal_form(matrix,domain=sp.ZZ).diagonal() if z]


def orbit_lattice(generators,initial):
    lattice=initial
    history=[invariants(lattice)]
    for depth in range(1,12):
        extended=sp.Matrix.hstack(lattice,*[g*lattice for g in generators])
        enlarged=hermite_normal_form(extended.applyfunc(sp.Integer))
        history.append(invariants(enlarged))
        if enlarged==lattice:
            return lattice,history
        lattice=enlarged
    raise ArithmeticError('The finite computation did not stabilize')


def primitive(vector):
    return (vector/math.gcd(*(int(z) for z in vector))).applyfunc(sp.Integer)


def certificate(path):
    data=json.loads(path.read_text())
    rho={int(k):sp.Matrix(a).applyfunc(sp.Integer).T for k,a in data['rho'].items()}
    assert all(abs(m.det())==1 for m in rho.values())
    m=rho[1]-sp.eye(11);d=rho[-16]-sp.eye(11)
    assert m.rank()==d.rank()==1
    u=primitive(m.columnspace()[0]);l=primitive(d.rowspace()[0]);base=(l*rho[9]*u)[0]
    assert abs(base)==12
    source,s_history=orbit_lattice(rho.values(),u)
    dual,d_history=orbit_lattice([g.T for g in rho.values()],l.T)
    pair=dual.T*source
    elementary=invariants(pair)
    assert elementary==[2,2,2,2,2,4,4,24,24,24,72]
    assert abs(source.det())==27648 and abs(dual.det())==18432
    assert all(z%2==0 for z in pair)
    assert abs((l*rho[-12]*u)[0]/base)==sp.Rational(1,6)
    return {'input_candidate_sha256':sha256(path.read_bytes()).hexdigest(),
            'primitive_column':list(map(int,u)), 'primitive_row':list(map(int,l)),
            'unscaled_baseline':int(base),'source_Smith_after_each_word_depth':s_history,
            'dual_Smith_after_each_word_depth':d_history,'source_lattice_index':abs(int(source.det())),
            'dual_lattice_index':abs(int(dual.det())), 'source_lattice_HNF':source.tolist(),
            'dual_lattice_HNF_columns':dual.tolist(), 'pairing_Smith':elementary,'sharp_moment_denominator':6}


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('candidate',type=Path,nargs='?',default=HERE.parent/'uncut-threshold-source/integer_rep.json')
    parser.add_argument('--output',type=Path)
    args=parser.parse_args()
    if not __debug__:
        raise RuntimeError('Run with assertions enabled')
    body=json.dumps(certificate(args.candidate),indent=2,default=int)+'\n'
    if args.output:
        args.output.write_text(body)
    print(body,end='')
