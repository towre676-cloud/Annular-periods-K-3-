#!/usr/bin/env python3
"""Verify the complete positive-sunrise to invariant-line cusp marking."""
import argparse
from functools import reduce
from hashlib import sha256
import json
from pathlib import Path
import sympy as sp
from verify_gluing import s, transformed_source

HERE = Path(__file__).resolve().parent


def certificate(source):
    block = transformed_source(source)[0]
    gauge = sp.diag(1, (s-1)*(s-9))
    A = ((gauge.diff(s)+gauge*block[:2,:2])*gauge.inv()).applyfunc(sp.factor)
    row = (block[6,:2]*gauge.inv()).applyfunc(sp.factor)
    p = s*(s-1)*(s-9)
    assert A == sp.Matrix([[0,1/p],[3-s,0]])
    assert not any(block[6,2:])
    double = row.applyfunc(lambda h: sp.limit((s+1)**2*h,s,-1))
    single = row.applyfunc(lambda h: sp.residue(h,s,-1))
    assert double == sp.Matrix([[-96,-sp.Rational(262,5)]])
    assert single + double*A.subs(s,-1) == sp.zeros(1,2)
    primitive = -double/(s+1)
    sheared = (row-primitive.diff(s)-primitive*A).applyfunc(sp.cancel)
    assert all(sp.denom(sp.cancel(entry)).subs(s,-1) for entry in sheared)
    assert all(set(sp.ground_roots(sp.denom(sp.cancel(entry)),s)) <= {0,1,9} for entry in sheared)
    z = sp.Symbol('z')
    # Recurrence of the analytic branch in z=1/s, derived anew by substitution.
    y = z*(1+sum(sp.Symbol(f'c{k}')*z**k for k in range(1,5)))
    derivative = lambda h: -z**2*sp.diff(h,z)
    ode = sp.Poly(sp.expand(derivative(p.subs(s,1/z)*derivative(y))+(1/z-3)*y),z)
    coeffs = sp.solve(ode.all_coeffs()[-5:], list(y.free_symbols-{z}), dict=True)[0]
    y = y.subs(coeffs)
    assert sp.expand(y)==z+3*z**2+15*z**3+93*z**4+639*z**5
    differential = -(row[0].subs(s,1/z)*y+row[1].subs(s,1/z)*p.subs(s,1/z)*derivative(y))/z**2
    principal = sp.series(differential,z,0,0).removeO()
    assert sp.expand(principal - 71/(5*z**3) + 959/(10*z**2)-144/z)==0
    finite = {}
    for a in (0,1,9):
        assert sp.residue(row[0],s,a)==0
        assert sp.denom(sp.cancel(row[0])).subs(s,a)
        assert sp.denom(sp.cancel(row[1]*p)).subs(s,a)
        finite[a] = 0
    matrices=[]
    cusps = [(0,1,3,2,[0,0]),(1,1,2,3,[0,0]),(9,1,0,1,[0,-1]),('infinity',0,1,6,[-6,1])]
    for a,u,v,width,lift in cusps:
        m=sp.Matrix([[1-u*v*width,u*u*width],[-v*v*width,1+u*v*width]])
        r=sp.Matrix([lift]); assert (r*sp.Matrix([u,v]))[0] == int(a=='infinity')
        lift_matrix=m.row_join(sp.zeros(2,1)).col_join(sp.Matrix([[*lift,1]]))
        assert lift_matrix.det()==1
        matrices.append(lift_matrix)
    assert reduce(lambda a,b:a*b,matrices)==sp.eye(3)
    return {'source_sha256':sha256(source.read_bytes()).hexdigest(), 'row_flux':list(map(str,row)),
            'minus_one_double':list(map(str,double)),'minus_one_simple':list(map(str,single)),
            'regularizing_primitive_row':list(map(str,primitive)),'finite_invariant_residues':finite,
            'normalized_period_at_infinity':str(y), 'infinity_forcing_principal_part':str(principal),
            'infinity_shift_units_of_(2pi_i)^2':144,'cusp_order':[0,1,9,'infinity'],
            'primitive_integer_monodromy':[m.tolist() for m in matrices]}


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('source',type=Path,nargs='?', default=HERE.parent/'rank-three-elliptic-character/source/B11_polynomial_gauge.json')
    parser.add_argument('--output',type=Path)
    args=parser.parse_args()
    if not __debug__:
        raise RuntimeError('Run with assertions enabled')
    body=json.dumps(certificate(args.source),indent=2,default=int)+'\n'
    if args.output:
        args.output.write_text(body)
    print(body,end='')
