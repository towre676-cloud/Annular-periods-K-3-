#!/usr/bin/env python3
"""Verify the spectral Legendre p-curvature identity over F_p[S,epsilon]."""
import argparse
import hashlib
import json
from pathlib import Path

from flint import nmod_mpoly_ctx
from sympy import primerange


def spectral_record(p):
    ctx = nmod_mpoly_ctx.get(('S','epsilon'), p)
    s, epsilon = ctx.gens()
    unit = s**0
    zero = 0*unit
    q = s*(s-64)
    qprime = q.derivative(0)
    a = epsilon-pow(4,-1,p)
    # N_k = q^k C_k for the iterated derivatives of a horizontal solution.
    entries = [unit,zero,zero,unit]
    for k in range(p):
        m00,m01,m10,m11 = entries
        right_product = [m01*a*q,m00,m11*a*q,m10]
        entries = [q*f.derivative(0)-k*qprime*f+g for f,g in zip(entries,right_product)]
    u,v,w,z = entries
    assert u+z == zero
    expected = q**p*epsilon*(epsilon**((p-1)//2)-1)**2
    assert u*u+v*w == expected and w*v+z*z == expected
    assert u*v+v*z == zero and w*u+z*w == zero
    # Independently compute the opposite-sign covariant iterate on columns.
    opposite = [unit,zero,zero,unit]
    for k in range(p):
        m00,m01,m10,m11 = opposite
        left_product = [m10,m11,q*a*m00,q*a*m01]
        opposite = [q*f.derivative(0)-k*qprime*f-g for f,g in zip(opposite,left_product)]
    assert opposite == [-f for f in entries]
    serial = json.dumps([sorted((list(map(int,m)),int(c)) for m,c in f.terms()) for f in entries],
                        separators=(',',':'))
    return {'p':p,'coefficient_ring':'F_p[S,epsilon]',
            'cleared_denominator_power':p,'entry_monomial_counts':[len(f) for f in entries],
            'matrix_sha256':hashlib.sha256(serial.encode('ascii')).hexdigest(),
            'trace_zero':True,'square_equals_full_symbolic_formula':True,
            'signed_direct_covariant_iterate_agrees':True}


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--max-prime',type=int,default=101)
    parser.add_argument('--output',type=Path)
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError('Run with Python assertions enabled')
    records = [spectral_record(p) for p in primerange(3,args.max_prime+1)]
    body = json.dumps({'spectral_operator':"(S*(S-64)*Y')'+(1/4-epsilon)*Y",
                       'checks':records},indent=2)+'\n'
    if args.output:
        args.output.write_text(body,encoding='utf-8')
    print(body,end='')
