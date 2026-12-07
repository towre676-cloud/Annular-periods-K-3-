#!/usr/bin/env python3
"""Evaluate two signed physical word moments from archived 38-state Arb balls."""
import argparse
from hashlib import sha256
import json
import lzma
from pathlib import Path
from flint import acb, acb_mat, arb, ctx, fmpq

HERE=Path(__file__).resolve().parent


def rational_poly(coeffs, argument):
    value=acb(0)
    for coefficient in reversed(coeffs):
        value=value*argument+fmpq(coefficient)
    return value


def certificate(path):
    ctx.prec=320
    data=json.loads(lzma.decompress(path.read_bytes()))
    labels=data['indices'];n=len(labels);assert n==38
    def matrix(name,columns=n):
        def entry(source):
            real,imag=source.split('|')
            return acb(arb(real.strip()),arb(imag.strip()))
        return acb_mat(n,columns,[entry(value) for value in data[name]])
    identity=acb_mat([[int(i==j) for j in range(n)] for i in range(n)])
    V=matrix('V_a.txt',1)
    def apply_meridian(mark,vector):
        stem=matrix(f'phi_L{mark}.txt');loop=matrix(f'phi_c{mark}.txt')
        return stem.solve(loop*(stem*vector))
    point=acb(-16,arb('1.5'))
    a,b=data['torus_doubled_period'].split(' + ')
    period=acb(arb(a),arb(b.rstrip('j')))/2
    kappa=acb(0,-2*arb.pi()**2/(arb(3)**7*arb(3).sqrt()))
    scalar=kappa*point/(2*(acb(0,2*arb.pi())**3)*period)
    row=acb_mat(1,n,[int(j==labels.index(60)) for j in range(n)])
    for i,j,num,den in data['projector_row_60']:
        assert i==60
        row[0,labels.index(j)]-=rational_poly(num,point)/rational_poly(den,point)
    load=row*(matrix('phi_circle.txt')-identity)*matrix('phi_L16.txt')*scalar
    nine=apply_meridian(9,V)
    nine_one=apply_meridian(9,apply_meridian(1,V))
    moments=[(load*x)[0,0] for x in [V,nine,nine_one]]
    for expected,value in zip((-1,-1,11),moments):
        assert value.contains(expected)
        assert abs(value-expected)<arb('1e-7')
    return {'input_bundle_SHA256':sha256(path.read_bytes()).hexdigest(), 'convention':'column transport, rightmost meridian first',
            'physical_n_empty':str(moments[0]), 'physical_n_M9':str(moments[1]),'physical_n_M9_M1':str(moments[2]),
            'integer_anchor_after_contour_theorem':12, 'normalized_moment_denominator_divides':12}


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('inputs',type=Path,nargs='?',default=HERE/'certificates/marked_anchor_inputs.json.xz')
    parser.add_argument('--output',type=Path)
    args=parser.parse_args()
    if not __debug__:
        raise RuntimeError('Run with assertions enabled')
    body=json.dumps(certificate(args.inputs),indent=2)+'\n'
    if args.output:
        args.output.write_text(body)
    print(body,end='')
