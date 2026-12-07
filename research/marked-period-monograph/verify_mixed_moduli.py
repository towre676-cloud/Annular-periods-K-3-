#!/usr/bin/env python3
"""Decide whether the mod-two matrix marking already detects the three signs."""
import argparse
from hashlib import sha256
import json
from pathlib import Path
from flint import nmod_mat
from sympy.combinatorics import Permutation, PermutationGroup

HERE=Path(__file__).resolve().parent


def certificate(path):
    raw=json.loads(path.read_text())['rho']
    columns={int(k):[sum((int(z)%2)<<i for i,z in enumerate(row)) for row in matrix]
             for k,matrix in raw.items()}
    def image(matrix,v):
        out=0
        while v:
            bit=v&-v
            out ^= matrix[bit.bit_length()-1]
            v ^= bit
        return out
    seeds=[128,512,1024,79,256,16,48,8,12,2,1]
    active=set(seeds)
    points=seeds[:]
    for v in points:
        for g in columns.values():
            w=image(g,v)
            if w not in active:
                active.add(w)
                points.append(w)
    assert len(points)==671
    assert nmod_mat([[(v>>i)&1 for i in range(11)] for v in points],2).rank()==11
    position={v:i for i,v in enumerate(points)}
    base=len(points)
    signs={k:int(k==0)+2*int(k in (0,4))+4*int(k in (0,-4)) for k in columns}
    mats=[Permutation([position[image(g,v)] for v in points]+[base+(j^signs[k]) for j in range(8)])
          for k,g in columns.items()]
    group=PermutationGroup(mats)
    order=int(group.order())
    assert order==2**21
    return {'candidate_sha256':sha256(path.read_bytes()).hexdigest(),'faithful_mod2_points':base,
            'attached_three_sign_regular_set_size':8,'mod2_plus_three_signs_order':order,
            'stabilizer_orbits':[len(a) for a in group.basic_orbits], 'common_exceptional_prime_quotient_order':8}


if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('candidate',type=Path,nargs='?',default=HERE.parent/'uncut-threshold-source/integer_rep.json')
    ap.add_argument('--output',type=Path)
    args=ap.parse_args()
    if not __debug__:
        raise RuntimeError('Run with assertions enabled')
    body=json.dumps(certificate(args.candidate),indent=2)+'\n'
    if args.output:
        args.output.write_text(body)
    print(body,end='')
