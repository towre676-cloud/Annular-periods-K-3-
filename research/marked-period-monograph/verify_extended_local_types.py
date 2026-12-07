#!/usr/bin/env python3
"""Check local splitting of the parabolic twelfth state directly in its connection."""
import argparse
import json
from pathlib import Path

import sympy as sp
from verify_direct_jordan import local_type, polynomial_pairs
from verify_gluing import transformed_source, s

HERE=Path(__file__).resolve().parent


def run(path):
    n,t,c,_=transformed_source(path)
    frame=n.row_join(sp.zeros(7,4)).col_join(c.row_join(t))
    q=1/(s+4)**2
    h=(s*s-s+4)/(16*s*(s+4)**2)
    extra=sp.Matrix([0]*7+[0,q,0,h])
    matrix=frame.row_join(extra).col_join(sp.zeros(1,12))
    base=polynomial_pairs(frame.tolist())
    extension=polynomial_pairs(matrix.tolist())
    records={}
    for place in [0,1,-1,9,-9,4,-4,-12,-16,'infinity']:
        original=local_type(base,place)['details']
        evolved=local_type(extension,place)
        for eigen,data in evolved['details'].items():
            expect=sorted(original[eigen]['jordan_blocks']+([1] if eigen=='0' else []),reverse=True)
            assert data['jordan_blocks']==expect
        records[str(place)]=evolved
    return {'direct_local_splitting_all_ten_punctures':True,'extended_local_types':records}


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('source',type=Path,nargs='?',default=HERE.parent/'rank-three-elliptic-character/source/B11_polynomial_gauge.json')
    parser.add_argument('--output',type=Path)
    args=parser.parse_args()
    if not __debug__:
        raise RuntimeError('Run with Python assertions enabled')
    body=json.dumps(run(args.source),indent=2)+'\n'
    if args.output:
        args.output.write_text(body,encoding='utf-8')
    print(body,end='')
