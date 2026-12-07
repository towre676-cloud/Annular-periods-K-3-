#!/usr/bin/env python3
"""Certify primitive arrows and the sharp triangular ambient space for B11.

Keep verify_rank_seven.py in the same directory. Four rational rank tests here
complete the adjacent-arrow tests of that verifier. No approximate transport.
"""
from argparse import ArgumentParser
from hashlib import sha256
import json
from pathlib import Path

import sympy as sp
from verify_rank_seven import canonical, rational_relations, source_frame, s


def transformed_source(path):
    B = sp.Matrix(json.loads(path.read_text())["B11"])
    source_order = [0,2,3,4,6,7,8]
    target_order = [1,5,9,10]
    source_scale = sp.diag(1,1/((s-1)*(s-9)),1,1/((s+1)*(s+9)),1,1,1)
    source_shear = sp.eye(7)
    source_shear[6,3]=-(s+9)/60
    source = source_shear*source_scale*source_frame()
    target = sp.diag(sp.eye(2),sp.Matrix([[-s/4,0],[s*(4-s)/128,1/s]]))
    # In target coordinates subtract H times the quotient. Only one term.
    H = sp.zeros(4,7)
    H[1,6]=-(5*s+4)/(s*(s+4))
    inv_source=source.inv(method='DM')
    N=canonical(canonical(source.diff(s)+source*B.extract(source_order,source_order))*inv_source)
    T=canonical(canonical(target.diff(s)+target*B.extract(target_order,target_order))*target.inv())
    C_before=canonical(target*B.extract(target_order,source_order)*inv_source)
    C=canonical(C_before-H.diff(s)-H*N+T*H)
    if B.extract(source_order,target_order) != sp.zeros(7,4):
        raise ArithmeticError("Missing rank-seven projection")
    return N,T,C,H


def nonzero(matrix):
    return any(ent != 0 for ent in matrix)


def main():
    parser=ArgumentParser(description=__doc__)
    parser.add_argument("source",type=Path,nargs="?",default=Path(__file__).resolve().parent.parent/"rank-three-elliptic-character/source/B11_polynomial_gauge.json")
    parser.add_argument("--output",type=Path)
    args=parser.parse_args()
    if not __debug__:
        raise RuntimeError("Run with Python assertions enabled")
    N,T,C,H=transformed_source(args.source)
    blocks={"P":(0,2),"M":(2,4),"eta":(4,6),"one":(6,7),"c1":(7,8),"c5":(8,9),"E":(9,11)}
    X=N.row_join(sp.zeros(7,4)).col_join(C.row_join(T))
    def piece(source,target):
        a,b=blocks[target]
        i,j=blocks[source]
        return X[a:b,i:j]
    edges=[("P","M"),("M","eta"),("P","one"),("P","c1"),("M","c5"),
           ("c1","c5"),("eta","E"),("one","E"),("c5","E")]
    arrows=set(edges)
    # Transitive closure of the seven-block partial order.
    for k in blocks:
        for a in blocks:
            for b in blocks:
                if (a,k) in arrows and (k,b) in arrows:
                    arrows.add((a,b))
    for a in blocks:
        for b in blocks:
            if a!=b and (a,b) not in arrows and nonzero(piece(a,b)):
                raise ArithmeticError(f"Unexpected arrow {a} to {b}")
    incidence=sum((blocks[a][1]-blocks[a][0])*(blocks[b][1]-blocks[b][0]) for a,b in arrows)
    assert incidence==39
    results={}
    for a,b,cols in [("P","c1",1),("M","c5",1),("eta","E",2),("one","E",1)]:
        F=piece(a,b)
        if cols==2:
            coeff=piece(a,a)[:1,:1]
            assert piece(a,a)==sp.eye(2)*coeff[0]
            forcing=[F[:,0:1],F[:,1:2]]
        else:
            coeff=piece(a,a)
            forcing=[F]
        solutions,report=rational_relations(coeff,piece(b,b),forcing)
        if solutions:
            raise ArithmeticError(f"Unexpected cohomology relation {a} to {b}")
        results[a+"_to_"+b]=report
    output={"source_sha256":sha256(args.source.read_bytes()).hexdigest(),
            "indices_zero_based":{"quotient":[0,2,3,4,6,7,8],"submodule":[1,5,9,10]},
            "subtracted_interblock_shear":{"row":1,"column":6,"value":str(H[1,6])},
            "hasse_arrows":[list(e) for e in edges],"all_permitted_arrows":sorted(map(list,arrows)),
            "primitive_extensions":results,"ambient_unipotent_dimension":incidence,
            "connected_dimension":incidence+9}
    receipt=json.dumps(output,indent=2)+"\n"
    if args.output:
        args.output.write_text(receipt)
    else:
        print(receipt,end="")


if __name__=="__main__":
    main()
