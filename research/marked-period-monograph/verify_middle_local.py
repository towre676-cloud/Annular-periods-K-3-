#!/usr/bin/env python3
"""Compute the exact local nilpotent ranks used for the three-point test."""
import argparse
import hashlib
import json
from pathlib import Path
import sympy as sp
from verify_direct_jordan import local_type, polynomial_pairs
from verify_gluing import transformed_source

HERE = Path(__file__).resolve().parent


def run(path):
    n,t,c,_ = transformed_source(path)
    triangular = n.row_join(sp.zeros(7,4)).col_join(c.row_join(t))
    states = [2,3,4,5,8,9,10]
    sections = polynomial_pairs(triangular.extract(states,states).tolist())
    expected = {0:(2,2),1:(1,0),-1:(1,1),9:(1,0),-9:(1,1),
                4:(1,1),-4:(2,0),-12:(1,1),-16:(1,1),"infinity":(2,2)}
    receipt = {}
    for point,(ramification,rank) in expected.items():
        data=local_type(sections,point)
        details=data["details"]
        assert ramification == (2 if "1/2" in details else 1)
        assert rank == sum(k-1 for row in details.values() for k in row["jordan_blocks"])
        receipt[str(point)]={"ramification":ramification, "nilpotent_rank":rank, **data}
    return {"source_SHA256":hashlib.sha256(path.read_bytes()).hexdigest(), "local_types":receipt}


if __name__ == "__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source",type=Path,nargs="?",
                        default=HERE.parent/"rank-three-elliptic-character/source/B11_polynomial_gauge.json")
    parser.add_argument("--output",type=Path)
    args=parser.parse_args()
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    encoded=json.dumps(run(args.source),indent=2)+"\n"
    if args.output:
        args.output.write_text(encoded)
    else:
        print(encoded,end="")
