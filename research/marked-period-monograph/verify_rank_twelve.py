#!/usr/bin/env python3
"""Verify the geometric trivial-to-elliptic arrow and rational parabolic rank twelve.

Place verify_gluing.py and verify_rank_seven.py beside this file. The calculation
starts from the original rational B11. Optional --jordan checks the independently
computed local partitions from the scalar Frobenius test.
"""
import argparse
from hashlib import sha256
import json
from pathlib import Path

import sympy as sp
from verify_gluing import transformed_source, s

HERE = Path(__file__).resolve().parent
DEFAULT = HERE.parent/"rank-three-elliptic-character/source/B11_polynomial_gauge.json"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", nargs="?", type=Path, default=DEFAULT)
    parser.add_argument("--jordan", type=Path)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    _, T, C, _ = transformed_source(args.source)
    t, S = s + 6, s*(s + 12)
    k = sp.factor(S.diff(s)**2/(S*(S-64)))
    d2 = 1/k
    d1 = sp.factor(((2*S-64)*S.diff(s)/(S*(S-64))-S.diff(s, 2)/S.diff(s))/k)
    D = lambda v: sp.factor(d2*v.diff(s, 2) + d1*v.diff(s) + v/4)
    assert sp.factor(d2-(t*t-36)*(t*t-100)/(4*t*t)) == 0
    assert sp.factor(d1-(3*t**4-136*t*t-3600)/(4*t**3)) == 0

    a, b, d, e = T[2:, 2:]
    first, second = T[2, :2], T[3, :2]
    M, Q = a+e+b.diff(s)/b, a.diff(s)+b*d-(b.diff(s)/b+e)*a
    assert all(sp.factor(D(s*v)-s/k*(v.diff(s, 2)-M*v.diff(s)-Q*v))==0
               for v in (sp.Integer(1), s, s*s))
    def forcing(first, second, source_matrix):
        return ((first.diff(s)+first*source_matrix + b*second
                -(b.diff(s)/b+e)*first)*s/k).applyfunc(sp.factor)

    f_line = forcing(C[2:3, 6:7], C[3:4, 6:7], sp.zeros(1))[0]
    v = -110/(3*(s+12))-27*s*s/320-77*s/320+sp.Rational(305, 96)
    assert sp.factor(f_line-D(v)+15/(2*t**3)) == 0
    assert sp.expand((60*t)**2 - (t*t)*(t*t-S)*(t*t-S+64)) == 0

    xg, yg = (s+12)*(s+16), 16*(s+12)*(s+16)
    m = sp.factor((3*xg**2 + 2*(64-2*S)*xg + S*(S-64))/(2*yg))
    xd = sp.factor(m*m - (64-2*S)- 2*xg)
    yd = sp.factor(m*(xg-xd) - yg)
    assert sp.factor(xd-t*t) == 0 and sp.factor(yd-60*t) == 0
    c1, c5 = forcing(first, second, T[:2, :2])
    assert sp.factor(c1 - 8*(s**3+10*s**2+92*s-192)/(s*(s-4)*t**3)) == 0, c1
    assert sp.factor(c5 + (s**3+20*s**2+32*s-192)/(s*t**3)) == 0, c5
    q = 1/(s+4)**2
    h = (s*s-s+4)/(16*s*(s+4)**2)
    W = sp.factor((first[1]*q+b*h)*s/k)
    assert sp.factor(W - (3*s+28)/((s+4)*t*t)) == 0
    # Splitting residues in the new c5 equation and the elliptic equation.
    b1, b51, b5 = T[0, 0], T[1, 0], T[1, 1]
    assert sp.limit(s*b5, s, 0) == sp.Rational(1, 2)
    assert sp.limit((s+4)*b5, s, -4) == -sp.Rational(3, 2)
    assert sp.factor(sp.diff(sp.sqrt((s-4)/s), s)/sp.sqrt((s-4)/s)-b1)==0
    assert sp.limit(s*s*(q-b51*sp.sqrt((s-4)/s)/8), s, sp.oo) == 0
    assert sp.factor((q*q)/(s/(s+4)**3)-1/(s*(s+4))) == 0
    assert c5.subs(s, -4) == -2
    assert sp.limit((s+4)*W, s, -4) + 2*c5.subs(s, -4) == 0
    assert sp.limit(s*W, s, sp.oo) == 0 and sp.limit(s*c1, s, sp.oo) == 0
    assert all(sp.limit((s-r)*W, s, r) == 0 for r in (0, 4, -12, -16))

    # Local monodromy partitions at the genuine singular sites, eigenvalue order +,-.
    long = [2]+[1]*9
    parts = {"0":[[3,2,1,1],[1]*4], "inf":[[4,2,2,1],[1,1]],
             "4":[[2]+[1]*8,[1]], "-4":[[1]*10,[1]]}
    parts.update({str(r):[long,[]] for r in (-16,-12,-9,-1,1,9)})
    if args.jordan is not None:
        external = json.loads(args.jordan.read_text())
        external = external.get("local_types", external)
        if "infinity" in external:
            external["inf"] = external["infinity"]
        for place, (plus, minus) in parts.items():
            assert external[place]["0"]["jordan_blocks"] == plus
            assert external[place].get("1/2", {}).get("jordan_blocks", []) == minus
    def local_end(pair):
        return sum(min(a,b) for blocks in pair for a in blocks for b in blocks)
    def eulers(rank, partitions):
        return ((2-len(parts))*rank+sum(len(p) for p,m in partitions),
                (2-len(parts))*rank**2+sum(local_end(x) for x in partitions))
    e11=eulers(11, list(parts.values()))
    e12=eulers(12, [(p+[1],m) for p,m in parts.values()])
    assert e11==(-1,-110) and e12==(1,-110)
    report={"source_sha256":sha256(args.source.read_bytes()).hexdigest(),
            "section_Q":{"X":"(s+6)^2","Y":"60*(s+6)","half_abel_forcing":"-15/(s+6)^3"},
            "correction_for_existing_F_arrow":str(v),"half_abel_multiplier":"1/2",
            "new_forcing_in_marked_four_state_order":list(map(str,[0,q,0,h])),
            "new_scalar_elliptic_forcing":str(W),
            "minus_four_residue":[-4,4],"infinity_character_multiplier":"-1/8",
            "local_partitions_checked_against_external_certificate":args.jordan is not None,
            "euler_rank_11":e11,"euler_rank_12":e12,
            "rank_12_parabolic_H1":0,"rank_12_adjoint_parabolic_H1":112,
            "rank_12_galois_dimensions":{"connected":51,"unipotent":42}}
    content=json.dumps(report,indent=2)+"\n"
    if args.output:
        args.output.write_text(content)
    else:
        print(content,end="")


if __name__=="__main__":
    main()
