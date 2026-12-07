#!/usr/bin/env python3
"""Independently enclose the marked K3 period and its two elliptic j-values.

The first argument is the path to the research/ directory containing the
rank-three and rank-four elliptic certificates. The default is the parent
of this script's directory in the repository layout. Requires SymPy and
python-flint. Run with Python assertions enabled.
"""
import argparse
from hashlib import sha256
import importlib.util
import json
from pathlib import Path

from flint import acb_mat, arb, ctx
import sympy as sp

PRECISION = 384
ORDER = 196


def import_continuation(path):
    spec = importlib.util.spec_from_file_location("elliptic_meridians",path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def meridian_rows(research, continuation):
    path = research/"rank-four-kummer-elliptic"/"results"/"exact_generators.json"
    generators = json.loads(path.read_text())["generators"]
    s = sp.Symbol("s")
    derivative = sp.Matrix([
        [-2*(s+9)/(s*(s+12)),128*(s+6)/(s*(s-4)*(s+12)*(s+16))],
        [(s+6)/(2*s*(s+12)),-6/(s*(s+12))]
    ])
    derivative += sp.eye(2)*(1/(2*s)-1/(2*(s+4)))
    derivative = sp.diag(derivative,0)
    derivative[2,0],derivative[2,2] = 1/s,-1/s
    residues = [derivative.applyfunc(lambda z: sp.residue(z,s,p))
                for p in continuation.POLES]
    bound = 2*sum(max(sum(abs(value) for value in r.row(i))
                      for i in range(3)) for r in residues)
    assert bound == 12
    restored = sum((r/(s-p) for r,p in zip(residues,continuation.POLES)),sp.zeros(3))
    assert (restored-derivative).applyfunc(sp.cancel) == sp.zeros(3)
    transport = continuation.transport_builder(
        [continuation.to_ball(r) for r in residues],
        continuation.to_ball(sp.zeros(3)),order=ORDER
    )
    elliptic_frame = continuation.initial_frame()
    frame = continuation.eye(3)
    for i in range(2):
        for j in range(2):
            frame[i,j] = elliptic_frame[i+1,j+1]*(arb(3)/5).sqrt()
    pairing = acb_mat([[0,1],[-1,0]])
    mixed, elliptic, characters = {}, {}, {}
    for p in continuation.POLES:
        entry = (p+1,0)
        stem = transport([(6,0),(6,2),(p+1,2),entry])
        loop = transport([entry,(p+1,1),(p-1,1),(p-1,-1),(p+1,-1),entry])
        on_loop = stem*frame
        action = on_loop.solve(loop*on_loop)
        exact = sp.Matrix(generators[str(p)])
        e = continuation.to_ball(exact[2:,2:])
        chi = int(exact[1,1])
        assert all((action[i,j]-chi*e[i,j]).contains(0)
                   for i in range(2) for j in range(2))
        row = acb_mat([[action[2,0]],[action[2,1]]])
        mixed[p],elliptic[p],characters[p] = e*pairing*row,e,chi
    identity = continuation.eye(2)
    shear = (elliptic[0]+identity).solve(-mixed[0])
    normalized = {p : value+(elliptic[p]-identity*characters[p])*shear
                  for p,value in mixed.items()}
    return normalized, sha256(path.read_bytes()).hexdigest()


def main(research):
    if not __debug__:
        raise RuntimeError("Run with Python assertions enabled")
    ctx.prec = PRECISION
    continuation = import_continuation(research/"rank-three-elliptic-character"/
                                       "certify_meridians.py")
    columns,source_hash = meridian_rows(research,continuation)
    b, c = columns[-4][0,0]/2, columns[-4][1,0]
    C, G = columns[-12][1,0]/2, columns[-16][1,0]/4
    Z = (c-2*C)/4
    changes = acb_mat([[1,-2,-2,0],[0,0,-1,-1],[0,2,0,-2],[0,1,1,1]])
    coordinates = changes.solve(acb_mat([[b],[C],[G],[Z]]))
    x,y,z,algebraic = [coordinates[i,0] for i in range(4)]
    isotropic = x*x+2*y*y-2*z*z
    for zero in [algebraic,isotropic]:
        assert zero.contains(0) and abs(zero)<arb("1e-38")
    tau = 2*(y+z)/x
    assert tau.imag>0
    j,jprime = tau.modular_j(),(-2/tau).modular_j()
    trace,norm = j+jprime,j*jprime
    assert abs(trace+5696)<arb("1e-33") and abs(norm-8998912)<arb("1e-29")
    assert (trace+5696).contains(0) and (norm-8998912).contains(0)
    print(json.dumps({
        "method":"Cauchy-certified quarter-step Taylor continuation of a holomorphic two-form primitive",
        "precision_bits":PRECISION,"taylor_order":ORDER,"uniform_coefficient_bound":12,
        "meridian_source_sha256":source_hash,"basis":"diagonal T=(2,4,-4), followed by v",
        "period_coordinates":[str(coordinates[i,0]) for i in range(4)],
        "isotropic_relation":str(isotropic),"tau":str(tau),"j_tau":str(j),
        "j_fricke":str(jprime),"j_trace":str(trace),"j_norm":str(norm)
    },indent=2))


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("research",type=Path,nargs="?",default=Path(__file__).resolve().parent.parent)
    main(parser.parse_args().research)
