#!/usr/bin/env python3
"""Independent Frobenius computation on the original eleven-state connection."""
import argparse
import hashlib
import json
from pathlib import Path
import sympy as sp
from flint import fmpq_poly, fmpq_mat, fmpq
from verify_gluing import transformed_source

HERE = Path(__file__).resolve().parent
S = sp.Symbol("s")


def to_flint(poly):
    return fmpq_poly([fmpq(int(c.p),int(c.q)) for c in reversed(poly.all_coeffs())])


def valuation(f):
    return next(j for j in range(len(f)) if f[j])


def local_terms(raw,place):
    entries={}
    for i,row in enumerate(raw):
        for j,(num,den) in enumerate(row):
            if not num:
                continue
            if place=='infinity':
                # ds/dx=-x^{-2}, x=1/s. Reverse polynomial coefficients.
                v=den.degree()-num.degree()-2
                a=fmpq_poly([-num[k] for k in reversed(range(len(num)))])
                b=fmpq_poly([den[k] for k in reversed(range(len(den)))])
            else:
                x=fmpq_poly([place,1])
                a,b=num(x),den(x)
                u,v=valuation(a),valuation(b)
                a,b=fmpq_poly(list(a)[u:]),fmpq_poly(list(b)[v:])
                v=u-v
            entries[i,j]=(v,a,b)
    return entries


def fuchs_weights(entries,rank):
    w=[0]*rank
    # Difference constraints w_i <= w_j + ord(B_ij) + 1.
    for step in range(rank+1):
        changed=False
        for (i,j),(v,a,b) in entries.items():
            if w[i]>w[j]+v+1:
                w[i]=w[j]+v+1
                changed=True
        if not changed:
            return w
    raise ValueError('negative valuation cycle')


def coefficient_matrices(entries, weights, last):
    mats = [fmpq_mat(len(weights),len(weights)) for _ in range(last+1)]
    for i,weight in enumerate(weights):
        mats[0][i,i] = -weight
    for (i,j),(v,a,b) in entries.items():
        start = 1+weights[j]-weights[i]+v
        assert start >= 0
        coeffs = []
        for k in range(last-start+1):
            value = a[k]-sum(b[t]*coeffs[k-t] for t in range(1,min(len(b),k+1)))
            coeffs.append(value/b[0])
            mats[start+k][i,j] = mats[start+k][i,j]+coeffs[-1]
    return mats


def log_dimension(mats,first,h):
    nlevels = len(mats)
    rank = mats[0].nrows()
    size = rank*nlevels*(h+1)
    # Logarithm coordinates use the divided-power basis (log x)^j/j!.
    equations = fmpq_mat(size,size)
    for n in range(nlevels):
        for j in range(h+1):
            base = rank*(n*(h+1)+j)
            for i in range(rank):
                equations[base+i,base+i] = fmpq(str(first+n))
                if j<h:
                    equations[base+i,base+i+rank] = 1
                for k in range(n+1):
                    previous = base-rank*k*(h+1)
                    for b in range(rank):
                        equations[base+i,previous+b] -= mats[k][i,b]
    return int(size-equations.rank())


def local_type(raw,place):
    entries = local_terms(raw,place)
    rank = len(raw)
    weights = fuchs_weights(entries,rank)
    res = coefficient_matrices(entries,weights,0)[0]
    residue = sp.Matrix([[sp.Rational(str(res[i,j])) for j in range(rank)] for i in range(rank)])
    eigen = residue.eigenvals()
    groups = {}
    for e,m in eigen.items():
        assert e.is_Rational
        groups.setdefault(e%1,[]).append((e,m))
    details = {}
    for cls,roots in groups.items():
        count = sum(m for e,m in roots)
        first,last = min(e for e,m in roots),max(e for e,m in roots)
        mats=coefficient_matrices(entries,weights,int(last-first))
        nullities=[0]
        for h in range(int(count)):
            nullities.append(log_dimension(mats,first,h))
            if nullities[-1]==count:
                break
        assert nullities[-1]==count
        widths=[b-a for a,b in zip(nullities,nullities[1:])]+[0]
        blocks=[k for k in range(len(widths)-1,0,-1) for i in range(widths[k-1]-widths[k])]
        details[str(cls)]={'residue_roots':{str(e):int(m) for e,m in sorted(roots)},'logarithm_nullities':nullities[1:],'jordan_blocks':blocks}
    return {'fuchsian_shear_weights':weights,'details':details}


def polynomial_pairs(matrix):
    return [[tuple(to_flint(sp.Poly(p, S, domain=sp.QQ)) for p in sp.fraction(sp.sympify(entry)))
             for entry in row] for row in matrix]


def run(path):
    source = json.loads(path.read_text())["B11"]
    raw = polynomial_pairs(source)
    places = [0,1,-1,9,-9,4,-4,-12,-16]
    records = {str(place):local_type(raw,place) for place in places}
    n,t,c,_ = transformed_source(path)
    block_frame = n.row_join(sp.zeros(7,4)).col_join(c.row_join(t))
    records["infinity"] = local_type(polynomial_pairs(block_frame.tolist()),"infinity")
    fixed_sum = commuting_sum = 0
    for row in records.values():
        parts = {c:d["jordan_blocks"] for c,d in row["details"].items()}
        assert sum(sum(blocks) for blocks in parts.values())==11
        fixed_sum += len(parts.get('0',[]))
        commuting_sum += sum(min(a,b) for blocks in parts.values() for a in blocks for b in blocks)
    assert (fixed_sum,commuting_sum)==(87,858)
    return {"source_SHA256":hashlib.sha256(path.read_bytes()).hexdigest(),
            "local_types":records,"sum_fixed_dimensions":fixed_sum,
            "sum_endomorphism_fixed_dimensions":commuting_sum}


if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('source',type=Path,nargs='?',
                        default=HERE.parent/'rank-three-elliptic-character/source/B11_polynomial_gauge.json')
    parser.add_argument('--output',type=Path)
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError('Run with Python assertions enabled')
    text = json.dumps(run(args.source),indent=2)+'\n'
    if args.output:
        args.output.write_text(text,encoding='utf-8')
    print(text,end='')
