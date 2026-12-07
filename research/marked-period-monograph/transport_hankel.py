#!/usr/bin/env python3
"""Certified B11 monodromy moments in the two rank-one meridian marking.

Implementation uses partial fractions, adaptive subdivision of rational complex
segments and a Cauchy remainder bound for each new local fundamental matrix.
"""
import argparse, json, hashlib,itertools
from functools import lru_cache
from pathlib import Path
from fractions import Fraction
import math
import sympy as sp
from flint import acb, acb_mat, arb, ctx, fmpq
from verify_gluing import transformed_source, s
from verify_rank_seven import source_frame
from verify_marked_anchor import certificate as physical_anchor

HERE = Path(__file__).resolve().parent


def ball(q):
    return arb(fmpq(int(q.p),int(q.q)))


def eye(n):
    return acb_mat([[int(i==j) for j in range(n)] for i in range(n)])


def build_terms(src):
    N,T,C,_=transformed_source(src)
    B=N.row_join(sp.zeros(7,4)).col_join(C.row_join(T))
    to_flux=sp.diag(1,(s-1)*(s-9),1,(s+1)*(s+9),1,1,1,1,1,1,1)
    B=((to_flux.diff(s)+to_flux*B)*to_flux.inv()).applyfunc(sp.factor)
    scales=[1,8,10**4,8*10**4,10**7,10**7,10**7,10**4,10**7,10**10,10**10]
    B=sp.diag(*[sp.Rational(1,c) for c in scales])*B*sp.diag(*scales)
    rs={}
    for i in range(11):
        for j in range(11):
            if not B[i,j]:continue
            for term in sp.Add.make_args(sp.apart(B[i,j],s)):
                n,d=sp.fraction(term)
                if d.has(s):
                    poly=sp.Poly(d,s);pks=sp.ground_roots(poly);assert len(pks)==1
                    a,l=next(iter(pks.items()));assert int(l)==poly.degree()
                    key=(int(a),int(l));coef=n/poly.LC()
                else:
                    P=sp.Poly(term,s);assert len(P.terms())==1
                    (k,),coef=P.terms()[0];key=('poly',int(k))
                assert coef.is_Rational
                rs.setdefault(key,sp.zeros(11))[i,j]+=coef
    # Independently rebuild each input rational entry.
    recon=sp.zeros(11)
    for (a,k),r in rs.items():recon+=r*(s**k if a=='poly' else 1/(s-a)**k)
    assert (recon-B).applyfunc(sp.cancel)==sp.zeros(11)
    return {key:(acb_mat([[ball(v) for v in row] for row in R.tolist()]),
                 ball(max(sum(abs(r) for r in R.row(i)) for i in range(11)))) for key,R in rs.items()}


def cont(terms,order,goal_bits):
    poles=sorted(set(a for a,k in terms if a!='poly'))
    pole_terms={a:[terms.get((a,k)) for k in range(1,max(k for aa,k in terms if aa==a)+1)] for a in poles}
    poly={k:v for (a,k),v in terms.items() if a=='poly'}
    n=11;I=eye(n);zero=acb_mat(n,n);steps=0
    def point(a):return acb(fmpq(a[0].numerator,a[0].denominator),fmpq(a[1].numerator,a[1].denominator))
    @lru_cache(maxsize=None)
    def segment(a,b):
        nonlocal steps
        z=point(a);h=point(b)-z
        distances={p:abs(z-p) for p in poles}; radius=min(distances.values())/2
        ratio=abs(h)/radius
        def split():
            mid=tuple((a[i]+b[i])/2 for i in range(2))
            return segment(mid,b)*segment(a,mid)
        if not ratio<arb('0.4'):return split()
        major=sum(v[1]*(abs(z)+radius)**k for k,v in poly.items())
        major+=sum(term[1]/(distances[p]-radius)**k for p,rlist in pole_terms.items()
                   for k,term in enumerate(rlist,1) if term)
        # Choose a radius no larger than the pole distance, reducing it if its
        # growth estimate is too pessimistic at this step length.
        tail=(radius*major).exp()*ratio**(order+1)/(1-ratio)
        if not tail<arb(2)**(-goal_bits):return split()
        total=I;current=I
        old={p:[zero]*len(values) for p,values in pole_terms.items()}; inv={p:1/(z-p) for p in poles}
        degree=max(poly.keys(),default=0)
        poly_jets=[sum((term[0]*(math.comb(k,j)*z**(k-j)*h**j) for k,term in poly.items() if k>=j),zero) for j in range(degree+1)]
        history=[zero]*degree
        for d in range(order):
            rhs=zero
            history=[current]+history[:degree]
            for R,Y in zip(poly_jets,history):rhs=rhs+R*Y
            for p,values in pole_terms.items():
                carry=current
                for k,term in enumerate(values):
                    carry=(carry-h*old[p][k])*inv[p]
                    old[p][k]=carry
                    if term:rhs=rhs+term[0]*carry
            current=rhs*(h/(d+1))
            total=total+current
        err=acb(arb(0,tail.upper()),arb(0,tail.upper()))
        steps+=1
        return total+acb_mat(n,n,[err]*(n*n))
    base=(Fraction(0),Fraction(3))
    def meridian(p):
        # Top, left, bottom, right, top traces a positive meridian.
        radius=Fraction(1,4) if p in (-1,0,1) else Fraction(3,4)
        a=Fraction(p); top=(a,radius)
        polyline=[top,(a-radius,Fraction(0)),(a,-radius),(a+radius,Fraction(0)),top]
        stem=segment(base,top);circle=I
        for s0,s1 in zip(polyline,polyline[1:]):circle=segment(s0,s1)*circle
        return stem.solve(circle*stem)
    return meridian,lambda:steps


INPUT_WORDS = [(),(-12,),(-1,),(0,),(4,),(9,),(-16,-12),(-9,-1),(-4,-1),(0,-1),(0,0)]
OUTPUT_WORDS = [(),(-12,),(-9,),(-4,),(-1,),(0,),(4,),(9,),(-12,0),(-12,1),(-4,4)]


def get_vectors(matrices,column,row):
    cols,rows=[],[]
    for word in INPUT_WORDS:
        value=column
        for g in reversed(word):
            value=matrices[g]*value
        cols.append(value)
    for word in OUTPUT_WORDS:
        value=row
        for g in word:
            value=value*matrices[g]
        rows.append(value)
    return cols,rows


def exact_fingerprint(path):
    data=json.loads(path.read_text())
    m={int(k):sp.Matrix(v).applyfunc(sp.Integer).T for k,v in data['rho'].items()}
    n=m[1]-sp.eye(11);l=m[-16]-sp.eye(11)
    assert n.rank()==l.rank()==1
    u=n.columnspace()[0];w=l.rowspace()[0]
    baseline=(w*m[9]*u)[0]
    cols,rows=get_vectors(m,u,w)
    L=sp.Matrix.hstack(*cols);R=sp.Matrix.vstack(*rows)
    H=R*L/baseline
    assert H.det()==-sp.Rational(64,27)
    return L,{0:H,**{'m'+str(k):R*a*L/baseline for k,a in m.items()}},m


def working_frame_at_basepoint():
    """Exact rational coordinate gauge from original B11 to the transported flux frame."""
    reorder=[0,2,3,4,6,7,8,1,5,9,10]
    perm=sp.eye(11).extract(reorder,list(range(11)))
    source_scale=sp.diag(1,1/((s-1)*(s-9)),1,1/((s+1)*(s+9)),1,1,1)
    source_shear=sp.eye(7);source_shear[6,3]=-(s+9)/60
    source=source_shear*source_scale*source_frame()
    target=sp.diag(sp.eye(2),sp.Matrix([[-s/4,0],[s*(4-s)/128,1/s]]))
    H=sp.zeros(4,7);H[1,6]=-(5*s+4)/(s*(s+4))
    change=source.row_join(sp.zeros(7,4)).col_join((-H*source).row_join(target))*perm
    flux=sp.diag(1,(s-1)*(s-9),1,(s+1)*(s+9),1,1,1,1,1,1,1)
    scales=[1,8,10**4,8*10**4,10**7,10**7,10**7,10**4,10**7,10**10,10**10]
    matrix=(sp.diag(*[sp.Rational(1,k) for k in scales])*flux*change).subs(s,3*sp.I)
    return acb_mat([[acb(ball(sp.re(z).expand().simplify()),ball(sp.im(z).expand().simplify())) for z in row] for row in matrix.tolist()])


def run(src,candidate,anchor_inputs,order=190,bits=175,precision=440):
    anchor=physical_anchor(anchor_inputs)
    denominator=anchor['integer_anchor_after_contour_theorem']
    ctx.prec=precision
    terms=build_terms(src)
    merge,stats=cont(terms,order,bits)
    candidate_columns,exact,proposed=exact_fingerprint(candidate)
    ms={}
    for p in sorted(proposed):
        ms[p]=merge(p)
    identity=eye(11);n=ms[1]-identity;ell=ms[-16]-identity
    _,i=max(itertools.product(range(11),repeat=2),key=lambda ij:float(abs(n[ij]).upper()))
    j,_=max(itertools.product(range(11),repeat=2),key=lambda ij:float(abs(ell[ij]).upper()))
    i_anchor,j_anchor=i,j
    u=acb_mat(11,1,[n[k,i] for k in range(11)]);w=acb_mat(1,11,[ell[j,k] for k in range(11)])
    baseline=(w*ms[9]*u)[0,0]
    assert not baseline.contains(0)
    cols,rows=get_vectors(ms,u,w)
    left=acb_mat([[cols[j][i,0] for j in range(11)] for i in range(11)])
    right=acb_mat([[rows[i][0,j] for j in range(11)] for i in range(11)])
    hs={0:(right*left)/baseline,**{'m'+str(k):(right*m*left)/baseline for k,m in ms.items()}}
    worst=arb(0);total=0;windows={}
    for key,matrix in hs.items():
        bound=arb(0)
        for i,j in itertools.product(range(11),repeat=2):
            assert (denominator*exact[key][i,j]).is_Integer
            val=ball(exact[key][i,j]);z=matrix[i,j]
            if not z.contains(acb(val)):
                raise ArithmeticError(f'Candidate mismatch at {key}:{i},{j}: {z} vs {val}')
            local=abs(z-val).upper()
            if local>bound:bound=local
            total+=1
        windows[str(key)]=str(bound)
        if bound>worst:worst=bound
    determinant=hs[0].det();assert not determinant.contains(0)
    assert worst<arb('1e-15') and worst<arb(1)/(2*denominator),worst
    candidate_cols=acb_mat([[ball(v) for v in row] for row in candidate_columns.tolist()])
    conjugator=left*candidate_cols.inv()
    assert not conjugator.det().contains(0)
    for k,actual in ms.items():
        candidate_matrix=acb_mat([[ball(v) for v in row] for row in proposed[k].tolist()])
        residual=actual*conjugator-conjugator*candidate_matrix
        assert all(residual[i,j].contains(0) for i,j in itertools.product(range(11),repeat=2))
    original_conjugator=working_frame_at_basepoint().solve(conjugator)
    assert not original_conjugator.det().contains(0)
    return {'source_SHA256':hashlib.sha256(src.read_bytes()).hexdigest(),
            'candidate_SHA256':hashlib.sha256(candidate.read_bytes()).hexdigest(),
            'basepoint':'3i','meridians':'straight upper-half-plane stem to top of CCW diamond',
            'taylor_order':order,'precision_bits':precision,'local_tail_bits':bits,'steps':stats(),
            'input_words':INPUT_WORDS,'output_words':OUTPUT_WORDS,'baseline':'N_-16 M_9 N_1',
            'rational_candidate_H_determinant':'-64/27','actual_determinant_enclosure':str(determinant),
            'comparisons':total,'worst_absolute_discrepancy_bound':str(worst),
            'per_matrix_bounds':windows, 'exact_identification_uses_all_history_contour_theorem':True,
            'physical_reference_integral':anchor,'input_column_zero_based':i_anchor,'output_row_zero_based':j_anchor,
            'conjugator_convention':'original B11 fundamental matrix at 3i; original monodromy times C equals C times transposed archived integer matrix',
            'original_frame_conjugator_balls':[[original_conjugator[i,j].str(40) for j in range(11)] for i in range(11)]}


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('source',type=Path,nargs='?',default=HERE.parent/'rank-three-elliptic-character/source/B11_polynomial_gauge.json')
    parser.add_argument('candidate',type=Path,nargs='?',default=HERE.parent/'uncut-threshold-source/integer_rep.json')
    parser.add_argument('--anchor-inputs',type=Path,default=HERE/'certificates/marked_anchor_inputs.json.xz')
    parser.add_argument('--output',type=Path)
    args=parser.parse_args()
    if not __debug__:
        raise RuntimeError('Run with Python assertions enabled')
    body=json.dumps(run(args.source,args.candidate,args.anchor_inputs),indent=2)+'\n'
    if args.output:
        args.output.write_text(body,encoding='utf-8')
    print(body,end='')
