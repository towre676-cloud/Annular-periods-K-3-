#!/usr/bin/env python3
"""Certify the stable principal-congruence conductors at two and three."""
import argparse
from hashlib import sha256
import json
from math import prod
from pathlib import Path
from flint import nmod_mat
from verify_integral_order import N, small_orbit_basis

HERE=Path(__file__).resolve().parent


class FilteredKernel:
    """Collect congruence-subgroup generators in row echelon order at each depth."""
    def __init__(self,p,levels,identity,inverse):
        self.p=p
        self.levels=levels
        self.identity=identity
        self.inverse=inverse
        self.pivots=[{} for _ in range(levels)]
        self.generators=[]

    def record(self,h):
        for depth in range(1,self.levels):
            if h==self.identity:
                return
            digits=[int(z) for z in (h-self.identity).entries()]
            scale=self.p**depth
            assert all(z%scale==0 for z in digits)
            digits=[(z//scale)%self.p for z in digits]
            ones=sum(1<<j for j,v in enumerate(digits) if v==1)
            twos=sum(1<<j for j,v in enumerate(digits) if v==2)
            table=self.pivots[depth]
            while ones|twos:
                pivot=(ones|twos)&-(ones|twos)
                twice=bool(twos&pivot)
                if pivot not in table:
                    if twice:
                        h=self.inverse(h)
                        ones,twos=twos,ones
                    ih=self.inverse(h)
                    table[pivot]=(ones,twos,ih,ih*ih)
                    self.generators.append((depth,h,ih))
                    return
                a,b,inverse_once,inverse_twice=table[pivot]
                h=(inverse_twice if twice else inverse_once)*h
                if self.p==2:
                    ones ^= a
                    continue
                if not twice:
                    a,b=b,a
                ones,twos=((ones&~(a|b))|(~(ones|twos)&a)|(twos&b),
                           (twos&~(a|b))|(~(ones|twos)&b)|(ones&a))
        assert h==self.identity

    def dimensions(self):
        return [len(row) for row in self.pivots[1:]]


def certificate(matrices,p):
    levels={2:5,3:3}[p]
    q=p**levels
    generators=[nmod_mat([[int(v) for v in row] for row in a],q).transpose() for a in matrices]
    identity=nmod_mat([[int(i==j) for j in range(N)] for i in range(N)],q)
    def change_modulus(matrix,modulus):
        return nmod_mat(N,N,[int(z) for z in matrix.entries()],modulus)
    def inverse(matrix):
        # One Newton step upgrades the inverse modulo p to modulo p^2.
        approximate=change_modulus(change_modulus(matrix,p).inv(),q)
        accuracy=1
        while accuracy<levels:
            approximate=approximate*(identity+identity-matrix*approximate)
            accuracy*=2
        return approximate
    basis=change_modulus(small_orbit_basis([change_modulus(g,p) for g in generators],p),q)
    inverse_basis=inverse(basis)
    generators=[inverse_basis*g*basis for g in generators]
    conjugators=[(g,inverse(g)) for g in generators]
    def reduction_column(matrix,j):
        return tuple(int(matrix[i,j])%p for i in range(N))
    standard=[reduction_column(identity,i) for i in range(N)]
    orbit_sizes=[]
    dimensions=[]
    kernel=FilteredKernel(p,levels,identity,inverse)
    for i in range(N-1):
        orbit={standard[i]:(identity,identity)}
        queue=[standard[i]]
        for point in queue:
            transporter=orbit[point][0]
            for g in generators:
                trial=g*transporter
                image=reduction_column(trial,i)
                if image not in orbit:
                    orbit[image]=(trial,inverse(trial))
                    queue.append(image)
        reps=[{} for _ in range(N)]
        new_generators=[]
        for transporter,_ in orbit.values():
            for g in generators:
                trial=g*transporter
                h=orbit[reduction_column(trial,i)][1]*trial
                for j in range(i+1,N):
                    image=reduction_column(h,j)
                    if image==standard[j]:
                        continue
                    if image not in reps[j]:
                        reps[j][image]=inverse(h)
                        new_generators.append(h)
                        break
                    h=reps[j][image]*h
                else:
                    kernel.record(h)
        orbit_sizes.append(len(orbit))
        dimensions.append(kernel.dimensions())
        generators=new_generators
    # The last reduced stabilizer is a translation group. Its presentation has
    # one p-power and pairwise commutator relations for a translation basis.
    translations={}
    for h in generators:
        assert reduction_column(h,N-1)[-1]==1
        for j in range(N-1):
            coefficient=int(h[j,N-1])%p
            if not coefficient:
                continue
            if j not in translations:
                rep=h if coefficient==1 else inverse(h)
                translations[j]=(rep,inverse(rep))
                break
            h=(translations[j][1]**coefficient)*h
        else:
            kernel.record(h)
    for g,ig in translations.values():
        kernel.record(g**p)
        for h,ih in translations.values():
            kernel.record(ig*ih*g*h)
    orbit_sizes.append(p**len(translations))
    dimensions.append(kernel.dimensions())
    # A pth power and a commutator move strictly deeper in the filtration.
    # Include every new generator and its pairwise and normal relations.
    for idx,(depth,h,ih) in enumerate(kernel.generators):
        if depth+1<levels:
            kernel.record(h**p)
        for other_depth,g,ig in kernel.generators[:idx]:
            if depth+other_depth<levels:
                kernel.record(ih*ig*h*g)
        for g,ig in conjugators:
            kernel.record(g*h*ig)
    bounds=kernel.dimensions()
    assert bounds[0]=={2:32,3:44}[p] and bounds[-1]==48
    assert prod(orbit_sizes)=={2:2**21,3:2**6*3**30}[p]
    # Independently verify the rank of all representatives at each actual level.
    for depth,count in enumerate(bounds,1):
        rows=[[int(z)//(p**depth)%p for z in (h-identity).entries()]
              for level,h,_ in kernel.generators if level==depth]
        assert nmod_mat(rows,p).rank()==count
    return {'prime':p,'modulus':q,'layer_dimensions':bounds,'conductor_exponent':bounds.index(48)+1,
            'prime_field_order':prod(orbit_sizes),'verified_order_at_stop':prod(orbit_sizes)*p**sum(bounds),
            'stagewise_ranks_before_normal_closure':dimensions}


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('candidate',type=Path,nargs='?',default=HERE.parent/'uncut-threshold-source/integer_rep.json')
    parser.add_argument('--output',type=Path)
    args=parser.parse_args()
    if not __debug__:
        raise RuntimeError('Run with assertions enabled')
    matrices=json.loads(args.candidate.read_text())['rho'].values()
    receipt={'source_sha256':sha256(args.candidate.read_bytes()).hexdigest(),
             'small_conductor_calculations':{str(p):certificate(matrices,p) for p in (2,3)}}
    body=json.dumps(receipt,indent=2)+'\n'
    if args.output:
        args.output.write_text(body)
    print(body,end='')
