#!/usr/bin/env python3
"""Compute the first-principal congruence kernels of the marked integral monodromy."""
import argparse
from hashlib import sha256
import json
from math import prod
from pathlib import Path
from flint import nmod_mat
from verify_integral_order import N, small_orbit_basis

HERE=Path(__file__).resolve().parent


class KernelSpan:
    """Incremental exact elimination on F_2^121 or F_3^121 using two bit planes."""
    def __init__(self,prime,identity):
        self.prime=prime
        self.identity=identity
        self.pivots={}
        self.group_elements=[]

    def record(self,matrix):
        if matrix==self.identity:
            return
        cells=[int(x) for x in (matrix-self.identity).entries()]
        assert all(x%self.prime==0 for x in cells)
        cells=[x//self.prime for x in cells]
        ones=sum(1<<j for j,a in enumerate(cells) if a==1)
        twos=sum(1<<j for j,a in enumerate(cells) if a==2)
        while ones|twos:
            pivot=(ones|twos)&-(ones|twos)
            if pivot not in self.pivots:
                self.pivots[pivot]=(twos,ones) if twos&pivot else (ones,twos)
                self.group_elements.append(matrix)
                return
            a,b=self.pivots[pivot]
            if self.prime==2:
                ones ^= a
                continue
            # Add a scalar multiple that cancels the leading ternary digit.
            if ones&pivot:
                a,b=b,a
            ones,twos=((ones&~(a|b))|(~(ones|twos)&a)|(twos&b),
                       (twos&~(a|b))|(~(ones|twos)&b)|(ones&a))

    def exponent(self):
        return len(self.pivots)


def certificate(matrices,p):
    q=p*p
    generators=[nmod_mat([[int(v) for v in row] for row in a],q).transpose() for a in matrices]
    identity=nmod_mat([[int(i==j) for j in range(N)] for i in range(N)],q)
    def change_modulus(matrix,modulus):
        return nmod_mat(N,N,[int(z) for z in matrix.entries()],modulus)
    def inverse(matrix):
        # One Newton step upgrades the inverse modulo p to modulo p^2.
        approximate=change_modulus(change_modulus(matrix,p).inv(),q)
        return approximate*(identity+identity-matrix*approximate)
    basis=change_modulus(small_orbit_basis([change_modulus(g,p) for g in generators],p),q)
    inverse_basis=inverse(basis)
    generators=[inverse_basis*g*basis for g in generators]
    conjugators=[(g,inverse(g)) for g in generators]
    def reduction_column(matrix,j):
        return tuple(int(matrix[i,j])%p for i in range(N))
    standard=[reduction_column(identity,i) for i in range(N)]
    orbit_sizes=[]
    dimensions=[]
    kernel=KernelSpan(p,identity)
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
        dimensions.append(kernel.exponent())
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
    dimensions.append(kernel.exponent())
    # Iterating a list includes newly independent conjugates appended by record.
    for h in kernel.group_elements:
        for g,ig in conjugators:
            kernel.record(g*h*ig)
    dimension=kernel.exponent()
    assert dimension=={2:32,3:44}[p]
    expected_prime_order={2:2**21,3:2**6*3**30}[p]
    assert prod(orbit_sizes)==expected_prime_order
    # Independent linear verification of the elimination, including all stored
    # basis vectors and their conjugates under every original generator.
    rows=[[int(v)//p for v in (h-identity).entries()] for h in kernel.group_elements]
    assert nmod_mat(rows,p).rank()==dimension
    for g,ig in conjugators:
        conjugates=[[int(v)//p for v in (g*h*ig-identity).entries()] for h in kernel.group_elements]
        assert nmod_mat(rows+conjugates,p).rank()==dimension
    return {'prime':p,'modulus':q,'reduced_group_order':expected_prime_order,'mod_p_squared_group_order':expected_prime_order*p**dimension,
            'kernel_dimension':dimension,'partial_kernel_dimensions_before_normal_closure':dimensions,
            'reduced_orbit_sizes':orbit_sizes,
            'kernel_basis_in_adapted_coordinates_base_p_row_major':[str(sum(v*p**j for j,v in enumerate(row))) for row in rows]}


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('candidate',type=Path,nargs='?',default=HERE.parent/'uncut-threshold-source/integer_rep.json')
    parser.add_argument('--output',type=Path)
    args=parser.parse_args()
    if not __debug__:
        raise RuntimeError('Run with assertions enabled')
    matrices=json.loads(args.candidate.read_text())['rho'].values()
    receipt={'source_sha256':sha256(args.candidate.read_bytes()).hexdigest(),
             'first_principal_layers':{str(p):certificate(matrices,p) for p in (2,3)}}
    body=json.dumps(receipt,indent=2)+'\n'
    if args.output:
        args.output.write_text(body)
    print(body,end='')
