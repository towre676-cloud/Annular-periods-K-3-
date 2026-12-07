#!/usr/bin/env python3
"""Compute the integral enveloping order and the two exceptional-prime group orders."""
import argparse
from collections import Counter
from hashlib import sha256
import json
from pathlib import Path
from flint import fmpz_mat, nmod_mat

HERE = Path(__file__).resolve().parent
N = 11


def integral_order(generators):
    identity = fmpz_mat([[int(i==j) for j in range(N)] for i in range(N)])
    basis = [identity]
    previous = None
    smith_history = []
    for depth in range(7):
        products = [g*b for b in basis for g in generators] if depth else []
        hermite = fmpz_mat([b.entries() for b in basis+products]).hnf()
        rows = [row for row in hermite.tolist() if any(row)]
        hermite = fmpz_mat(rows)
        smith = hermite.snf()
        indices = [int(smith[i,i]) for i in range(len(rows))]
        smith_history.append(dict(sorted(Counter(indices).items())))
        if hermite==previous:
            break
        basis = [fmpz_mat(N,N,row) for row in rows]
        previous = hermite
    else:
        raise ArithmeticError('The enveloping order did not stabilize')
    assert depth==4
    assert smith_history[-1]=={1:24,2:13,6:3,12:8,24:3,72:2,144:2}
    return {'smith_by_word_length':smith_history, 'stable_from_length':depth-1,
            'rank':len(indices),'saturation_index':2**55*3**22,'saturation_exponent':indices[-1],
            'image_dimensions_mod_2_and_3':[sum(d%p!=0 for d in indices) for p in (2,3)]}


def small_orbit_basis(generators, p):
    # Base-p coordinate expansions of short vector orbits. Only the resulting
    # basis property is needed; correctness does not assume their minimality.
    seeds = {2:[128,512,1024,79,256,16,48,8,12,2,1],
             3:[59049,3689,45,9,7297,7549,6564,1222,90,1]}[p]
    chosen = []
    for seed in seeds:
        vector = nmod_mat(N,1,[(seed//p**i)%p for i in range(N)],p)
        for new_point in [vector]+[g*vector for g in generators]:
            enlarged = chosen+[new_point.entries()]
            if nmod_mat(enlarged,p).rank()>len(chosen):
                chosen = enlarged
    if len(chosen)!=N:
        raise ArithmeticError('The prescribed faithful vector base failed')
    return nmod_mat(chosen,p).transpose()


def final_affine_order(generators,p):
    # A matrix fixing the first ten basis vectors has last column (v,c).
    # The translations from c=1, and the differences within c=-1, span its
    # additive kernel in F_p^10. The scalar quotient has order one or two.
    columns = [tuple(g[i,N-1] for i in range(N)) for g in generators]
    negative = [c for c in columns if p==3 and c[-1]==2]
    translations = [c[:-1] for c in columns if c[-1]==1]
    if negative:
        reference = negative[0][:-1]
        translations += [tuple(x-y for x,y in zip(c[:-1],reference)) for c in negative]
    dimension = nmod_mat(translations,p).rank() if translations else 0
    return p**dimension * (2 if negative else 1)


def stabilizer_order(integral_generators,p):
    generators = [nmod_mat(g.tolist(),p) for g in integral_generators]
    basis = small_orbit_basis(generators,p)
    basis_inverse = basis.inv()
    generators = [basis_inverse*g*basis for g in generators]
    identity = nmod_mat([[int(i==j) for j in range(N)] for i in range(N)],p)
    def column(m,j):
        return tuple(m[k,j] for k in range(N))
    standards = [column(identity,j) for j in range(N)]
    orbit_sizes = []
    generator_counts = []
    for i in range(N):
        generator_counts.append(len(generators))
        if i==N-1:
            orbit_sizes.append(final_affine_order(generators,p))
            break
        orbit = {standards[i]:(identity,identity)}
        queue = [standards[i]]
        for v in queue:
            lift = orbit[v][0]
            for g in generators:
                trial = g*lift
                image = column(trial,i)
                if image not in orbit:
                    orbit[image] = (trial,trial.inv())
                    queue.append(image)
        orbit_sizes.append(len(orbit))
        reps = [{} for _ in range(N)]
        next_generators = []
        for lift,_ in orbit.values():
            for g in generators:
                trial = g*lift
                schreier = orbit[column(trial,i)][1]*trial
                for j in range(i+1,N):
                    image = column(schreier,j)
                    if image==standards[j]:
                        continue
                    if image not in reps[j]:
                        reps[j][image] = schreier.inv()
                        next_generators.append(schreier)
                        break
                    schreier = reps[j][image]*schreier
        generators = next_generators
    from math import prod
    order = prod(orbit_sizes)
    assert order=={2:2**21,3:2**6*3**30}[p]
    return {'order':order,'stabilizer_orbit_sizes':orbit_sizes,
            'generator_counts':generator_counts,'adapted_basis_columns':basis.tolist()}


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('candidate',type=Path,nargs='?',default=HERE.parent/'uncut-threshold-source/integer_rep.json')
    parser.add_argument('--output',type=Path)
    args=parser.parse_args()
    if not __debug__:
        raise RuntimeError('Run with assertions enabled')
    data=json.loads(args.candidate.read_text())
    rho=[fmpz_mat([[int(v) for v in row] for row in matrix]).transpose() for matrix in data['rho'].values()]
    receipt={'source_sha256':sha256(args.candidate.read_bytes()).hexdigest(),'integral_order':integral_order(rho),
             'marked_group_modulo_prime':{str(p):stabilizer_order(rho,p) for p in (2,3)}}
    body=json.dumps(receipt,indent=2,default=int)+'\n'
    if args.output:
        args.output.write_text(body)
    print(body,end='')
