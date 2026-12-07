"""Replay the physical node theorem over Q(d), reading only JSON from package 7.

Usage: python verify_physical_hecke.py [source] [--output receipt.json]
Requires python-flint >= 0.7. Source code from the ZIP is never executed.
"""
import argparse
from collections import Counter
from functools import lru_cache
import hashlib
import lzma
import json
from pathlib import Path
import zipfile

from flint import fmpq, fmpq_mpoly, fmpq_mpoly_ctx

CTX = fmpq_mpoly_ctx.get(('s', 't', 'd'))
S, T, D = CTX.gens()
ONE = CTX.constant(1)
ZERO = CTX.constant(0)
MEMBER = 'arc/recovered-research/annular-periods/physics/uncut_two_parameter/connection.json'
DIGEST = 'c03918ad6a42b64d7bbd6846e27f4841a3c59c05bb3d8785f7f2ad51a9c2a7bc'


class Fraction:
    """Small fraction in Q(d); the polynomial context also tracks the other variables."""
    def __init__(self, p=ZERO, q=ONE):
        if not q:
            raise ZeroDivisionError
        g = p.gcd(q)
        self.p, self.q = p // g, q // g

    def __bool__(self):
        return bool(self.p)

    def __add__(self, other):
        return Fraction(self.p * other.q + other.p * self.q, self.q * other.q)

    def __sub__(self, other):
        return Fraction(self.p * other.q - other.p * self.q, self.q * other.q)

    def __mul__(self, other):
        return Fraction(self.p * other.p, self.q * other.q)

    def __truediv__(self, other):
        return Fraction(self.p * other.q, self.q * other.p)


Z = Fraction()


def coeff_strings(expression):
    before, separator, after = expression.partition(')/(')
    assert separator and before.startswith('(') and after.endswith(')')
    return before[1:], after[:-1]


@lru_cache(maxsize=150)
def polynomial(source):
    return fmpq_mpoly(source.replace('**', '^'), CTX)


def census(matrices):
    equations = [S + 2*T, S*S*T - 9*S*S + S*T*T - 12*S*T - 4*T*T,
                 S*S*T - S*S + S*T*T + 4*S*T - 4*T*T, 3*S*S + S*T*T - 4*S*T - 4*T*T]
    @lru_cache(maxsize=None)
    def orders(raw):
        p = polynomial(raw)
        result = []
        for eq in equations:
            order = 0
            while True:
                q, r = divmod(p, eq)
                if r:
                    break
                p, order = q, order + 1
            result.append(order)
        assert p(-16, 8, 4), 'unaccounted polar component at the corner'
        return tuple(result)
    by_matrix = Counter()
    for direction, entries in matrices.items():
        for i, _, function, _ in entries:
            pattern = orders(coeff_strings(function)[1])
            if i < 60:
                assert not any(pattern[1:])
            by_matrix[direction, pattern] += 1
    assert set(eq for i in range(4) for (_, p), n in by_matrix.items() if n and p[i] for eq in [i]) == set(range(4))
    return {'factors': [str(e) for e in equations], 'distinct_denominators': orders.cache_info().currsize,
            'patterns': [[direction, list(pattern), count] for (direction, pattern), count in sorted(by_matrix.items())]}


def transverse(entries, s0, t0, projector):
    at = {'s': s0, 't': t0}
    @lru_cache(maxsize=None)
    def jet(raw, degree):
        p = polynomial(raw)
        values = [p.subs(at)]
        for k in range(1, degree + 1):
            p = p.derivative('t') / k
            values.append(p.subs(at))
        return values
    residue, regular = {}, {}
    for i, j, expr, _ in entries:
        num, den = coeff_strings(expr)
        q0, q1, q2 = jet(den, 2)
        if q0:
            if projector:
                regular[i, j] = Fraction(jet(num, 0)[0], q0)
            continue
        assert q1, 'source connection has a higher pole'
        p0, p1 = jet(num, 1)
        assert p0
        residue[i, j] = Fraction(p0, q1)
        if projector:
            regular[i, j] = Fraction(p1*q1 - p0*q2, q1*q1)
    i0, j0 = next(iter(residue))
    u = [residue.get((i, j0), Z) / residue[i0, j0] for i in range(65)]
    v = [residue.get((i0, j), Z) for j in range(65)]
    assert all(not (residue.get((i,j), Z) - u[i]*v[j]) for i in range(65) for j in range(65))
    target = ONE if projector else D - 5
    assert not (sum((v[j]*u[j] for j in range(65)), Z) - Fraction(target))
    if projector:
        vA = [sum((v[i]*regular.get((i,j), Z) for i in range(65)), Z) for j in range(65)]
        scalar = sum((vA[i]*u[i] for i in range(65)), Z)
        assert all(not (vA[j] - scalar*v[j]) for j in range(65)), 'nonzero resonance'
    else:
        assert {i for i, _ in residue} == {64}
    return {'point':[str(s0),str(t0)], 'polar_entries':len(residue), 'residue_rank':1,
            'residue_trace':str(target), 'no_log_covector_components_verified':65 if projector else 0}


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('archive', nargs='?', default=Path(__file__).resolve().parent.parent/'uncut-threshold-source'/'connection.json.xz', type=Path)
    cli.add_argument('--output', type=Path)
    args = cli.parse_args()
    if args.archive.suffix == '.xz':
        source = lzma.decompress(args.archive.read_bytes())
    else:
        with zipfile.ZipFile(args.archive) as archive:
            source = archive.read(MEMBER)
    assert hashlib.sha256(source).hexdigest() == DIGEST
    matrices = json.loads(source)['sparse_matrices']
    receipt = {'source_member':MEMBER,'sha256':DIGEST,'entry_counts':{k:len(v) for k,v in matrices.items()},
               'lower_entries':sum(i < 60 for entries in matrices.values() for i,_,_,_ in entries),
               'corner':census(matrices),'meridians':[]}
    for a, b, is_projector in [(fmpq(27,4), fmpq(27,44), False),
                                (fmpq(27,4), fmpq(-81,11), False),
                                (fmpq(7,3), fmpq(7,5), True)]:
        receipt['meridians'].append(transverse(matrices['t'],a,b,is_projector))
    result = json.dumps(receipt, indent=2) + '\n'
    if args.output:
        args.output.write_text(result)
    else:
        print(result,end='')


if __name__ == '__main__':
    main()
