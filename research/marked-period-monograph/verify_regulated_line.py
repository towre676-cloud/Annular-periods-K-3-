"""Regularize the complete original crossed-box connection on eta=s+2t=0 at generic d.

Optionally export the derived 65-state connection via --frame. The default only
prints an exact replay receipt; the 1,046 entries can be regenerated in seconds.
"""
import argparse
from functools import lru_cache
import hashlib
import json
import lzma
from pathlib import Path
from flint import fmpq_mpoly, fmpq_mpoly_ctx
CTX = fmpq_mpoly_ctx.get(('s', 't', 'd'))
S, T, D = CTX.gens()
ONE, ZERO = (CTX.constant(1), CTX.constant(0))

class Rat:
    """Exact fraction with reduced numerator and monic denominator."""

    def __init__(self, p=0, q=1):
        if isinstance(p, Rat):
            self.p, self.q = (p.p, p.q)
            return
        p = p if isinstance(p, fmpq_mpoly) else CTX.constant(p)
        q = q if isinstance(q, fmpq_mpoly) else CTX.constant(q)
        if not q:
            raise ZeroDivisionError
        g = p.gcd(q)
        p, q = (p // g, q // g)
        c = q.leading_coefficient()
        self.p, self.q = (p / c, q / c)

    def __bool__(self):
        return bool(self.p)

    def __add__(self, x):
        x = Rat(x)
        return Rat(self.p * x.q + self.q * x.p, self.q * x.q)
    __radd__ = __add__

    def __mul__(self, x):
        x = Rat(x)
        return Rat(self.p * x.p, self.q * x.q)
    __rmul__ = __mul__

    def __truediv__(self, x):
        x = Rat(x)
        return Rat(self.p * x.q, self.q * x.p)

    def derivative(self, k):
        return Rat(self.p.derivative(k) * self.q - self.p * self.q.derivative(k), self.q ** 2)

@lru_cache(maxsize=4096)
def coefficients(raw, order):
    p = fmpq_mpoly(raw.replace('**', '^'), CTX)
    out = [p.compose(S, -S / 2, D)]
    for k in range(1, order + 1):
        p = p.derivative('t') / k
        out.append(p.compose(S, -S / 2, D))
    return out

def jets(e):
    """Extract the Laurent coefficients in eta about t=-s/2, allowing a simple pole."""
    num, _, den = e.partition(')/(')
    num = num[1:]
    den = den[:-1]
    q0, q1, q2, q3 = coefficients(den, 3)
    if q0:
        p0, p1 = coefficients(num, 1)
        return [Rat(), Rat(p0, q0), Rat(p1 * q0 - p0 * q1, 2 * q0 * q0)]
    p0, p1, p2 = coefficients(num, 2)
    return [Rat(2 * p0, q1), Rat(p1 * q1 - p0 * q2, q1 * q1), Rat(p2 * q1 * q1 - p1 * q2 * q1 + p0 * (q2 ** 2 - q3 * q1), 2 * q1 ** 3)]

def add(A, B, sg=1):
    C = dict(A)
    for k, b in B.items():
        v = C.get(k, Rat()) + sg * b
        if v:
            C[k] = v
        elif k in C:
            del C[k]
    return C

def mm(A, B):
    """Sparse multiplication over the two-variable rational function field."""
    C = {}
    by = {}
    for (i, j), v in B.items():
        by.setdefault(i, []).append((j, v))
    for (i, k), v in A.items():
        for j, w in by.get(k, []):
            C[i, j] = C.get((i, j), Rat()) + v * w
    return {k: v for k, v in C.items() if v}

def run(frame=None):
    from verify_physical_hecke import DIGEST
    path = Path(__file__).resolve().parent.parent / 'uncut-threshold-source' / 'connection.json.xz'
    raw = lzma.decompress(path.read_bytes())
    assert hashlib.sha256(raw).hexdigest() == DIGEST
    data = json.loads(raw)
    E = {}
    for coord, entries in data['sparse_matrices'].items():
        E[coord] = [{} for k in range(3)]
        for ii, (i, j, f, degree) in enumerate(entries):
            for v, C in zip(jets(f), E[coord]):
                if v:
                    C[i, j] = v
    I = {(i, i): Rat(1) for i in range(65)}
    B = [add(ss, {k: v / 2 for k, v in tt.items()}, -1) for ss, tt in zip(E['s'], E['t'])]
    R = {k: v / 2 for k, v in E['t'][0].items()}
    C0 = {k: v / 2 for k, v in E['t'][1].items()}
    P = add(I, R, -1)
    checks = {'projector': add(mm(R, R), R, -1), 'tangent_pole': mm(B[0], P), 'normal_resonance': mm(mm(R, C0), P)}
    DR = {k: v.derivative('s') for k, v in R.items()}
    X = add(add(mm(B[1], P), mm(B[0], R)), DR)
    checks['tangent_resonance'] = mm(R, X)
    assert not any(checks.values())
    At = add(add(mm(P, X), mm(R, add(mm(B[2], P), mm(B[1], R)))), mm(R, DR), -1)
    from verify_physical_hecke import DIGEST
    assert len(At) == 1046 and len(R) == 191
    trace = sum((r for (i, j), r in R.items() if i == j), Rat())
    assert trace.p == 2 * trace.q
    ser = lambda m: [[i, j, str(v.p), str(v.q)] for (i, j), v in m.items()]
    text = json.dumps({'R': ser(R), 'A': ser(At), 'checks': {k: len(v) for k, v in checks.items()}}, separators=(',', ':'))
    digest = hashlib.sha256(text.encode()).hexdigest()
    assert digest == '931e156ecc6e0ad350bb294fdb6f5b9573d81cad89a46d282fd0c9b10093626b'
    retained = path.parent / 'regulated_line.json.xz'
    assert hashlib.sha256(lzma.decompress(retained.read_bytes())).hexdigest() == digest
    if frame:
        frame.write_text(text)
    return {'original_connection_sha256': DIGEST, 'regulated_line_sha256': digest, 'variables': ['s', 'd'], 'projector_rank': 2, 'projector_nonzero_entries': len(R), 'regulated_line_nonzero_entries': len(At), 'vanishing_residual_counts': {k: len(v) for k, v in checks.items()}}
if __name__ == '__main__':
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--output', type=Path)
    cli.add_argument('--frame', type=Path)
    a = cli.parse_args()
    result = json.dumps(run(a.frame), indent=2) + '\n'
    if a.output:
        a.output.write_text(result)
    else:
        print(result, end='')
