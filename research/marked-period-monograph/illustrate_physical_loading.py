"""Midpoint investigation of the physical regulator loading.

This optional calculation uses exact rational Frobenius recursions and floating-point
DOP853 transport; its reported residuals are numerical comparisons. The default
computes the direct variational jet and ten finite-dimension cross-checks.
Dependencies: python-flint, SciPy, NumPy and mpmath.
"""
import argparse
import cmath
import hashlib
import json
import lzma
from pathlib import Path
from fractions import Fraction
import numpy as np
import mpmath as mp
from scipy.integrate import solve_ivp
from flint import fmpq, fmpq_mpoly_ctx, fmpq_mpoly, fmpq_poly, fmpq_mat
mp.mp.dps = 40
source = Path(__file__).resolve().parent.parent / 'uncut-threshold-source' / 'regulated_line.json.xz'
raw = lzma.decompress(source.read_bytes())
assert hashlib.sha256(raw).hexdigest() == '931e156ecc6e0ad350bb294fdb6f5b9573d81cad89a46d282fd0c9b10093626b'
J = json.loads(raw)
C = fmpq_mpoly_ctx.get(('s', 't', 'd'))
sf = fmpq_poly([0, 1])
sx = fmpq_poly([-9, 1])
h = fmpq_poly([9, 1])
s0 = -16 + 1.5j

def red(n, d):
    if not n:
        return (fmpq_poly(), fmpq_poly([1]))
    g = n.gcd(d)
    n = n // g
    d = d // g
    return (n / d.leading_coefficient(), d / d.leading_coefficient())

def propagate(entries, active_size, seed, h0, tolerance):
    """Use factored polynomial denominators and shifted charts along the upper connector."""
    pos = np.array([(i, j) for i, j, n, d in entries], int)
    nd = len(entries)
    fac = []
    fidx = {}
    fm = []
    units = []
    for i, j, n, d in entries:
        m = []
        unit, decomposition = d.factor()
        units.append(float(unit))
        for f, k in decomposition:
            key = tuple(f.coeffs())
            if key not in fidx:
                fidx[key] = len(fac)
                fac.append(f)
            m.append((fidx[key], k))
        fm.append(m)

    def polyarray(polys, center):
        ps = [f(fmpq_poly([center, 1])) for f in polys]
        v = np.zeros((max((f.degree() for f in ps)) + 1, len(ps)))
        for j, p in enumerate(ps):
            for k, c in enumerate(p.coeffs()):
                v[k, j] = float(c)
        return v
    charts = {c: (polyarray([n for i, j, n, d in entries], c), polyarray(fac, c)) for c in (9, -16, 0)}
    rows, columns = pos.T
    units = np.array(units)
    maxf = max((len(p) for p in fm))
    ix = np.zeros((nd, maxf), int)
    pw = np.zeros((nd, maxf), int)
    for j, m in enumerate(fm):
        for k, (idx, o) in enumerate(m):
            ix[j, k] = idx
            pw[j, k] = o

    def matfun(s):
        c = min(charts, key=lambda a: abs(s - a))
        num, fp = charts[c]
        z = s - c
        vals = np.polynomial.polynomial.polyval(z, num) / units / np.prod(np.polynomial.polynomial.polyval(z, fp)[ix] ** pw, axis=1)
        return vals

    def transport(seg, Y):
        for a, b in zip(seg[:-1], seg[1:]):
            delta = b - a

            def op(r, Y):
                v = matfun(a + delta * r) * Y[columns]
                out = np.zeros(active_size, complex)
                np.add.at(out, rows, v)
                return delta * out
            ans = solve_ivp(op, (0, 1), Y, method='DOP853', rtol=tolerance, atol=tolerance / 10)
            assert ans.success, ans.message
            Y = ans.y[:, -1]
        return Y
    yp = transport([9 + float(h0), 9.5, 9.5 + 6j, -16 + 6j, s0], seed)
    pts = [-16 + 1.5 * cmath.exp(1j * (np.pi / 2 + 2 * np.pi * i / 16)) for i in range(16)]
    pts[0] = s0
    pts += [s0]
    yc = transport(pts, yp) - yp
    return yc

def eva(p, x):
    return sum((mp.mpf(str(Fraction(str(c)).numerator)) / Fraction(str(c)).denominator * x ** i for i, c in enumerate(p.coeffs())), mp.mpc(0))

def physical_readout(y, positions, projector):
    return y[positions[60]] - sum((eva(n, s0) / eva(d, s0) * y[positions[j]] for j, (n, d) in projector.items() if j in positions), mp.mpc(0))

def direct_jet(tolerance):
    """Differentiate the connection, the selected Frobenius eigenspace and its normalization exactly."""

    def flp(p):
        d = p.subs({'d': 4}).to_dict()
        if not d:
            return fmpq_poly()
        vals = [fmpq(0)] * (max((i for i, _, _ in d)) + 1)
        for (i, j, k), v in d.items():
            assert not j and (not k)
            vals[i] = v
        return fmpq_poly(vals)

    def pair(n0, d0):
        n, d = (fmpq_mpoly(n0, C), fmpq_mpoly(d0, C))
        a, b = (flp(n), flp(d))
        return (red(a, b), red(-2 * (flp(n.derivative('d')) * b - a * flp(d.derivative('d'))), b * b))
    A = {}
    E = {}
    P = {}
    Pe = {}
    for i, j, n, d in J['A']:
        v = pair(n, d)
        for k, (w, (a, b)) in enumerate(zip((A, E), v)):
            if i == 64:
                a = a * sx
            if j == 64:
                b = b * sx
            if i == 64 and j == 64 and (not k):
                a = a * sx + b
                b = b * sx
            if a:
                w[i, j] = red(a, b)
    for i, j, n, d in J['R']:
        if i == 60:
            P[j], Pe[j] = pair(n, d)
    N = 18
    h0 = fmpq(1, 16)
    X = [fmpq_mat(65, 65) for _ in range(N + 1)]
    Xe = [fmpq_mat(65, 65) for _ in range(N + 1)]
    for w, xx in [(A, X), (E, Xe)]:
        for (i, j), (n, d) in w.items():
            a, b = red(n(h) * sf, d(h))
            assert b[0], (i, j, 'higher order in h')
            bb = b.coeffs()
            co = []
            for k in range(N + 1):
                co.append((a[k] - sum((bb[j0] * co[k - j0] for j0 in range(1, min(k + 1, len(bb)))), fmpq(0))) / b[0])
                xx[k][i, j] = co[-1]
    I = fmpq_mat([[fmpq(int(i == j)) for j in range(65)] for i in range(65)])
    R = X[0]
    Re = Xe[0]
    eq = R - I * 2
    sol, piv = eq.rref()
    free = [j for j in range(65) if j not in [next((k for k in range(65) if sol[i, k])) for i in range(piv)]]
    assert len(free) == 1
    v = fmpq_mat(65, 1)
    v[free[0], 0] = 1
    for i in range(piv):
        k = next((k for k in range(65) if sol[i, k]))
        v[k, 0] = -sol[i, free[0]]
    row = fmpq_mat(1, 65)
    row[0, 60] = 1
    rowe = fmpq_mat(1, 65)
    for j, (n, d) in P.items():
        row[0, j] -= n(9) / d(9)
    for j, (n, d) in Pe.items():
        rowe[0, j] -= n(9) / d(9)
    v = v * (1 / (row * v)[0, 0])
    rhs = -(Re + 2 * I) * v
    M = fmpq_mat(66, 66, [eq[i, j] if i < 65 and j < 65 else rhs[i, 0] if i < 65 else row[0, j] if j < 65 else -(rowe * v)[0, 0] for i in range(66) for j in range(66)])
    sm, piv = M.rref()
    assert piv == 65
    ve = fmpq_mat(65, 1, [sm[i, 65] for i in range(65)])
    assert eq * ve == rhs and row * ve == -rowe * v
    act = {i for i in range(65) if v[i, 0] or ve[i, 0]}
    while True:
        a = act | {i for i, j in set(A) | set(E) if j in act}
        if a == act:
            break
        act = a
    act = sorted(act)
    ad = {x: i for i, x in enumerate(act)}
    nact = len(act)
    co = [v]
    coe = [ve]
    zero = fmpq_mat(65, 1)
    for k in range(1, N + 1):
        mat = I * (2 + k) - R
        rhs = sum((X[q] * co[k - q] for q in range(1, k + 1)), zero)
        co.append(mat.solve(rhs))
        drhs = sum((Xe[q] * co[k - q] + X[q] * coe[k - q] for q in range(1, k + 1)), zero) + (2 * I + Re) * co[k]
        coe.append(mat.solve(drhs))
    seed = [sum((v[i, 0] * h0 ** k for k, v in enumerate(co)), fmpq(0)) for i in act]
    seede = [sum((v[i, 0] * h0 ** k for k, v in enumerate(coe)), fmpq(0)) for i in act]
    y = np.array([float(v) for v in seed], complex) * float(h0) ** 2
    ye = np.array([float(v) for v in seede], complex) * float(h0) ** 2 - 2 * np.log(float(h0)) * y
    entries = [(ad[i], ad[j], n, d) for (i, j), (n, d) in A.items() if i in ad and j in ad]
    entries += [(i + nact, j + nact, n, d) for i, j, n, d in entries]
    entries += [(ad[i] + nact, ad[j], n, d) for (i, j), (n, d) in E.items() if i in ad and j in ad]
    yc = propagate(entries, 2 * nact, np.r_[y, ye], h0, tolerance)
    w = physical_readout(yc[:nact], ad, P)
    wp = physical_readout(yc[nact:], ad, P) - sum((eva(n, s0) / eva(d, s0) * yc[ad[j]] for j, (n, d) in Pe.items() if j in ad), mp.mpc(0))
    kappa = -2j * mp.pi ** 2 / mp.power(3, mp.mpf(15) / 2)
    return (complex(kappa * w), complex(kappa * (wp + (3 + 3 * mp.log(3)) * w)))

def finite_dimension(numerator, denominator, tolerance):
    """Specialize d exactly and initialize the unique exponent d-2 Frobenius solution."""
    eps = fmpq(numerator, denominator)
    dim = 4 - 2 * eps

    def flp(text):
        d = fmpq_mpoly(text, C).subs({'d': dim}).to_dict()
        if not d:
            return fmpq_poly()
        vals = [fmpq(0)] * (max((i for i, _, _ in d)) + 1)
        for (i, j, k), v in d.items():
            assert not j and (not k)
            vals[i] = v
        return fmpq_poly(vals)
    A = {}
    P = {}
    for i, j, n, d in J['A']:
        n, d = (flp(n), flp(d))
        if i == 64:
            n = n * sx
        if j == 64:
            d = d * sx
        if i == 64 and j == 64:
            n = n * sx + d
            d = d * sx
        if n:
            A[i, j] = red(n, d)
    for i, j, n, d in J['R']:
        if i == 60:
            P[j] = red(flp(n), flp(d))
    N = 15
    X = [fmpq_mat(65, 65) for _ in range(N + 1)]
    for (i, j), (n, d) in A.items():
        a, b = red(n(h) * sf, d(h))
        assert b[0], (i, j, 'higher order')
        aa = a.coeffs()
        bb = b.coeffs()
        co = []
        for k in range(N + 1):
            u = a[k] - sum((bb[j0] * co[k - j0] for j0 in range(1, min(k + 1, len(bb)))), fmpq(0))
            co.append(u / b[0])
            X[k][i, j] = co[-1]
    I = fmpq_mat([[fmpq(int(i == j)) for j in range(65)] for i in range(65)])
    R = X[0]
    sol, piv = (R - I * (dim - 2)).rref()
    free = [j for j in range(65) if j not in [next((k for k in range(65) if sol[i, k])) for i in range(piv)]]
    assert len(free) == 1, free
    v = fmpq_mat(65, 1)
    v[free[0], 0] = 1
    for i in range(piv):
        k = next((k for k in range(65) if sol[i, k]))
        v[k, 0] = -sol[i, free[0]]
    physical60 = v[60, 0] - sum((n(9) / d(9) * v[j, 0] for j, (n, d) in P.items()), fmpq(0))
    v = v * (1 / physical60)
    act = {i for i in range(65) if v[i, 0]}
    while True:
        a = act | {i for i, j in A if j in act}
        if a == act:
            break
        act = a
    act = sorted(act)
    ad = {x: i for i, x in enumerate(act)}
    nact = len(act)
    co = [v]
    for k in range(1, N + 1):
        rhs = sum((X[q] * co[k - q] for q in range(1, k + 1)), fmpq_mat(65, 1))
        co.append((I * (dim - 2 + k) - R).solve(rhs))
    h0 = fmpq(1, 16)
    seed = [sum((v[i, 0] * h0 ** k for k, v in enumerate(co)), fmpq(0)) for i in act]
    y = np.array([float(v) for v in seed], dtype=complex) * float(h0) ** float(dim - 2)
    entries = [(ad[i], ad[j], n, d) for (i, j), (n, d) in A.items() if i in ad and j in ad]
    yc = propagate(entries, nact, y, h0, tolerance)
    w = physical_readout(yc, ad, P)
    e = mp.mpf(numerator) / denominator
    kappa = -4j * mp.pi ** 2 * mp.exp(2 * mp.euler * e) / (mp.power(3, mp.mpf(15) / 2 - 3 * e) * mp.gamma(3 - 2 * e))
    return complex(kappa * w)

def euler_reference():
    h = s0 + 16
    beta = s0 * (s0 + 12) / 16
    gamma = -s0 / 4
    alpha = s0 * (s0 - 4) / 16
    a = beta - gamma

    def f(theta):
        z = gamma + a * mp.sin(theta) ** 2
        return 1 / (mp.sqrt(z) * mp.sqrt(z - alpha))
    interval = [0, mp.pi / 4, mp.pi / 2]
    period = mp.quad(f, interval)
    weighted = mp.quad(lambda t: f(t) * 2 * (mp.log(mp.sin(t)) + mp.log(mp.cos(t))), interval)
    derivative = 2 * mp.log(2) - 2 * mp.log(h) - weighted / period

    def ratio(e):
        integral = mp.quad(lambda t: f(t) * mp.power(mp.sin(t) * mp.cos(t), -2 * e), interval)
        return mp.exp((2 * mp.euler + mp.log(64) - 2 * mp.log(h)) * e) * (mp.gamma(mp.mpf('.5')) / mp.gamma(mp.mpf('.5') - e)) ** 2 * integral / period
    return (complex(derivative), ratio)

def record(x):
    return [float(x.real), float(x.imag)]

def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--output', type=Path)
    cli.add_argument('--jet-only', action='store_true')
    cli.add_argument('--tolerance', type=float, default=2e-13)
    args = cli.parse_args()
    f0, f1 = direct_jet(args.tolerance)
    euler, ratio = euler_reference()
    load = f1 / f0 - euler
    receipt = {'status': 'midpoint numerical comparison', 's0': [-16, 1.5], 'mu_squared': 1, 'solver': 'DOP853', 'relative_tolerance': args.tolerance, 'absolute_tolerance': args.tolerance / 10, 'frobenius_degree_direct_jet': 18, 'frobenius_degree_finite_jet': 15, 'Delta_F0': record(f0), 'Delta_F1': record(f1), 'Delta_F1_over_Delta_F0': record(f1 / f0), 'Euler_log_derivative': record(euler), 'loading_log_derivative': record(load), 'error_against_minus_two_pi_i': abs(load + 2j * np.pi), 'finite_samples': []}
    if not args.jet_only:
        for denominator in [25, 30, 50, 100, 1000]:
            for numerator in [-1, 1]:
                e = mp.mpf(numerator) / denominator
                value = finite_dimension(numerator, denominator, args.tolerance)
                factor = complex(value / f0 / ratio(e))
                difference = abs(factor - complex(mp.exp(-2j * mp.pi * e)))
                receipt['finite_samples'].append({'epsilon': str(Fraction(numerator, denominator)), 'physical_loading_ratio': record(factor), 'absolute_difference_from_phase': difference})
    result = json.dumps(receipt, indent=2) + '\n'
    if args.output:
        args.output.write_text(result)
    else:
        print(result, end='')
if __name__ == '__main__':
    main()
