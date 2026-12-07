#!/usr/bin/env python3
"""Certify the five based meridians by complex-ball Taylor continuation.

The relative section theorem supplies the lattice before isolation. Each
Taylor step has a uniform, independently bounded analytic truncation error.
Requires sympy and python-flint.  Run without python's optimization flag.
"""
from functools import lru_cache
import json
from pathlib import Path

from flint import acb, acb_mat, arb, ctx, fmpq
import sympy as sp

ROOT = Path(__file__).resolve().parent
POLES = (4, 0, -4, -12, -16)
ORDER = 128
PRECISION = 232


def block(matrix, rows, columns):
    return acb_mat([[matrix[i, j] for j in columns] for i in rows])


def eye(size):
    return acb_mat([[int(i == j) for j in range(size)] for i in range(size)])


def to_ball(matrix):
    return acb_mat([[fmpq(int(v.p), int(v.q)) for v in row]
                    for row in matrix.tolist()])


def source_residues(rank=3):
    s = sp.Symbol("s")
    data = json.loads((ROOT / "source/B11_polynomial_gauge.json").read_text())
    b11 = sp.Matrix([[sp.sympify(v, locals={"s": s}) for v in row]
                     for row in data["B11"]])
    gauge = sp.Matrix([[-s/4, 0], [s*(4-s)/128, 1/s]])
    if rank not in (3, 4):
        raise ValueError("the elliptic–Kummer block has rank 3 or 4")
    transform = sp.diag(sp.eye(rank-2), gauge)
    indices = [5, 9, 10] if rank == 3 else [1, 5, 9, 10]
    a = ((transform.diff(s) + transform*b11.extract(indices, indices))
         * transform.inv()).applyfunc(sp.cancel)
    residues = [a.applyfunc(lambda v: sp.residue(v, s, p)) for p in POLES]
    double = a.applyfunc(lambda v: sp.limit(s**2*v, s, 0))
    restored = sum((r/(s-p) for p, r in zip(POLES, residues)), double/s**2)
    assert (a-restored).applyfunc(sp.cancel) == sp.zeros(rank)

    def row_norm(m):
        return max(sum(abs(v) for v in m.row(i)) for i in range(rank))

    # Disks of radius 1/2 centered at least 1 from all poles.
    uniform_bound = 2*sum(row_norm(r) for r in residues) + 4*row_norm(double)
    assert uniform_bound < 32
    return [to_ball(r) for r in residues], to_ball(double), uniform_bound


def transport_builder(residues, double, *, order=ORDER):
    rank = double.nrows()
    # Grid coordinates in this routine are integers in units of 1/4.
    # On each disk, ||Y||_infty <= exp(32/2) < 2^32 for Y(center)=I.
    # Cauchy's inequality bounds the tail after degree N at distance 1/4
    # by 2^32 * sum_{n>N} 2^{-n} = 2^(32-N), entrywise.
    tail = arb(0, arb(2)**(32-order))
    error_matrix = acb_mat([[acb(tail, tail)]*rank for _ in range(rank)])
    zero_index = POLES.index(0)

    @lru_cache(maxsize=None)
    def step(a, b):
        dx, dy = b[0]-a[0], b[1]-a[1]
        assert dx**2 + dy**2 == 1
        assert all((a[0]-4*p)**2 + a[1]**2 >= 16 for p in POLES)
        c = acb(a[0], a[1])/4
        h = acb(dx, dy)/4
        denominators = [1/(c-p) for p in POLES]
        term = eye(rank)
        total = term
        simple_series = [acb_mat(rank, rank) for _ in POLES]
        double_series = acb_mat(rank, rank)
        for n in range(order):
            # Coefficients of Y/(c+h*t-p) and Y/(c+h*t)^2.
            simple_series = [(term-h*old)*inv for old, inv
                             in zip(simple_series, denominators)]
            double_series = (simple_series[zero_index]-h*double_series)*denominators[zero_index]
            deriv = double*double_series
            for residue, coeff in zip(residues, simple_series):
                deriv += residue*coeff
            term = deriv*(h/(n+1))
            total = total + term
        return total + error_matrix

    def travel(vertices):
        value = eye(rank)
        for (x, y), (xx, yy) in zip(vertices, vertices[1:]):
            x, y, xx, yy = 4*x, 4*y, 4*xx, 4*yy
            assert x == xx or y == yy
            dx, dy = (xx>x)-(xx<x), (yy>y)-(yy<y)
            while (x, y) != (xx, yy):
                nxt = (x+dx, y+dy)
                value = step((x, y), nxt)*value
                x, y = nxt
        return value

    return travel


def initial_frame():
    s = acb(6)
    m = (s-4)*(s+16)/(s*(s+12))
    fe = (1-m).sqrt()/s
    f5 = (s/(s+4)**3).sqrt()

    def kp(v):
        return (v.elliptic_e()/(1-v)-v.elliptic_k())/(2*v)

    i = acb(0, 1)
    return acb_mat([[f5, 0, 0],
                    [0, fe*m.elliptic_k(), i*fe*(1-m).elliptic_k()],
                    [0, fe*m*kp(m), -i*fe*m*kp(1-m)]])


def isolate(z):
    # Integrality is proved geometrically in the accompanying theorem.
    integer = z.real.unique_fmpz()
    if integer is None or not z.imag.contains(0):
        raise ArithmeticError(f"failed to isolate a real integer in {z}")
    integer = int(integer)
    # Uniform human-readable enclosure in the receipt.
    if not abs(z-integer) < arb(2)**-40:
        raise ArithmeticError(f"enclosure is too wide at {integer}: {z}")
    return integer


def main():
    if not __debug__:
        raise RuntimeError("run with Python assertions enabled")
    ctx.prec = PRECISION
    residues, double, bound = source_residues()
    travel = transport_builder(residues, double)
    frame = initial_frame()
    raw = {}
    for p in POLES:
        entry = (p+1, 0)
        stem = travel([(6, 0), (6, 2), (p+1, 2), entry])
        circle = travel([entry, (p+1, 1), (p-1, 1), (p-1, -1), (p+1, -1), entry])
        transported_frame = stem*frame
        raw[p] = transported_frame.solve(circle*transported_frame)

    def column(m):
        return block(m, [1, 2], [0])

    chi = {p: isolate(m[0, 0]) for p, m in raw.items()}
    integral_e = {p: [[isolate(m[i, j]) for j in (1, 2)] for i in (1, 2)]
                  for p, m in raw.items()}
    zero_matrix = acb_mat(integral_e[0])-eye(2)*chi[0]
    assert integral_e[0] == [[3, 2], [-2, -1]] and chi[0] == -1
    identity = sp.eye(2)
    doubled_inverse = 2*(sp.Matrix(integral_e[0])+identity).inv()
    assert all(v.is_Integer for v in doubled_inverse)
    for p in POLES:
        difference = sp.Matrix(integral_e[p])-chi[p]*identity
        assert all(v % 2 == 0 for v in difference)
    # A zero initial elliptic part does not give a lattice lift. Perform
    # the shear on these analytic columns before isolating the mixed integers.
    shear = zero_matrix.solve(-column(raw[0]))
    quantum = acb(0, 1)*arb(3).sqrt()/6
    integers = {}
    for p in POLES:
        adjustment = (acb_mat(integral_e[p])-eye(2)*chi[p])*shear
        normalized = (column(raw[p])+adjustment)/quantum
        integers[p] = [isolate(normalized[j, 0]) for j in range(2)]
    # Form the sixth meridian using the manuscript's ordered relation.
    product = sp.eye(3)
    for p in POLES:
        product *= sp.Matrix([[chi[p], 0, 0],
                              [integers[p][0], *integral_e[p][0]],
                              [integers[p][1], *integral_e[p][1]]])
    infinity = product.inv()
    assert all(v.is_Integer for v in infinity)
    # Compare with the archived model only after recovering all integers.
    path = ROOT / "source/integral_parabolic_candidate_certificate.json"
    candidate = json.loads(path.read_text())
    observed = {str(p): (chi[p], integral_e[p], integers[p]) for p in POLES}
    observed["infinity"] = (infinity[0, 0], infinity[1:, 1:].tolist(),
                             list(infinity[1:, 0]))
    for key, (character, elliptic, mixed) in observed.items():
        record = candidate["infinity"] if key == "infinity" else candidate["generators"][key]
        archived = sp.Matrix(record["M4"])[1:, 1:]
        assert archived[0, 0] == character
        assert archived[1:, 1:] == sp.Matrix(elliptic)
        assert list(archived[1:, 0]) == [-4*v for v in mixed]
    receipt = {
        "source": "B11_polynomial_gauge.json, rank-three subsystem, base s=6",
        "based_paths": "upper stems at Im(s)=2, CCW squares of half-width 1",
        "precision_bits": PRECISION,
        "degree": ORDER,
        "step_length": "1/4",
        "cauchy_disk_radius": "1/2",
        "connection_norm_upper_bound_on_disks": str(bound),
        "each_local_entry_tail_at_most": f"2^({32-ORDER})",
        "enclosure": "each isolated scalar is within 2^-40 in complex absolute value of its listed integer",
        "mixed_unit_literal_77_6": "i*sqrt(3)/6",
        "mixed_unit_physical": "-8*pi/sqrt(3)",
        "archived_rank_three_generators_verified": 6,
        "finite": {str(p): {"character": chi[p], "elliptic": integral_e[p],
                            "mixed_in_units": integers[p]} for p in POLES},
        "infinity_in_same_units": [[int(v) for v in row] for row in infinity.tolist()],
    }
    print(json.dumps(receipt, indent=2))


if __name__ == "__main__":
    main()
