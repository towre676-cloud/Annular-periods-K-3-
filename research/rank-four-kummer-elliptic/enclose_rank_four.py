#!/usr/bin/env python3
"""Certified enclosures of the logarithmic Kummer-to-elliptic mixed columns.

The rational differential equation and the explicit physical initial frame
are the inputs. The archived candidate enters after complex-ball transport.
Residuals bound distance to the candidate without assuming mixed integrality.
"""
import json
from pathlib import Path
import sys

from flint import acb, acb_mat, arb, ctx

RANK_THREE = Path(__file__).resolve().parents[1] / "rank-three-elliptic-character"
sys.path.insert(0, str(RANK_THREE))
from certify_meridians import (
    POLES, ROOT, block, eye, initial_frame, source_residues, transport_builder,
)


ORDER = 256
PRECISION = 512
MATRIX_ERROR_BITS = 180


def rank_four_frame():
    s = acb(6)
    old = initial_frame()
    f1 = ((s-4)/s).sqrt()
    f5 = old[0, 0]
    w = (s**2-16).sqrt()
    logarithm = 8*(((s+w)/4).log()-w/s)
    mu = acb(0, 16)*arb.pi()
    return acb_mat([[f1, 0, 0, 0],
                    [f5*logarithm, mu*f5, 0, 0],
                    [0, 0, old[1, 1], old[1, 2]],
                    [0, 0, old[2, 1], old[2, 2]]])


def near_integer_in_diagonal(z):
    # Kummer integrality follows from the logarithm. Elliptic integrality
    # follows from the geometric Legendre basis in the rank-three theorem.
    integer = z.real.unique_fmpz()
    if integer is None or not z.imag.contains(0) or not abs(z-int(integer)) < arb(2)**-120:
        raise ArithmeticError(f"failed to isolate diagonal entry in {z}")
    return int(integer)


def exact_diagonal(m, base):
    rows = range(base, base+2)
    return [[near_integer_in_diagonal(m[i, j]) for j in rows] for i in rows]


def finite_raw():
    residues, double, bound = source_residues(4)
    travel = transport_builder(residues, double, order=ORDER)
    frame = rank_four_frame()
    raw = {}
    for p in POLES:
        entry = (p+1, 0)
        stem = travel([(6, 0), (6, 2), (p+1, 2), entry])
        square = travel([entry, (p+1, 1), (p-1, 1), (p-1, -1), (p+1, -1), entry])
        endpoint_frame = stem*frame
        raw[p] = endpoint_frame.solve(square*endpoint_frame)
    return raw, bound


def join_blocks(k, e, x):
    return acb_mat([[k[0][0], k[0][1], 0, 0],
                    [k[1][0], k[1][1], 0, 0],
                    [x[0, 0], x[0, 1], e[0][0], e[0][1]],
                    [x[1, 0], x[1, 1], e[1][0], e[1][1]]])


def main():
    if not __debug__:
        raise RuntimeError("run with Python assertions enabled")
    ctx.prec = PRECISION
    raw, bound = finite_raw()
    quotients = {p: exact_diagonal(raw[p], 0) for p in POLES}
    elliptic = {p: exact_diagonal(raw[p], 2) for p in POLES}
    mixed = {p: block(raw[p], [2, 3], [0, 1]) for p in POLES}
    assert quotients[0] == [[-1, 0], [0, -1]]
    shear = (acb_mat(elliptic[0])+eye(2)).solve(-mixed[0])
    kappa = 2*arb.pi()/arb(3).sqrt()
    canonical = {}
    product = eye(4)
    for p in POLES:
        k, e = quotients[p], elliptic[p]
        x = (mixed[p] + acb_mat(e)*shear-shear*acb_mat(k))/kappa
        canonical[str(p)] = join_blocks(k, e, x)
        product = product*canonical[str(p)]
    canonical["infinity"] = product.inv()
    parameters = {key: canonical[str(p)][3, 0] for key, p in (("a", 4), ("d", -12), ("f", -16))}
    parameter_checks = {}
    for name, target, bits in (("a", -1, 199), ("d", -1, 196), ("f", -6, 192)):
        close = bool(abs(parameters[name]-target) < arb(2)**(-bits))
        parameter_checks[name] = {"candidate": target, "error_below_two_to_minus": bits, "holds": close}
    # Decimal midpoint-radius strings are outward enclosures. The absolute
    # threshold below separately certifies the whole finite and infinite matrix.
    archive = json.loads((ROOT/"source/integral_parabolic_candidate_certificate.json").read_text())
    checks = {}
    all_close = True
    for name, m in canonical.items():
        record = archive["infinity"] if name == "infinity" else archive["generators"][name]
        expected = record["M4"]
        differences = [abs(m[i,j]-expected[i][j]) for i in range(4) for j in range(4)]
        close = all(d < arb(2)**(-MATRIX_ERROR_BITS) for d in differences)
        all_close = all_close and close
        checks[name] = {
            f"candidate_absolute_error_below_2_to_minus_{MATRIX_ERROR_BITS}": close,
            "first_mixed_column_in_units_of_kappa": [str(m[i, 0]) for i in (2, 3)],
            "second_mixed_column_in_units_of_kappa": [str(m[i, 1]) for i in (2, 3)],
        }
    print(json.dumps({
        "kind": "rigorous complex enclosures, no discreteness premise for a,d,f",
        "precision_bits": PRECISION, "degree": ORDER, "coefficient_disk_norm_bound": str(bound),
        "step_length": "1/4", "cauchy_disk_radius": "1/2", "local_tail_bound": f"2^({32-ORDER})",
        "kappa": "2*pi/sqrt(3)", "parameters_divided_by_kappa": {key:str(v) for key,v in parameters.items()},
        "parameter_error_certificates": parameter_checks,
        f"all_96_entries_match_candidate_within_2_to_minus_{MATRIX_ERROR_BITS}": all_close,
        "canonical_matrices": checks,
    }, indent=2))
    if not all_close or not all(c["holds"] for c in parameter_checks.values()):
        raise ArithmeticError("some full-four-state entries differ, or their enclosures are too wide")


if __name__ == "__main__":
    main()
