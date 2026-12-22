"""Sharp whole-channel correction on the archived annular arithmetic quotient."""
from functools import lru_cache
from itertools import combinations, product
from math import prod

from sympy import Matrix

from .integral import _dual, _invariants, _observe, _require, _solve, _strict_equal, _vector

# Exact integer transcription of replay/annular_integer_rep.json, key rho.
# Source SHA256 fb01fa29143d8271c08930e3fc76e5c71d0fe11dc61f6dbeaa7018a82d12f869
_RHO = {-16: [[1, -16, -4, -4, 0, 0, 0, 8, -4, 8, 11],
       [0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0],
       [0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0],
       [0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0],
       [0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0],
       [0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0],
       [0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0],
       [0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0],
       [0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0],
       [0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0],
       [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1]],
 -12: [[0, 3, -1, -1, 0, 0, -1, -1, 1, 1, 0],
       [0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0],
       [1, -3, 2, 1, 0, 0, 1, 1, -1, -1, 0],
       [0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0],
       [0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0],
       [0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0],
       [0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0],
       [0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0],
       [0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0],
       [0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0],
       [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1]],
 -9: [[0, -1, -1, 4, 1, 1, -1, 1, 0, 1, -2],
      [0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0],
      [0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0],
      [0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0],
      [0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0],
      [0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0],
      [1, 1, 1, -4, -1, -1, 2, -1, 0, -1, 2],
      [0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0],
      [0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0],
      [0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0],
      [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1]],
 -4: [[1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
      [0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0],
      [0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0],
      [0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0],
      [0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0],
      [2, -14, 2, -10, 0, -1, 2, 6, -4, 7, 12],
      [0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0],
      [0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0],
      [0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0],
      [0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0],
      [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1]],
 -1: [[1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
      [0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0],
      [0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0],
      [0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0],
      [6, 38, 14, 4, 1, 4, 18, -28, 8, -30, -37],
      [0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0],
      [0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0],
      [0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0],
      [0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0],
      [0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0],
      [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1]],
 0: [[0, 2, 186, 413, 137, 137, 275, -2, 114, -232, -664],
     [0, 3, 248, 560, 186, 186, 372, -1, 157, -313, -901],
     [0, 6, 87, 188, 63, 63, 126, -3, 54, -108, -307],
     [1, 3, 207, 460, 153, 153, 307, -2, 128, -259, -742],
     [0, 6, 12, 40, 13, 16, 36, -12, 9, -23, -70],
     [0, 4, 246, 536, 180, 179, 360, -2, 151, -302, -869],
     [0, 3, 257, 580, 193, 193, 385, 0, 163, -324, -934],
     [0, 4, 184, 416, 138, 138, 276, -1, 118, -234, -670],
     [0, 4, 76, 160, 54, 54, 108, -2, 45, -92, -262],
     [0, 8, 100, 216, 72, 72, 144, -4, 62, -125, -352],
     [0, 0, 288, 648, 216, 216, 432, 0, 180, -360, -1043]],
 1: [[1, 0, 182, 364, 91, 0, 0, 91, 91, -91, -364],
     [0, 1, 246, 492, 123, 0, 0, 123, 123, -123, -492],
     [0, 0, 85, 168, 42, 0, 0, 42, 42, -42, -168],
     [0, 0, 204, 409, 102, 0, 0, 102, 102, -102, -408],
     [0, 0, 12, 24, 7, 0, 0, 6, 6, -6, -24],
     [0, 0, 240, 480, 120, 1, 0, 120, 120, -120, -480],
     [0, 0, 256, 512, 128, 0, 1, 128, 128, -128, -512],
     [0, 0, 180, 360, 90, 0, 0, 91, 90, -90, -360],
     [0, 0, 72, 144, 36, 0, 0, 36, 37, -36, -144],
     [0, 0, 96, 192, 48, 0, 0, 48, 48, -47, -192],
     [0, 0, 288, 576, 144, 0, 0, 144, 144, -144, -575]],
 4: [[0, 1, -2, 2, 0, 1, -1, 0, 0, 0, -1],
     [1, 0, 2, -2, 0, -1, 1, 0, 0, 0, 1],
     [0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0],
     [0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0],
     [0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0],
     [0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0],
     [0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0],
     [0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0],
     [0, 8, 0, 16, 0, 4, 0, -4, 1, -12, -15],
     [0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0],
     [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1]],
 9: [[1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
     [6, 1, 12, -6, 0, 0, 12, -6, 0, -12, -6],
     [0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0],
     [0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0],
     [0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0],
     [0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0],
     [6, 0, 12, -6, 0, 0, 13, -6, 0, -12, -6],
     [12, 0, 24, -12, 0, 0, 24, -11, 0, -24, -12],
     [0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0],
     [0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0],
     [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1]]}
_D = (1, 1, 1, 1, 2, 2, 1, 4, 4, 4, 72)
_IDS = tuple(i for i, d in enumerate(_D) if d > 1)
_ORDERS = tuple(_D[i] for i in _IDS)
_COORDS = (2, 4, 5)
_COMBINATIONS = ((0,), (1,), (2,), (0, 1), (0, 2), (1, 2))
_TIMES = ("identity", 0, 4)


@lru_cache(maxsize=1)
def _actions():
    actions = {}
    for label, rho in _RHO.items():
        _require(abs(Matrix(rho).det()) == 1, "non-unimodular meridian")
        raw = [[_D[i]*rho[j][i] for j in range(11)] for i in range(11)]
        _require(all(x % d == 0 for row in raw for x, d in zip(row, _D)),
                 "action fails integral descent")
        actions[label] = tuple(tuple(raw[i][j] // _D[j] for j in _IDS) for i in _IDS)
    return actions


def _act(g, x):
    return tuple(sum(u*v for u, v in zip(row, x)) % d for row, d in zip(g, _ORDERS))


def _static(x):
    return all(x[i] == 0 for i in _COORDS)


def _probe_rows(composite=False):
    matrices = [Matrix.eye(6)] + [Matrix(_actions()[key]) for key in _TIMES[1:]]
    if composite:
        matrices = [matrices[0], matrices[2] * matrices[1]]
        for g in matrices:
            g[2, :] = g[2, :] + g[3, :]
    return [[{"weights": [sum((72 // _ORDERS[_COORDS[i]]) * int(g[_COORDS[i], j])
                               for i in indices) % 72 for j in range(6)],
              "modulus": 72} for g in matrices] for indices in _COMBINATIONS]


def _encode(x, rows):
    return [_observe(x, channel) for channel in rows]


def _certificate(rows, composite):
    # The only states that can be invisible have 3 specified coordinates zero.
    initial = set(product(*(range(1 if i in _COORDS else d) for i, d in enumerate(_ORDERS))))
    two = set(product(*((0, d//2) for d in _ORDERS)))
    hidden, fixed = {}, {}
    for key, g in _actions().items():
        hidden[key] = {x for x in initial if _static(_act(g, x))}
        fixed[key] = {x for x in two if _act(g, x) == x}
    permanent = set.intersection(*fixed.values())
    labels = sorted(hidden)
    singles = [[k, len(hidden[k]), len(fixed[k])] for k in labels]
    pairs = [[a, b, len(hidden[a] & hidden[b]), len(fixed[a] & fixed[b])]
             for a, b in combinations(labels, 2)]
    feasible = [[a, b] for a, b, _, f in pairs if f * 7 <= 64]
    _require(all(f * 7 > 64 for _, _, f in singles) and feasible == [[0, 4]],
             "unexpected fixed subgroup sizes")
    _require(len(permanent) == 8 and len(hidden[0] & hidden[4]) == 1,
             "unexpected schedule kernel")
    weights = [(sum(any(row) for row in _encode(x, rows)), x) for x in permanent if any(x)]
    distance, witness = min(weights)
    _require(distance == 3, "missing upper bound witness")
    # All 15 complements of two channels must have trivial kernel.
    survivor_counts = [prod(_invariants(_dual(_ORDERS, [r for i in keep for r in rows[i]])))
                       for keep in combinations(range(6), 4)]
    _require(survivor_counts == [1] * 15, "four-channel separation failed")
    if composite:
        # x_2 is fixed as a coordinate on all 2-torsion, defeating the original probes
        # for identity plus ANY one word. Replace it with x_2+x_3 modulo four.
        invariant = all(_act(g, x)[2] == x[2] for x in two for g in _actions().values())
        _require(invariant, "failed 2-torsion coordinate invariant")
        blind = {(i, j, -k % 4, k, 0, 0) for i, j, k in product(range(2), range(2), range(4))}
        after = [x for x in blind if _act(_actions()[4], _act(_actions()[0], x)) in blind]
        _require(len(after) == 1, "composite schedule not injective")
        return {"orders": list(_ORDERS), "group_order": prod(_ORDERS),
                "fixed_two_torsion": [list(x) for x in sorted(permanent)],
                "minimum_schedule": ["identity", [0, 4]], "minimum_channels": 6,
                "minimum_time_count": 2, "minimum_word_length_at_two_times": 2,
                "minimum_single_meridian_fixed_order": min(f for _, _, f in singles),
                "coordinate_2_invariant_on_two_torsion": invariant,
                "kernel_orders": [len(blind), len(after)], "distance": distance,
                "distance_witness": list(witness), "four_channel_kernel_orders": survivor_counts}
    return {"orders": list(_ORDERS), "group_order": prod(_ORDERS),
            "fixed_two_torsion": [list(x) for x in sorted(permanent)],
            "identity_kernel_order": len(initial), "single_meridians": singles,
            "meridian_pairs": pairs, "minimum_channels": 6,
            "minimum_schedule": list(_TIMES), "distance": distance,
            "distance_witness": list(witness), "four_channel_kernel_orders": survivor_counts}


def _decode(received, rows):
    erased = [i for i, row in enumerate(received) if row is None]
    _require(len(erased) <= 2, "at most two erasures are supported")
    radius = (2 - len(erased)) // 2
    # Each coordinate has three estimators with disjoint channel supports.
    recovered = []
    for i in range(3):
        estimates = []
        if received[i] is not None:
            estimates.append(received[i])
        for j in range(3):
            if j == i:
                continue
            pair = _COMBINATIONS.index(tuple(sorted((i, j))))
            if received[j] is not None and received[pair] is not None:
                estimates.append([(u-v) % 72 for u, v in zip(received[pair], received[j])])
        valid = [e for e in estimates if estimates.count(e) >= len(estimates)-radius]
        if not valid:
            return {"status": "outside_radius"}
        recovered.extend(valid[0])
    x, obstruction = _solve(_ORDERS, [p for channel in rows[:3] for p in channel], recovered)
    if obstruction is not None:
        return {"status": "outside_radius"}
    word = _encode(x, rows)
    errors = [i for i, value in enumerate(received) if value is not None and value != word[i]]
    if len(errors) > radius:
        return {"status": "outside_radius"}
    return {"status": "decoded", "state": x, "corrected": word,
            "faulty_channels": errors, "erased_channels": erased}


def _values(x, moduli):
    _vector(x, len(moduli))
    _require(all(0 <= u < d for u, d in zip(x, moduli)), "noncanonical annular residue")
    return x.copy()


def build(request: dict) -> dict:
    _require(type(request) is dict, "invalid annular request")
    schedule = request.get("schedule", "depth_one")
    _require(schedule in ("depth_one", "composite"), "invalid schedule")
    composite = schedule == "composite"
    _require(request.keys() - {"schedule"} in (
        {"state"}, {"state", "fault"}, {"received"}), "invalid annular request")
    rows = _probe_rows(composite)
    moduli = (72,) * len(rows[0])
    if "state" in request:
        received = _encode(_values(request["state"], _ORDERS), rows)
        if "fault" in request:
            fault = request["fault"]
            _require(type(fault) is dict and fault.keys() == {"channel", "values"})
            i = fault["channel"]
            _require(type(i) is int and 0 <= i < 6)
            received[i] = _values(fault["values"], moduli)
    else:
        y = request["received"]
        _require(type(y) is list and len(y) == 6)
        received = [None if r is None else _values(r, moduli) for r in y]
    return {"certificate": _certificate(rows, composite), "received": received,
            "decoding": _decode(received, rows)}


def verify(request: dict, result: dict) -> None:
    _require(_strict_equal(build(request), result), "annular replay mismatch")
    # Derive the orbit directly, independently of the expanded probe weights and decoder.
    y = result["received"]
    erased = sum(row is None for row in y)
    solutions = []
    actions = _actions()
    composite = request.get("schedule") == "composite"
    for x in product(*map(range, _ORDERS)):
        # Cheap identity-time rejection before evaluating both meridians.
        a, b, c = (18*(x[2] + composite*x[3])) % 72, 18*x[4], x[5]
        first = (a, b, c, (a+b) % 72, (a+c) % 72, (b+c) % 72)
        if 2*sum(row is not None and row[0] != v for row, v in zip(y, first)) + erased > 2:
            continue
        if composite:
            times = [x, _act(actions[4], _act(actions[0], x))]
            times = [(*t[:2], (t[2]+t[3]) % 4, *t[3:]) for t in times]
        else:
            times = [x, _act(actions[0], x), _act(actions[4], x)]
        word = [[sum(t[k] * (72 // _ORDERS[k]) for k in keys) % 72 for t in times]
                for keys in ((2,), (4,), (5,), (2, 4), (2, 5), (4, 5))]
        if 2*sum(r is not None and r != w for r, w in zip(y, word)) + erased <= 2:
            solutions.append(list(x))
    _require(solutions == ([result["decoding"]["state"]] if
                           result["decoding"]["status"] == "decoded" else []),
             "distance-ball enumeration disagrees with decoder")


def examples() -> dict:
    return {"annular_fault": {"state": [1, 1, 3, 2, 1, 71],
                              "fault": {"channel": 2, "values": [0, 27, 19]}},
            "annular_erasures": {"received": [None, [0]*3, [0]*3, None, [0]*3, [0]*3]},
            "annular_composite": {"schedule": "composite", "state": [1, 0, 2, 3, 1, 45],
                                  "fault": {"channel": 4, "values": [20, 15]}},
            "annular_reject": {"received": [[1, 2, 3] for _ in range(6)]}}
