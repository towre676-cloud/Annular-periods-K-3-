#!/usr/bin/env python3
"""Consequences of the certified block group and explicit elliptic uniformization of its sign cover."""
import itertools
import json
import sympy as S

BLOCKS = [("P",2),("M",2),("eta",2),("one",1),("c1",1),("c5",1),("E",2)]
EDGES = [("P","M"),("M","eta"),("P","one"),("P","c1"),("M","c5"),
         ("c1","c5"),("eta","E"),("one","E"),("c5","E")]


def check():
    dimensions = dict(BLOCKS)
    names = list(dimensions)
    # The chosen vertex order is topological, so longest-path dynamic programming suffices.
    paths = {(a,b): 1 for a,b in EDGES}
    for m in names:
        for u in names:
            for v in names:
                if (u,m) in paths and (m,v) in paths:
                    paths[u,v] = max(paths.get((u,v), 0), paths[u,m]+paths[m,v])
    lower = [sum(dimensions[a]*dimensions[b] for (a,b), length in paths.items() if length >= k)
             for k in range(1,5)]
    assert lower == [39,16,4,0]
    spaces = {}
    start = 0
    for name, dim in BLOCKS:
        spaces[name] = set(range(start,start+dim))
        start += dim
    flags = {}
    for dual in (False, True):
        for full in (False, True):
            hilbert = [0]*12
            for degree in range(12):
                for wedge in itertools.combinations(range(11), degree):
                    subset = set(wedge)
                    if any(subset & spaces[k] and not spaces[k] <= subset for k in ("P","M","E")):
                        continue
                    if full and any(len(subset & spaces[k]) % 2 for k in ("eta","c1","c5")):
                        continue
                    arrows = [(b,a) if dual else (a,b) for a,b in paths]
                    if any(subset & spaces[a] and not spaces[b] <= subset for a,b in arrows):
                        continue
                    hilbert[degree] += 1
            flags[("dual" if dual else "natural")+("_full" if full else "_connected")] = hilbert
    orbits = []
    for count in range(1, len(names)+1):
        for minimal in itertools.combinations(names, count):
            if any((a,b) in paths for a in minimal for b in minimal):
                continue
            descendants = {b for a,b in paths if a in minimal}
            orbit = sum(dimensions[b] for b in descendants) + sum(2 for a in minimal if a in ("P","M","E"))
            span = {b: dimensions[b] for b in descendants}
            span.update({a: (2 if a in ("P","M","E") else 1) for a in minimal})
            field = sum(3 for a in span if a in ("P","M","E")) + sum(span.get(a,0)*span.get(b,0) for a,b in paths)
            character_count = sum(a not in ("P","M","E") for a in minimal)
            orbits.append({"minimal": list(minimal), "single_field": orbit, "scalar_order": sum(span.values()),
                           "order_on_sign_cover": sum(span.values())-max(0,character_count-1), "continued_field": field})
    x = S.symbols("x")
    curve = x*(x-4)*(x+4)
    duplicated_x = S.factor((3*x*x-16)**2/(4*curve)-2*x)
    for e in (0,4,-4):
        f, g = [r for r in (0,4,-4) if r != e]
        assert S.cancel(duplicated_x-e-((x-e)**2-(e-f)*(e-g))**2/(4*curve)) == 0
    return {"longest_paths": {a+"->"+b: k for (a,b), k in sorted(paths.items())},
            "nonzero_orbit_strata": orbits, "lower_central_dimensions": lower, "exterior_invariant_dimensions": flags,
            "minimal_sign_cover": "s = x(2Q) on y^2 = x(x-4)(x+4)"}


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with Python assertions enabled")
    print(json.dumps(check(), indent=2))
